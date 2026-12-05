
// Tests for completeQuadtree(seeds, n_threads).
//
// Build:
//   g++ -std=c++20 -O1 -g -fsanitize=address,undefined -Wall -Wextra -pthread
//       -I<your src dir> test_complete_quadtree.cpp -o test_complete_quadtree
//
// Assumed API (adjust includes/names to match your code):
//   Quadrant(uint32_t x, uint32_t y, int level), q.level(), q.morton(), q.parent(),
//   q.dfd(), q.dld(), q.isAncestorOf(b), operators <, ==, <<
//   using LinearTree = std::vector<Quadrant>;
//   a global `root` quadrant (0, 0, 0)
//   LinearTree completeQuadtree(std::vector<Quadrant> seeds, std::size_t n_threads);
//     precondition: seeds sorted in Morton order (duplicates / overlaps allowed)

#include "octant.hpp"          // <-- your Quadrant header
#include "linear_tree.hpp"  // <-- wherever completeQuadtree lives
#include "construct.hpp"

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <random>
#include <set>
#include <string>
#include <vector>

// ---------------------------------------------------------------------------
// Tiny test harness
// ---------------------------------------------------------------------------
static int g_failures = 0;
static int g_checks = 0;

#define CHECK(cond, msg)                                                     \
    do {                                                                     \
        ++g_checks;                                                          \
        if (!(cond)) {                                                       \
            ++g_failures;                                                    \
            std::cerr << "FAIL [" << __LINE__ << "] " << msg << "\n";        \
        }                                                                    \
    } while (0)

static void print(const char* name, const LinearTree& t) {
    std::cerr << "  " << name << " (" << t.size() << "): ";
    for (std::size_t i = 0; i < t.size() && i < 40; ++i) std::cerr << t[i] << "  ";
    if (t.size() > 40) std::cerr << "...";
    std::cerr << "\n";
}

// 8x8 grid helper (D = 3), scaled onto the real DMAX grid.
constexpr int SMALL_D = 3;
static Quadrant Q(uint32_t x, uint32_t y, int level) {
    return Quadrant(x << (DMAX - SMALL_D), y << (DMAX - SMALL_D), level);
}

// ---------------------------------------------------------------------------
// Property checks
// ---------------------------------------------------------------------------

// Leaves tile the whole domain: first starts at Morton 0, each leaf ends
// exactly where the next starts, last ends at the final cell.
static bool isComplete(const LinearTree& t) {
    if (t.empty()) return false;
    if (t.front().morton() != 0) return false;
    for (std::size_t i = 0; i + 1 < t.size(); ++i)
        if (t[i].dld().morton() + 1 != t[i + 1].morton()) return false;
    return t.back().dld() == root.dld();
}

static bool isStrictlySorted(const LinearTree& t) {
    for (std::size_t i = 0; i + 1 < t.size(); ++i)
        if (!(t[i] < t[i + 1])) return false;
    return true;
}

// Reference linearise: sort + keep only quadrants that are not an ancestor
// of (or equal to) the next one. Used to compute the expected seed set.
static LinearTree referenceLinearised(LinearTree s) {
    std::sort(s.begin(), s.end());
    LinearTree r;
    for (std::size_t i = 0; i < s.size(); ++i) {
        bool drop = (i + 1 < s.size()) &&
                    (s[i] == s[i + 1] || s[i].isAncestorOf(s[i + 1]));
        if (!drop) r.push_back(s[i]);
    }
    return r;
}

// Minimal: no complete family of 4 siblings in which NONE is a seed
// (those 4 could have been replaced by their parent).
static bool isMinimal(const LinearTree& t, const std::set<Quadrant>& seeds) {
    for (std::size_t i = 0; i + 3 < t.size(); ++i) {
        if (t[i].level() == 0) continue;
        auto p = t[i].parent();
        bool family = true, anySeed = false;
        for (int k = 0; k < 4; ++k) {
            if (t[i + k].level() != t[i].level() || !(t[i + k].parent() == p)) family = false;
            if (seeds.count(t[i + k])) anySeed = true;
        }
        if (family && !anySeed) return false;
    }
    return true;
}

static void checkProperties(const LinearTree& seedsIn, const LinearTree& out,
                            const std::string& name) {
    CHECK(isStrictlySorted(out), name << ": output not strictly sorted (duplicates or wrong order)");
    CHECK(isComplete(out), name << ": output does not tile the domain (gap/overlap/missing end)");

    LinearTree lin = referenceLinearised(seedsIn);
    std::set<Quadrant> seedSet(lin.begin(), lin.end());
    for (const auto& s : lin)
        CHECK(std::binary_search(out.begin(), out.end(), s),
              name << ": linearised seed " << s << " missing from output");
    CHECK(isMinimal(out, seedSet), name << ": output not minimal (4 non-seed siblings)");
}

// Runs with several thread counts, checks properties and that every thread
// count gives exactly the 1-thread result.
static void runAll(const LinearTree& seeds, const std::string& name,
                   const LinearTree* expected = nullptr) {
    LinearTree ref = completeQuadtree(seeds, 1);
    checkProperties(seeds, ref, name + " [p=1]");
    if (expected) {
        bool ok = (ref == *expected);
        CHECK(ok, name << ": output differs from expected");
        if (!ok) { print("expected", *expected); print("got     ", ref); }
    }
    for (std::size_t p : {2, 3, 4, 7, 8, 16}) {
        LinearTree out = completeQuadtree(seeds, p);
        bool same = (out == ref);
        CHECK(same, name << ": p=" << p << " differs from p=1");
        if (!same) { print("p=1", ref); print("p=?", out); return; }
    }
}

// ---------------------------------------------------------------------------
// Edge cases and hand-worked examples (8x8 grid)
// ---------------------------------------------------------------------------
static void handCases() {
    LinearTree e;

    // Empty input -> just the root.
    e = {root};
    runAll({}, "empty input", &e);

    // Only the root.
    runAll({root}, "root only", &e);

    // Root plus a child: linearise drops the root, siblings get added.
    e = {Q(0, 0, 1), Q(4, 0, 1), Q(0, 4, 1), Q(4, 4, 1)};
    runAll({root, Q(0, 0, 1)}, "root + child (overlap)", &e);

    // One level-1 quadrant in each position (first, middle, middle, last).
    runAll({Q(0, 0, 1)}, "single seed (0,0,1)", &e);
    runAll({Q(4, 0, 1)}, "single seed (4,0,1)", &e);
    runAll({Q(0, 4, 1)}, "single seed (0,4,1)", &e);
    runAll({Q(4, 4, 1)}, "single seed (4,4,1) - covers last cell, anchor not corner", &e);

    // Finest cell at the origin.
    e = {Q(0, 0, 3), Q(1, 0, 3), Q(0, 1, 3), Q(1, 1, 3),
         Q(2, 0, 2), Q(0, 2, 2), Q(2, 2, 2),
         Q(4, 0, 1), Q(0, 4, 1), Q(4, 4, 1)};
    runAll({Q(0, 0, 3)}, "single seed: first finest cell", &e);

    // Finest cell at the very end of the domain (7,7,3).
    e = {Q(0, 0, 1), Q(4, 0, 1), Q(0, 4, 1),
         Q(4, 4, 2), Q(6, 4, 2), Q(4, 6, 2),
         Q(6, 6, 3), Q(7, 6, 3), Q(6, 7, 3), Q(7, 7, 3)};
    runAll({Q(7, 7, 3)}, "single seed: last finest cell (8x8 scale)", &e);

    // The true last finest cell of the full DMAX grid.
    {
        uint32_t last = (1u << DMAX) - 1;
        runAll({Quadrant(last, last, DMAX)}, "single seed: last finest cell (full depth)");
        runAll({Quadrant(0u, 0u, DMAX)}, "single seed: first finest cell (full depth)");
    }

    // Two seeds, duplicates in input.
    runAll({Q(0, 0, 3), Q(0, 0, 3), Q(7, 7, 3), Q(7, 7, 3)}, "duplicates");

    // Seeds that are already a complete tree: output == input.
    e = {Q(0, 0, 2), Q(2, 0, 2), Q(0, 2, 2), Q(2, 2, 2),
         Q(4, 0, 1), Q(0, 4, 1), Q(4, 4, 1)};
    runAll(e, "already complete", &e);
}

// ---------------------------------------------------------------------------
// Random seed sets
// ---------------------------------------------------------------------------
static Quadrant randomQuadrant(std::mt19937_64& rng, int minLevel, int maxLevel) {
    int level = minLevel + static_cast<int>(rng() % (maxLevel - minLevel + 1));
    uint32_t size = 1u << (DMAX - level);
    uint32_t cells = 1u << level;
    uint32_t x = static_cast<uint32_t>(rng() % cells) * size;
    uint32_t y = static_cast<uint32_t>(rng() % cells) * size;
    return Quadrant(x, y, level);
}

static void randomCases(int trials, int nSeedsMax, int maxLevel, unsigned seed) {
    std::mt19937_64 rng(seed);
    for (int t = 0; t < trials; ++t) {
        int n = 1 + static_cast<int>(rng() % nSeedsMax);
        LinearTree seeds;
        for (int i = 0; i < n; ++i) seeds.push_back(randomQuadrant(rng, 1, maxLevel));
        std::sort(seeds.begin(), seeds.end());   // precondition: sorted (overlaps allowed)
        int before = g_failures;
        runAll(seeds, "random #" + std::to_string(t));
        if (g_failures != before) { print("seeds", seeds); return; }
    }
}

int main() {
    handCases();
    randomCases(300, 5, 6, 1);          // few seeds: more threads than seeds
    randomCases(300, 200, 10, 2);       // medium
    randomCases(20, 20000, DMAX, 3);    // large, full depth

    std::cout << (g_failures == 0 ? "ALL PASSED" : "FAILURES") << ": "
              << g_checks - g_failures << "/" << g_checks << " checks passed\n";
    return g_failures == 0 ? 0 : 1;
}