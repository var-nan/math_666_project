// Tests for completeRegion(a, b).
//
// Build:
//   g++ -std=c++20 -O1 -g -fsanitize=address,undefined -Wall -Wextra
//       -I<your src dir> test_complete_region.cpp -o test_complete_region
//
// Assumed API (adjust the includes/names to match your code):
//   Quadrant(uint32_t x, uint32_t y, int level)
//   q.level(), q.morton(), q.parent(), q.dld(), q.isAncestorOf(b), q.children()
//   operator<, operator==, operator<< on Quadrant
//   using LinearTree = std::vector<Quadrant>;
//   void completeRegion(Quadrant a, Quadrant b, LinearTree& out);  // appends to out

#include "octant.hpp"          // <-- your Quadrant header
#include "linear_tree.hpp"  // <-- wherever completeRegion lives

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <random>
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
    for (const auto& q : t) std::cerr << q << "  ";
    std::cerr << "\n";
}

// ---------------------------------------------------------------------------
// The hand-worked examples use a small 8x8 grid (D = 3). Q() maps a quadrant
// of that small grid onto the real DMAX grid: anchors are scaled by
// 2^(DMAX - 3), the level stays the same, so the geometry is identical.
// ---------------------------------------------------------------------------
constexpr int SMALL_D = 3;
static Quadrant Q(uint32_t x, uint32_t y, int level) {
    return Quadrant(x << (DMAX - SMALL_D), y << (DMAX - SMALL_D), level);
}

static LinearTree run(Quadrant a, Quadrant b) {
    LinearTree out;
    completeRegion(a, b, out);
    return out;
}

// ---------------------------------------------------------------------------
// Property checks, reused by the hand-made and random tests
// ---------------------------------------------------------------------------

// [a] + out + [b] must tile the Z-curve with no gaps and no overlaps:
// each quadrant ends exactly where the next one begins.
static bool isContiguous(Quadrant a, const LinearTree& out, Quadrant b) {
    LinearTree all;
    all.push_back(a);
    all.insert(all.end(), out.begin(), out.end());
    all.push_back(b);
    for (std::size_t i = 0; i + 1 < all.size(); ++i)
        if (all[i].dld().morton() + 1 != all[i + 1].morton()) return false;
    return true;
}

// Minimal output: no 4 consecutive quadrants form a full sibling family
// (if they did, their parent should have been emitted instead).
static bool isMinimal(const LinearTree& out) {
    for (std::size_t i = 0; i + 3 < out.size(); ++i) {
        if (out[i].level() == 0) continue;
        auto p = out[i].parent();
        bool family = true;
        for (int k = 1; k < 4; ++k)
            if (out[i + k].level() != out[i].level() || !(out[i + k].parent() == p))
                family = false;
        if (family) return false;
    }
    return true;
}

static bool isStrictlySorted(const LinearTree& t) {
    for (std::size_t i = 0; i + 1 < t.size(); ++i)
        if (!(t[i] < t[i + 1])) return false;
    return true;
}

static void checkProperties(Quadrant a, Quadrant b, const LinearTree& out,
                            const std::string& name) {
    CHECK(isStrictlySorted(out), name << ": output not in strict Morton order");
    CHECK(isContiguous(a, out, b), name << ": [a] + out + [b] has a gap or overlap");
    CHECK(isMinimal(out), name << ": output contains a full sibling family (not minimal)");
    for (const auto& w : out) {
        CHECK(a < w && w < b, name << ": " << w << " is not strictly between a and b");
        CHECK(!w.isAncestorOf(b) && !w.isAncestorOf(a),
              name << ": " << w << " overlaps a or b");
    }
}

// ---------------------------------------------------------------------------
// Hand-worked cases (8x8 grid)
// ---------------------------------------------------------------------------
static void expectExactly(const std::string& name, Quadrant a, Quadrant b,
                          const LinearTree& expected) {
    auto out = run(a, b);
    bool ok = (out == expected);
    CHECK(ok, name << ": output differs from expected");
    if (!ok) { print("expected", expected); print("got     ", out); }
    checkProperties(a, b, out, name);
}

static void handCases() {
    // 1. Two opposite children of the root: the two middle children fill the gap.
    expectExactly("root children 0..3",
                  Q(0, 0, 1), Q(4, 4, 1),
                  {Q(4, 0, 1), Q(0, 4, 1)});

    // 2. Finest cell in the corner up to the second level-1 quadrant.
    expectExactly("finest corner cell to (4,0,1)",
                  Q(0, 0, 3), Q(4, 0, 1),
                  {Q(1, 0, 3), Q(0, 1, 3), Q(1, 1, 3),
                   Q(2, 0, 2), Q(0, 2, 2), Q(2, 2, 2)});

    // 3. Adjacent siblings: nothing in between.
    expectExactly("adjacent siblings",
                  Q(0, 0, 2), Q(2, 0, 2),
                  {});

    // 4. The ancestor trap: (4,0,1) lies between a and b in Morton order
    //    but is b's parent, so it must NOT appear.
    {
        Quadrant a = Q(0, 0, 2), b = Q(4, 0, 2);
        auto out = run(a, b);
        bool hasParentOfB =
            std::find(out.begin(), out.end(), Q(4, 0, 1)) != out.end();
        CHECK(!hasParentOfB, "ancestor trap: output contains b's parent (4,0,1)");
        expectExactly("ancestor trap", a, b,
                      {Q(2, 0, 2), Q(0, 2, 2), Q(2, 2, 2)});
    }

    // 5. Very first and very last finest cells of the small grid:
    //    output plus endpoints must tile the whole domain.
    {
        Quadrant a = Q(0, 0, 3), b = Q(7, 7, 3);
        auto out = run(a, b);
        checkProperties(a, b, out, "whole domain (small grid)");
    }

    // 6. Different levels and far apart, on the real DMAX grid:
    //    first finest cell of the domain up to the last level-1 quadrant.
    {
        uint32_t half = 1u << (DMAX - 1);
        Quadrant a(0u, 0u, DMAX);
        Quadrant b(half, half, 1);
        auto out = run(a, b);
        checkProperties(a, b, out, "deepest corner to last quadrant");
        // the coarse middle quadrants must appear unsplit
        CHECK(std::find(out.begin(), out.end(), Quadrant(half, 0u, 1)) != out.end(),
              "deepest corner: (half,0,1) missing or split");
        CHECK(std::find(out.begin(), out.end(), Quadrant(0u, half, 1)) != out.end(),
              "deepest corner: (0,half,1) missing or split");
    }

    // 7. Append semantics: completeRegion must APPEND to out, not clear or
    //    overwrite what is already there (CompleteOctree relies on this).
    {
        LinearTree out = {Q(0, 0, 3)};                 // pre-existing content
        completeRegion(Q(0, 0, 3), Q(4, 0, 1), out);   // appends 6 quadrants
        completeRegion(Q(4, 0, 1), Q(4, 4, 1), out);   // appends (0,4,1)
        out.push_back(Q(4, 4, 1));
        LinearTree expected = {Q(0, 0, 3),
                               Q(1, 0, 3), Q(0, 1, 3), Q(1, 1, 3),
                               Q(2, 0, 2), Q(0, 2, 2), Q(2, 2, 2),
                               Q(0, 4, 1),
                               Q(4, 4, 1)};
        bool ok = (out == expected);
        CHECK(ok, "append semantics: existing content changed or output misplaced");
        if (!ok) { print("expected", expected); print("got     ", out); }
    }
}

// ---------------------------------------------------------------------------
// Random non-overlapping pairs
// ---------------------------------------------------------------------------
static Quadrant randomQuadrant(std::mt19937_64& rng, int maxLevel) {
    int level = static_cast<int>(rng() % (maxLevel + 1));
    uint32_t size = 1u << (DMAX - level);
    uint32_t cells = 1u << level;                // cells per side at this level
    uint32_t x = static_cast<uint32_t>(rng() % cells) * size;
    uint32_t y = static_cast<uint32_t>(rng() % cells) * size;
    return Quadrant(x, y, level);
}

static void randomCases(int trials, int maxLevel, unsigned seed) {
    std::mt19937_64 rng(seed);
    int done = 0;
    while (done < trials) {
        Quadrant a = randomQuadrant(rng, maxLevel);
        Quadrant b = randomQuadrant(rng, maxLevel);
        if (a == b || a.isAncestorOf(b) || b.isAncestorOf(a)) continue;   // must not overlap
        if (b < a) std::swap(a, b);

        int before = g_failures;
        auto out = run(a, b);
        checkProperties(a, b, out, "random");
        if (g_failures != before) {           // print the first failing case and stop
            std::cerr << "  a = " << a << "\n  b = " << b << "\n";
            print("out", out);
            return;
        }
        ++done;
    }
}

int main() {
    handCases();
    randomCases(20000, 6, 1);      // shallow trees: many small cases
    randomCases(20000, DMAX, 2);   // full depth: long splitting chains

    std::cout << (g_failures == 0 ? "ALL PASSED" : "FAILURES") << ": "
              << g_checks - g_failures << "/" << g_checks << " checks passed\n";
    return g_failures == 0 ? 0 : 1;
}