// Tests for balanceSubtree (Algorithm 7).
// Build: g++ -std=c++20 -O1 -g -fsanitize=address,undefined -Wall -Wextra -pthread
//            -I<src> test_balance_subtree.cpp -o test_balance_subtree
// Also writes seed_before.csv / seed_after.csv for:
//   python3 plot_tree.py seed_before.csv seed_after.csv --titles "Before" "After" -o seed.pdf
#include "octree.hpp"

#include <iostream>
#include <random>

static int fails = 0, checks = 0;
#define CHECK(c, m) do { ++checks; if (!(c)) { ++fails; std::cerr << "FAIL [" << __LINE__ << "] " << m << "\n"; } } while (0)

// Leaves of `tree` inside block (or equal to it), in order.
static LinearTree inside(const LinearTree& tree, Quadrant block) {
    LinearTree r;
    for (auto& q : tree) if (q == block || block.isAncestorOf(q)) r.push_back(q);
    return r;
}

// Complete within the block: leaves tile [block.dfd, block.dld] on the Z-curve.
static bool completeIn(const LinearTree& t, Quadrant block) {
    if (t.empty() || t.front().morton() != block.morton()) return false;
    for (std::size_t i = 0; i + 1 < t.size(); ++i)
        if (t[i].dld().morton() + 1 != t[i + 1].morton()) return false;
    return t.back().dld() == block.dld();
}

// Brute-force balance restricted to a block (only pairs inside the block count).
static LinearTree bruteInBlock(LinearTree t, Quadrant block) {
    for (;;) {
        std::vector<char> split(t.size(), 0);
        bool any = false;
        for (auto& q : t) {
            int l = q.level();
            auto [nb, k] = q.neighbors();
            for (int i = 0; i < k; ++i) {
                if (!(block.isAncestorOf(nb[i]) || nb[i] == block)) continue;
                std::size_t j = findContaining(t, nb[i].dfd());
                if (j != NPOS && t[j].level() < l - 1) { split[j] = 1; any = true; }
            }
        }
        if (!any) return t;
        LinearTree nx;
        for (std::size_t i = 0; i < t.size(); ++i) {
            if (split[i]) { auto c = t[i].children(); nx.insert(nx.end(), c.begin(), c.end()); }
            else nx.push_back(t[i]);
        }
        t.swap(nx);
    }
}

static void wholeDomain(const LinearTree& tree, const std::string& name) {
    LinearTree out = balanceSubtree(root, tree);
    LinearTree ref = bruteForceBalance(tree);
    std::pair<Quadrant, Quadrant> v;
    CHECK(completeIn(out, root), name << ": not complete");
    CHECK(isBalanced(out, &v), name << ": not balanced (" << v.first << " vs " << v.second << ")");
    CHECK(out == ref, name << ": differs from bruteForceBalance (" << out.size() << " vs " << ref.size() << " leaves)");
}

int main() {
    // --- edge cases
    CHECK((balanceSubtree(root, LinearTree{}) == LinearTree{root}), "empty input -> {root}");
    CHECK((balanceSubtree(root, LinearTree{root}) == LinearTree{root}), "{root} -> {root}");
    {
        Quadrant b(0u, 0u, 2);
        CHECK((balanceSubtree(b, LinearTree{b}) == LinearTree{b}), "block that is its own leaf");
    }

    // --- a single finest-level seed in the middle of the domain
    {
        uint32_t mid = (1u << (DMAX - 1)) + 12345;
        Quadrant seed(mid & ~((1u << (DMAX - 12)) - 1), mid & ~((1u << (DMAX - 12)) - 1), 12);
        LinearTree before = completeQuadtree({seed}, 1);
        LinearTree after = balanceSubtree(root, before);
        writeTreeCSV("seed_before.csv", before);
        writeTreeCSV("seed_after.csv", after);
        wholeDomain(before, "single seed");
    }

    // --- whole domain, trees from points: must equal the unique least balanced refinement
    for (int s = 1; s <= 30; ++s) {
        Points pts = (s % 3 == 0) ? uniformPoints(300, s)
                   : (s % 3 == 1) ? gaussianPoints(300, 0.05, s)
                                  : circlePoints(300, 0.3, 0.0, s);
        LinearTree tree = points2Octree(pts, 1, 1);
        wholeDomain(tree, "points seed " + std::to_string(s));
    }

    // --- sparse input (not a complete tree): a few random seeds only
    {
        std::mt19937_64 g(5);
        for (int rep = 0; rep < 30; ++rep) {
            LinearTree seeds;
            int n = 1 + g() % 6;
            for (int i = 0; i < n; ++i) {
                int l = 3 + g() % 10;
                uint32_t sz = 1u << (DMAX - l), cells = 1u << l;
                seeds.emplace_back(uint32_t(g() % cells) * sz, uint32_t(g() % cells) * sz, l);
            }
            std::sort(seeds.begin(), seeds.end());
            LinearTree complete = completeQuadtree(seeds, 1);
            // balancing the seeds alone must give the same result as balancing their completion
            LinearTree a = balanceSubtree(root, seeds);
            LinearTree b = balanceSubtree(root, complete);
            CHECK(completeIn(a, root), "sparse " << rep << ": not complete");
            CHECK(isBalanced(a), "sparse " << rep << ": not balanced");
            CHECK(a == b, "sparse " << rep << ": seeds-only result differs from completed-tree result");
            CHECK(a == bruteForceBalance(complete), "sparse " << rep << ": differs from brute force");
        }
    }

    // --- inside a block: complete within the block, balanced within the block, minimal
    for (int s = 1; s <= 20; ++s) {
        LinearTree tree = points2Octree(gaussianPoints(400, 0.08, s), 1, 1);
        for (Quadrant block : {Quadrant(0u, 0u, 1), Quadrant(1u << (DMAX - 1), 1u << (DMAX - 1), 1),
                               Quadrant(1u << (DMAX - 2), 1u << (DMAX - 2), 2),
                               Quadrant(3u << (DMAX - 3), 3u << (DMAX - 3), 3)}) {
            LinearTree in = inside(tree, block);
            if (in.empty()) continue;   // block lies inside a coarser leaf: not a valid block
            LinearTree out = balanceSubtree(block, in);
            CHECK(completeIn(out, block), "block test " << s << " " << block << ": not complete in block");
            CHECK(out == bruteInBlock(in, block), "block test " << s << " " << block << ": differs from brute force in block");
        }
    }

    std::cout << (fails ? "FAILURES" : "ALL PASSED") << ": " << checks - fails << "/" << checks << "\n";
    return fails != 0;
}
