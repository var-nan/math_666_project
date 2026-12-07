#ifndef FEM_BALANCE_HPP
#define FEM_BALANCE_HPP

#include "octant.hpp"
#include "linear_tree.hpp"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <vector>
#include <cassert>

constexpr std::size_t NPOS = std::numeric_limits<std::size_t>::max();

// Index of the greatest element of the sorted tree that is <= key, or NPOS.
// In a COMPLETE linear tree, with key a finest-level cell (e.g. q.dfd()),
// this is exactly the leaf containing that cell.
// In an incomplete tree the result may not contain the key: check with
// isAncestorOf / == before trusting it (paper, end of Section 3.5.3).
inline std::size_t findContaining(const LinearTree& tree, Quadrant key) {
    auto it = std::upper_bound(tree.begin(), tree.end(), key);
    if (it == tree.begin()) return NPOS;
    return static_cast<std::size_t>(it - tree.begin()) - 1;
}

// Pre: tree is sorted, linear and complete.
// Balanced (0-balance): no two leaves that share an edge OR a corner differ
// by more than one level.
//
// It is enough to look for COARSER neighbours: for each leaf q (level l) and
// each same-size neighbour cell c of q, find the leaf containing c's first
// finest cell. If that leaf is coarser than l-1, it touches q and violates
// 2:1. Every violating pair (fine f, coarse C) is found from f, because
// f's same-size neighbour cell in C's direction lies inside C (aligned cells
// either nest or are disjoint, Property 5).
//
// If `violation` is non-null, the first offending pair is stored there.
inline bool isBalanced(const LinearTree& tree,
                       std::pair<Quadrant, Quadrant>* violation = nullptr) {
    for (const Quadrant& q : tree) {
        const int l = q.level();
        if (l < 2) continue;                       // nothing can be 2 levels coarser
        auto [nbrs, k] = q.neighbors();
        for (int i = 0; i < k; ++i) {
            std::size_t j = findContaining(tree, nbrs[i].dfd());
            if (j == NPOS) continue;               // cannot happen in a complete tree
            if (tree[j].level() < l - 1) {
                if (violation) *violation = {q, tree[j]};
                return false;
            }
        }
    }
    return true;
}

// Reference balancer for tests: repeatedly split every leaf that is >= 2 levels
// coarser than some neighbour, until nothing changes. Produces the unique
// least balanced refinement (paper, footnote 3). O(n log n) per pass, up to
// ~DMAX passes: fine for test-sized trees only.
inline LinearTree bruteForceBalance(LinearTree tree) {
    for (;;) {
        std::vector<char> split(tree.size(), 0);
        bool any = false;
        for (const Quadrant& q : tree) {
            const int l = q.level();
            if (l < 2) continue;
            auto [nbrs, k] = q.neighbors();
            for (int i = 0; i < k; ++i) {
                std::size_t j = findContaining(tree, nbrs[i].dfd());
                if (j != NPOS && tree[j].level() < l - 1) { split[j] = 1; any = true; }
            }
        }
        if (!any) return tree;
        LinearTree next;
        next.reserve(tree.size() + 3 * tree.size() / 4);
        for (std::size_t i = 0; i < tree.size(); ++i) {
            if (split[i]) { auto ch = tree[i].children(); next.insert(next.end(), ch.begin(), ch.end()); }
            else next.push_back(tree[i]);
        }
        tree.swap(next);                           // children replace parent in place: still sorted
    }
}


inline LinearTree balanceSubtree(Quadrant block, std::span<const Quadrant> leaves) {
    const int block_level = block.level();

    // W, split by level: bucket[l] holds the level-1 quadrants still to process 
    // (input leaves + quadrants generated from level below)
    std::array<std::vector<Quadrant>, DMAX+1> bucket;
    int max_l = block_level;
    for (const Quadrant& x : leaves) {
        if (x == block) continue;
        assert(block.isAncestorOf(x) && "Balance subtree: leaf outside the block");
        bucket[x.level()].push_back(x);
        max_l = std::max(max_l, x.level());
    }

    LinearTree R;
    R.reserve(4 * leaves.size() + 4);

    // finest level first, up to (not including) the blocks' level
    for (int l = max_l; l > block_level; l--) {
        auto& Q = bucket[l];
        if (Q.empty()) continue;

        // sort, remove duplicates, keep one quadrant per sibling family.
        // after sorting, siblings are adjacent, so one pass comparing parents is enough.
        std::sort(Q.begin(), Q.end());
        Q.erase(std::unique(Q.begin(), Q.end()), Q.end());

        bool have_prev = false;
        Quadrant prev_parent{};
        for (const Quadrant& t : Q) {
            const Quadrant p = t.parent();
            if (have_prev && prev_parent == p) continue; // sibling already represented.
            have_prev = true;
            prev_parent = p;

            // insert all siblings to result list
            const auto children = p.children();
            R.insert(R.end(), children.begin(), children.end());

            // neighbors of P(t) are at level l-1, kept only if inside the block.
            auto [nbrs, k] = p.neighbors();
            for (int i = 0; i < k; i++) 
                if (block.isAncestorOf(nbrs[i]))
                    bucket[l-1].push_back(nbrs[i]);
        }
        Q.clear();
        Q.shrink_to_fit();
    }

    if (R.empty()) return {block};

    // R has no exact duplicates, but it has overlaps: a quadrant added as a sibling at level l may
    // also have finer descendants added at deeper levels. Sorting puts each such ancestor right before
    // its descendants and linearize removes them.
    std::sort(R.begin(), R.end());
    linearise(R);
    return R;
}

#endif