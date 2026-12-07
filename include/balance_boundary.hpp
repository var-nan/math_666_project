#pragma once
// boundary balancing (Algorithm 11, steps 3-5, shared-memory version).
//
// After localBalance(), every block is balanced internally. Remaining 2:1
// violations can only involve a fine leaf that touches its block's boundary
// (insulation layer, Property 1 / Section 3.5.5): interior leaves are already
// balanced against all their neighbours and cannot force splits.
//
// Ripple, round-based variant of Algorithm 9:
//   D  <- leaves touching their block's boundary                  (Alg. 11, step 3)
//   repeat
//     for every candidate q (in parallel):                         (Alg. 9, lines 5-9)
//        search the leaf containing each same-size neighbour cell of q
//        ("maximum lower bound" search, Section 3.5.3);
//        mark it if it is >= 2 levels coarser than q
//     split every marked leaf into its 4 children (parallel rebuild)
//     candidates <- the new children (they can create new violations)
//                   + the candidates that marked something (a leaf 3+ levels
//                     coarser needs several rounds of splitting)
//   until nothing is marked
//
// Splitting a leaf by one level per round, only when forced, yields the unique
// least balanced refinement (paper, footnote 3): the same tree as the
// level-by-level Algorithm 9 and as the brute-force reference.
// The searches within a round are independent -> parallel; there is no
// iterative communication because all blocks live in shared memory.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>
#include "octant.hpp"
#include "balance_parallel.hpp"
#include "construct.hpp"


struct BoundaryStats {
    std::size_t boundaryLeaves = 0;   // |D|
    std::size_t rounds = 0;           // ripple rounds that split something
    std::size_t splits = 0;           // leaves split in total
};

// Does leaf q (inside block b) touch b's boundary?
inline bool touchesBlockBoundary(const Quadrant& q, const Quadrant& b) {
    const std::uint64_t qx = q.x(), qy = q.y(), qs = q.size();
    const std::uint64_t bx = b.x(), by = b.y(), bs = b.size();
    return qx == bx || qy == by || qx + qs == bx + bs || qy + qs == by + bs;
}

// Balances `tree` in place. `owner` (optional, same length as tree) is kept in
// sync: children inherit their parent's owner.
inline void boundaryBalance(LinearTree& tree, const std::vector<BalanceBlock>& blocks,
                            std::size_t n_threads, std::vector<int>* owner = nullptr,
                            BoundaryStats* stats = nullptr, PhaseTimes* times = nullptr) {
    Timer timer;
    const int p = static_cast<int>(n_threads);

    // ---- D: boundary leaves of every block (parallel over blocks) ----------
    std::vector<std::size_t> cand;
    {
        std::vector<std::uint64_t> w;
        w.reserve(blocks.size());
        for (const auto& b : blocks) w.push_back((b.hi - b.lo) + 1);
        auto off = partitionWeighted(w, n_threads);
        std::vector<std::vector<std::size_t>> part(n_threads);
        parallelRun(p, [&](int tid) {
            std::vector<std::size_t> local;
            for (std::size_t k = off[tid]; k < off[tid + 1]; ++k) {
                const auto& b = blocks[k];
                if (b.hi - b.lo == 1) { local.push_back(b.lo); continue; }   // block is one leaf
                for (std::size_t i = b.lo; i < b.hi; ++i)
                    if (touchesBlockBoundary(tree[i], b.q)) local.push_back(i);
            }
            part[tid] = std::move(local);
        });
        for (auto& v : part) cand.insert(cand.end(), v.begin(), v.end());
    }
    if (stats) stats->boundaryLeaves = cand.size();

    std::vector<std::vector<std::size_t>> marksPerThread(n_threads);
    std::vector<std::vector<std::size_t>> activePerThread(n_threads);

    for (;;) {
        // ---- mark: leaves >= 2 levels coarser than a candidate's neighbour ----
        auto off = equalOffsets(cand.size(), n_threads);
        parallelRun(p, [&](int tid) {
            std::vector<std::size_t> local, active;
            for (std::size_t k = off[tid]; k < off[tid + 1]; ++k) {
                const Quadrant q = tree[cand[k]];
                const int l = q.level();
                if (l < 2) continue;
                auto [nbrs, cnt] = q.neighbors();
                bool marked = false;
                for (int i = 0; i < cnt; ++i) {
                    const std::size_t j = findContaining(tree, nbrs[i].dfd());
                    if (j != NPOS && tree[j].level() < l - 1) { local.push_back(j); marked = true; }
                }
                if (marked) active.push_back(cand[k]);
            }
            marksPerThread[tid] = std::move(local);
            activePerThread[tid] = std::move(active);
        });

        std::vector<std::size_t> marks;
        for (auto& v : marksPerThread) { marks.insert(marks.end(), v.begin(), v.end()); v.clear(); }
        if (marks.empty()) break;
        std::sort(marks.begin(), marks.end());
        marks.erase(std::unique(marks.begin(), marks.end()), marks.end());

        // ---- split: rebuild the tree with each marked leaf -> 4 children ------
        // old index i moves to i + 3 * (#marks before i)   (parallel over old indices)
        const std::size_t n = tree.size(), m = marks.size();
        LinearTree next(n + 3 * m);
        std::vector<int> nextOwner;
        if (owner) nextOwner.resize(n + 3 * m);

        auto o2 = equalOffsets(n, n_threads);
        parallelRun(p, [&](int tid) {
            std::size_t i = o2[tid];
            std::size_t k = static_cast<std::size_t>(
                std::lower_bound(marks.begin(), marks.end(), i) - marks.begin());
            for (; i < o2[tid + 1]; ++i) {
                const std::size_t dst = i + 3 * k;
                if (k < m && marks[k] == i) {
                    const auto ch = tree[i].children();
                    for (int c = 0; c < 4; ++c) {
                        next[dst + c] = ch[c];
                        if (owner) nextOwner[dst + c] = (*owner)[i];
                    }
                    ++k;
                } else {
                    next[dst] = tree[i];
                    if (owner) nextOwner[dst] = (*owner)[i];
                }
            }
        });

        // new candidates: the children just created, plus the candidates that
        // forced a split (re-checked: their coarse neighbour may still be too coarse)
        std::vector<std::size_t> active;
        for (auto& v : activePerThread) { active.insert(active.end(), v.begin(), v.end()); v.clear(); }
        cand.clear();
        cand.reserve(4 * m + active.size());
        for (std::size_t k = 0; k < m; ++k)
            for (int c = 0; c < 4; ++c) cand.push_back(marks[k] + 3 * k + c);
        for (std::size_t i : active) {
            const std::size_t k = static_cast<std::size_t>(
                std::lower_bound(marks.begin(), marks.end(), i) - marks.begin());
            if (k < m && marks[k] == i) continue;            // it was split: its children are candidates
            cand.push_back(i + 3 * k);                       // its new index
        }

        tree.swap(next);
        if (owner) owner->swap(nextOwner);
        if (stats) { ++stats->rounds; stats->splits += m; }
    }
    if (times) times->boundary = timer.seconds();
}