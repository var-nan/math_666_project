#ifndef FEM_BALANCE_PARALLEL_HPP
#define FEM_BALANCE_PARALLEL_HPP

// Steps 2-3: blocks for balancing + parallel local (intra-block) balancing.
// Shared-memory version of Algorithm 11, steps 1-2:
//   B <- BlockPartition(L)       (here: refine() on the leaves + weighted partition)
//   C <- BalanceSubtree(B, L)    (every block independently, in parallel)
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "octant.hpp"
#include "balance.hpp"
#include "construct.hpp"

struct BalanceBlock {
    Quadrant q;            // the block
    std::size_t lo, hi;    // its leaves: tree[lo, hi)
};

// Coarse blocks over a complete linear tree (our BlockPartition).
//
// refine() is run with the LEAVES as keys: the "count" of a quadrant is then the
// number of leaves inside it, and refinement stops at the first quadrant with
// at most T leaves.
//   * disjoint, cover the domain, Morton order: refine() emits a complete tree
//   * every leaf lies in exactly one block, never a block inside a leaf:
//     a quadrant is only split if it holds > T >= 1 leaves, so it is not itself
//     a leaf and its region is tiled by leaves inside it -> every child holds >= 1
//   * each block's leaves come out as the range [lo, hi): no searching needed
inline std::vector<BalanceBlock> makeBalanceBlocks(const LinearTree& tree, std::size_t n_threads,
                                                   std::size_t blocksPerThread = 8) {
    const std::size_t n = tree.size();
    const std::size_t T = std::max<std::size_t>(1, n / (blocksPerThread * n_threads));
    std::vector<BalanceBlock> blocks;
    refine(root, 0, n, tree, /*nMax=*/T, /*T=*/T,
           [&](Quadrant q, std::size_t lo, std::size_t hi) { blocks.push_back({q, lo, hi}); });
    return blocks;
}

struct LocalBalanceResult {
    LinearTree tree;                         // complete; balanced inside every block
    std::vector<int> owner;                  // thread that produced each leaf (for plots)
    std::vector<BalanceBlock> blocks;        // same blocks, lo/hi now index into `tree`
};

// Balance every block independently, in parallel (Algorithm 11, step 2).
// Cross-block violations remain; they are fixed by the boundary stage.
inline LocalBalanceResult localBalance(const LinearTree& tree, std::size_t n_threads,
                                       std::size_t blocksPerThread = 8, PhaseTimes *times = nullptr) {

    Timer timer;
    auto blocks = makeBalanceBlocks(tree, n_threads, blocksPerThread);
    if (times) {
        times->blocks = timer.seconds();
        timer.restart();
    }

    // work of a block ~ its number of leaves (+1: even a trivial block costs something)
    std::vector<std::uint64_t> w;
    w.reserve(blocks.size());
    for (const auto& b : blocks) w.push_back((b.hi - b.lo) + 1);
    const auto offsets = partitionWeighted(w, n_threads);

    struct alignas(64) Slot {
        LinearTree tree;
        std::vector<std::size_t> blockSize;   // output leaves per block, in block order
    };
    std::vector<Slot> outs(n_threads);

    parallelRun(static_cast<int>(n_threads), [&](int tid) {
        Slot s;
        for (std::size_t i = offsets[tid]; i < offsets[tid + 1]; ++i) {
            const auto& b = blocks[i];
            LinearTree r = balanceSubtree(b.q, std::span<const Quadrant>(tree).subspan(b.lo, b.hi - b.lo));
            s.blockSize.push_back(r.size());
            s.tree.insert(s.tree.end(), r.begin(), r.end());
        }
        outs[tid] = std::move(s);
    });

    LocalBalanceResult res;
    std::size_t total = 0;
    for (const auto& s : outs) total += s.tree.size();
    res.tree.reserve(total);
    res.owner.reserve(total);
    std::size_t bi = 0;
    for (std::size_t t = 0; t < n_threads; ++t) {
        res.tree.insert(res.tree.end(), outs[t].tree.begin(), outs[t].tree.end());
        res.owner.insert(res.owner.end(), outs[t].tree.size(), static_cast<int>(t));
        for (std::size_t sz : outs[t].blockSize) {                // re-index blocks into the new tree
            std::size_t lo = (bi == 0) ? 0 : res.blocks.back().hi;
            res.blocks.push_back({blocks[bi].q, lo, lo + sz});
            ++bi;
        }
    }
    if (times) times->local = timer.seconds();
    return res;
}

#endif