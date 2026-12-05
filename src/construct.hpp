#ifndef FEM_CONSTRUCT_HPP
#define FEM_CONSTRUCT_HPP

#include <iostream>
#include <vector>
#include <algorithm>

#include "octant.hpp"
#include "linear_tree.hpp"
#include "utils.hpp"

/// @brief Constructs a minimal linear quadtree between the two quadrants.
/// it doesn't add Quadrant a and b to the tree.
/// @param tree: appends the generated quadtree to this parameter.
void completeRegion(Quadrant a, Quadrant b, LinearTree& tree) {
    assert(a < b && !a.isAncestorOf(b));

    auto ancestor = nearestCommonAncestor(a,b);

    int i = 0;
    std::array<Quadrant, 4*DMAX> st; // LIFO stack.
    st[i++] = ancestor;

    while (i > 0) {
        auto current = st[--i];

        if (a < current && current < b && !current.isAncestorOf(b))      
            // if quadrant is completely between a and b, then add it to the tree.
            tree.push_back(current);
        else if (current.isAncestorOf(a) || current.isAncestorOf(b)) {
            // quadrant is an ancestor, some childs will not be in the range. So add
            // the childs to the queue for further checking.
            auto children = current.children();
            // push the children in reverse order, so that the stack elements are
            // processed in correct order. This will automatically builds the Quadtree
            // in z-order.
            for (auto it = children.rbegin(); it != children.rend(); ++it)
                st[i++] = *it;
        }
    }
}

/// @brief Constructs a complete linear quadtree from a partial (incomplete) set of quadrants
/// in parallel.
/// @param quadrants  : a sorted list of quadrants.
/// @param n_threads  : number of threads to run in parallel.
/// @return the complete linear quadtree.
LinearTree completeQuadtree(std::vector<Quadrant> quadrants, std::size_t n_threads) {

    if (quadrants.empty()) return {root};
    if (quadrants.size() == 1 && quadrants[0] == root) return quadrants;

    // remove duplicates and linearize.
    linearise(quadrants);
    
    auto offsets = partition(quadrants.size(), n_threads);

    std::vector<Payload<Quadrant>> outs(n_threads);

    // this should call completeRegion inside.
    parallelRun(n_threads, [&](std::size_t tid) {

        LinearTree local_tree;
        std::size_t start = offsets[tid], end = offsets[tid+1]; std::size_t current = start;
        if (tid == 0) { 
            // complete the beginning of the domain.
            // if first quadrant's anchor is the origin, then don't add any new quadrant.
            auto first_quadrant = quadrants.front();
            auto [x, y, l] = first_quadrant.retrieveXYL();
            bool is_origin = (x == 0 && y == 0);
            if (!is_origin) {
                // find common ancestor between deepest first descendant of the root and the first
                // quadrant. Then cover the region between its first child and the first quadrant.
                auto prior_quadrant = nearestCommonAncestor(root.dfd(), first_quadrant).child(0);
                local_tree.push_back(prior_quadrant);
                completeRegion(prior_quadrant, first_quadrant, local_tree);
            } 
        }

        // cover the region bewteen first quadrant and last quadrant of the block.
        // this doesn't add last quadrant to the tree.
        for ( ; (current) < end && (current+1) < quadrants.size(); current++) {
            local_tree.push_back(quadrants[current]); 
            completeRegion(quadrants[current], quadrants[current+1], local_tree);
        }
        
        if (tid == (n_threads-1)) { // complete the end of the domain.
            // check last quadrant.
            // find common ancestor between last quadrant and deepest last descendent of root.
            // then cover region between the last quadrant and last child of the common ancestor.
            auto last_quadrant = quadrants.back();
            local_tree.push_back(last_quadrant);
            if (root.dld() != last_quadrant.dld()) { // cover last quadrant and end quadrant.
                auto end_quadrant = nearestCommonAncestor(last_quadrant, root.dld()).child(3);
                completeRegion(last_quadrant,  end_quadrant, local_tree);
                local_tree.push_back(end_quadrant);
            }
        }
        outs[tid].tree = std::move(local_tree);
    });

    std::size_t tree_size = 0;
    for (const auto& t : outs){
        tree_size += t.tree.size();
    }

    // global linear quadtree.
    LinearTree complete_tree;
    complete_tree.reserve(tree_size);

    for (const auto& t : outs) {
        complete_tree.insert(complete_tree.end(), t.tree.begin(), t.tree.end());
    }
    return complete_tree;
}



void refine(const std::vector<std::pair<std::uint32_t, std::uint32_t>>& points, std::size_t np_max, std::size_t n_threads) {
    
    // Phase 0: preparation.
    // std::size_t n_threads = num_threads;

    // build list of quadrants with given mesh points
    std::vector<Quadrant> fine_quadrants;
    fine_quadrants.reserve(points.size());

    for (const auto& [x,y] : points) {
        fine_quadrants.emplace_back(x, y, DMAX);
    }

    std::sort(fine_quadrants.begin(), fine_quadrants.end()); // TODO:: parallel sort later.

    // Phase 1:  carve the domain into blocks.
    std::vector<Block<Quadrant>> blocks;
    std::size_t block_threshold = points.size()/(8 * n_threads);
    
    // do dfs
    std::array<Quadrant, 4* DMAX> st;
    int idx = 0;
    st[idx++] = root;

    auto begin_it = fine_quadrants.cbegin(), end_it = fine_quadrants.cend();
    
    while (idx > 0) {
        auto current = st[--idx];
        
        // count number of points in this quadrant
        auto dfd = current.dfd(), dld = current.dld();
        auto lb_it = std::lower_bound(begin_it, end_it, current);
        auto ub_it = std::upper_bound(begin_it, end_it, dld);

        std::size_t lb_idx = std::distance(begin_it, lb_it);
        std::size_t ub_idx = std::distance(begin_it, ub_it);
        std::size_t count = ub_idx - lb_idx;

        if (count <= np_max || current.level() == DMAX) {
            // this is a leaf.
            blocks.emplace_back(current, lb_idx, ub_idx);
        } else if (count <= block_threshold) {
            blocks.emplace_back(current, lb_idx, ub_idx);
        } else { // this quadrant is too big, split it, push its children to stack.
            // add four children to the stack in reverse order.
            auto children = current.children();
            for (auto c  = children.rbegin(); c != children.rend(); ++c)
                st[idx++] = *c;
        }

    }

    std::vector<std::size_t> weights;
    weights.reserve(blocks.size());
    for (const auto& block : blocks) {
        weights.push_back(block.hi - block.lo + 1);
    }

    auto partitions = partitionWeighted(weights, n_threads);
    // Phase 2: refine each block.

}


template <class Emit>
void refine(Quadrant q, std::size_t lo, std::size_t hi,
            const std::vector<Quadrant>& keys,
            std::size_t nMax, std::size_t T, Emit&& emit) {
    struct Item { Quadrant q; std::size_t lo, hi; };
 
    // At most 3 unprocessed siblings per level along the current path, plus 4.
    std::array<Item, 3 * DMAX + 4> stack;
    std::size_t top = 0;
    stack[top++] = {q, lo, hi};
 
    const std::size_t stopAt = std::max(nMax, T);
    const auto base = keys.begin();
 
    while (top > 0) {
        const Item cur = stack[--top];
        const std::size_t count = cur.hi - cur.lo;
 
        if (count <= stopAt || cur.q.level() == DMAX) {
            emit(cur.q, cur.lo, cur.hi);
            continue;
        }
 
        // Split the parent's point range among the 4 children.
        // Children tile the parent and are in Z-order, so child k's points are
        // [b[k], b[k+1]), where b[k] = first point >= child k (searched only
        // inside the parent's range). b[0] = lo because every point of the
        // parent is >= its first child (same anchor, coarser level sorts first).
        const auto ch = cur.q.children();
        std::array<std::size_t, 5> b;
        b[0] = cur.lo;
        b[4] = cur.hi;
        for (int k = 1; k < 4; ++k)
            b[k] = static_cast<std::size_t>(
                std::lower_bound(base + b[k - 1], base + cur.hi, ch[k]) - base);
 
        // Push in reverse so child 0 is popped first -> output in Morton order.
        assert(top + 4 <= stack.size());
        for (int k = 3; k >= 0; --k)
            stack[top++] = {ch[k], b[k], b[k + 1]};
    }
}


inline LinearTree points2Octree(const std::vector<std::pair<std::uint32_t, std::uint32_t>>& points,
                                std::size_t np_max, std::size_t n_threads) {
    assert(np_max >= 1);

    // const std::size_t n_threads = num_threads;

 
    // ---- Phase 0: preparation ---------------------------------------------
    std::vector<Quadrant> keys;
    keys.reserve(points.size());
    for (const auto& [x, y] : points) {
        assert(x < (1u << DMAX) && y < (1u << DMAX));
        keys.emplace_back(x, y, DMAX);
    }
    std::sort(keys.begin(), keys.end());   // TODO: parallel sort
 
    const std::size_t n = keys.size();
 
    // ---- Phase 1: carve the domain into blocks ----------------------------
    struct Block { Quadrant q; std::size_t lo, hi; };   // points of q: keys[lo, hi)
    std::vector<Block> blocks;
    const std::size_t block_threshold = n / (8 * n_threads);
 
    refine(root, 0, n, keys, np_max, block_threshold,
           [&](Quadrant q, std::size_t lo, std::size_t hi) { blocks.push_back({q, lo, hi}); });
 
    // ---- Phase 2: refine each block in parallel ---------------------------
    std::vector<std::uint64_t> weights;
    weights.reserve(blocks.size());
    for (const auto& b : blocks) weights.push_back((b.hi - b.lo) + 1);   // +1: emitting costs work
 
    const auto offsets = partitionWeighted(weights, n_threads);
 
    // One output per thread, each on its own cache line (no false sharing).
    std::vector<Payload<Quadrant>> outs(n_threads);
 
    parallelRun(static_cast<int>(n_threads), [&](int tid) {
        LinearTree local;
        for (std::size_t i = offsets[tid]; i < offsets[tid + 1]; ++i) {
            const Block& b = blocks[i];
            refine(b.q, b.lo, b.hi, keys, np_max, 0,
                   [&](Quadrant q, std::size_t, std::size_t) { local.push_back(q); });
        }
        outs[tid].tree = std::move(local);
    });
 
    // ---- Phase 3: concatenate in thread order (already Morton-sorted) -----
    std::size_t total = 0;
    for (const auto& s : outs) total += s.tree.size();
 
    LinearTree tree;
    tree.reserve(total);
    for (const auto& s : outs) tree.insert(tree.end(), s.tree.begin(), s.tree.end());
    return tree;
}



#endif