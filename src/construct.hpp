#ifndef FEM_CONSTRUCT_HPP
#define FEM_CONSTRUCT_HPP

#include <iostream>
#include <vector>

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
    assert(quadrants.size() > n_threads);

    if (quadrants.empty()) return {root};
    if (quadrants[0] == root) return quadrants;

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
        for ( ; current < end; current++) {
            local_tree.push_back(quadrants[current]); 
            completeRegion(quadrants[current], quadrants[current+1], local_tree);
        }
        
        if (tid == (n_threads-1)) { // complete the end of the domain.
            // check last quadrant.
            // find common ancestor between last quadrant and deepest last descendent of root.
            // then cover region between the last quadrant and last child of the common ancestor.
            auto last_quadrant = quadrants.back();
            local_tree.push_back(last_quadrant);
            if (!last_quadrant.isAncestorOf(root.dld())) { // not an ancestor
                auto common_ancestor = nearestCommonAncestor(last_quadrant, root.dld());
                completeRegion(last_quadrant,  common_ancestor.child(3), local_tree);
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

#endif