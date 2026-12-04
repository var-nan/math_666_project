#ifndef FEM_CONSTRUCT_HPP
#define FEM_CONSTRUCT_HPP

#include <iostream>
#include <vector>

#include "octant.hpp"
#include "linear_tree.hpp"
#include "utils.hpp"

/// @brief Constructs a minimal linear quadtree between the two quadrants
/// @param a 
/// @param b 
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


LinearTree completeQuadtree(std::vector<Quadrant> quadrants, std::size_t n_threads) {
    // remove duplicates and linearize.
    linearise(quadrants);
    
    auto offsets = partition(quadrants.size(), n_threads);

    std::vector<Payload<Quadrant>> outs(n_threads);

    parallelRun(n_threads, [&](std::size_t tid) {
        LinearTree local_tree;
        for (std::size_t i = offsets[tid]; i < offsets[tid+1]; i++) {
            
        }
    });
}

#endif