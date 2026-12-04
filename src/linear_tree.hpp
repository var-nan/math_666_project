#ifndef FEM_LINEAR_TREE_HPP
#define FEM_LINEAR_TREE_HPP

#include "octant.hpp"

#include <vector>
#include <algorithm>
#include <span>
#include <cassert>


using LinearTree = std::vector<Quadrant>;

/// @brief Linearises the Quad tree with is 
/// @param tree 
void linearise(LinearTree& tree) {
    if (tree.size() < 2) return ;
    assert(std::is_sorted(tree.begin(), tree.end()));

    int i,j;
    for ( i = 0, j = 1; j < tree.size(); j++) {
        // Keep both i and j if they are not ancestor to one another and 
        // not equal. If not, keep only the j (latest).
        bool keep = !(tree[i].isAncestorOf(tree[j])) && tree[i] != tree[j];
        i += keep;
        tree[i] = tree[j];
    }
    tree.resize(i+1);
}

std::size_t findContaining(std::span<const Quadrant> t, Quadrant key);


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

#endif 