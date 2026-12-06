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


// checkers

bool isSortedUnique(std::span<const Quadrant> t);
bool isLinear(std::span<const Quadrant> t);
bool isComplete(std::span<const Quadrant> t);
bool isBalanced(std::span<const Quadrant> t);

#endif 