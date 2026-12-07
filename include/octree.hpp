#pragma once
// Single include for the whole project. Order matters: the later headers use
// names from the earlier ones.
//
// ---- your code: must provide Quadrant, DMAX, root, LinearTree, linearise(),
//      neighbors(q) (free function) and parallelRun(). If these live in other
//      files, change/add the includes here and nowhere else.

#include "octant.hpp"
#include "linear_tree.hpp"
#include "utils.hpp"


// ---- building blocks ----
#include "parallel_sort.hpp"        // parallelSort
#include "io.hpp"                   // CSV output, point generators

// ---- construction ----
#include "construct.hpp"            // depth-first refinement

// ---- balancing ----
#include "balance.hpp"              // Algorithm 7
#include "balance_parallel.hpp"     // blocks (Alg. 4) + parallel local balance (Alg. 11, 1-2)
#include "balance_boundary.hpp"     // ripple on block boundaries (Alg. 9, Alg. 11, 3-5)