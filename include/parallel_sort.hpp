#pragma once
// Parallel merge sort with std::thread,
//   1. split into p equal chunks, std::sort each chunk in parallel
//   2. log2(p) rounds of pairwise std::inplace_merge; merges within a round run in parallel
// Simpler than the paper's sample sort (Section 4); the last merge round is a
// single O(n) merge, which limits speedup (Amdahl) - worth stating in the report.
#include <algorithm>
#include <cstddef>
#include <vector>

#include "utils.hpp"

template <class T>
void parallelSort(std::vector<T>& v, std::size_t p) {
    const std::size_t n = v.size();
    if (p <= 1 || n < 4096) { std::sort(v.begin(), v.end()); return; }
    if (p > n) p = n;

    std::vector<std::size_t> o(p + 1);
    for (std::size_t t = 0; t <= p; ++t) o[t] = t * n / p;

    parallelRun(static_cast<int>(p), [&](int tid) {
        std::sort(v.begin() + o[tid], v.begin() + o[tid + 1]);
    });

    for (std::size_t width = 1; width < p; width *= 2) {
        const std::size_t tasks = (p + 2 * width - 1) / (2 * width);
        parallelRun(static_cast<int>(tasks), [&](int task) {
            const std::size_t a = static_cast<std::size_t>(task) * 2 * width;
            const std::size_t mid = std::min(a + width, p);
            const std::size_t end = std::min(a + 2 * width, p);
            if (mid < end)
                std::inplace_merge(v.begin() + o[a], v.begin() + o[mid], v.begin() + o[end]);
        });
    }
}