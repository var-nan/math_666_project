#ifndef FEM_UTILS_HPP
#define FEM_UTILS_HPP

#ifndef NUM_THREADS
#define NUM_THREADS 1
#endif

#include <vector>
#include <algorithm>
#include <thread>
#include <new>
#include <span>
#include <cassert>
#include <chrono>

#include "octant.hpp"

constexpr int num_threads = NUM_THREADS;
constexpr std::size_t CACHE_LINE = std::hardware_destructive_interference_size;


/// @brief Partitions the space, nearly uniformly.
/// @return offsets vector of size n_partitions+1. prefix-sum vector.
std::vector<std::size_t> partition(size_t n, size_t n_partitions) {
    
    std::vector<std::size_t> offsets(n_partitions+1);
    offsets[0] = 0;
    for (std::size_t i = 1; i < n_partitions; i++) {
        offsets[i] = (i * n)/n_partitions;
    }
    // set last offset
    offsets.back() = n;
    return offsets; 
}


/// @brief Partitioning the quadrants among different workers.
/// @param weights 
/// @param p 
/// @return 
inline 
// std::array<std::size_t, num_threads + 1> 
std::vector<std::size_t> partitionWeighted(const std::vector<std::uint64_t>& weights, std::size_t p) {

    const std::size_t n = weights.size();
    // constexpr std::size_t p = num_threads;
 
    // Exclusive prefix sum: E[i] = w[0] + ... + w[i-1]   (Algorithm 5, step 1)
    std::vector<std::uint64_t> E(n);
    std::uint64_t W = 0;
    for (std::size_t i = 0; i < n; ++i) {
        E[i] = W;
        W += weights[i];
    }
 
    // std::array<std::size_t, p + 1> offsets;
    std::vector<std::size_t> offsets(p+1);
    offsets[0] = 0;
    offsets[p] = n;
 
    if (W == 0) {                          // all weights zero: fall back to equal counts
        for (std::size_t t = 1; t < p; ++t) offsets[t] = t * n / p;
        return offsets;
    }
 
    // offsets[t] = first i with E[i] * p >= t * W   (integer form of E[i] >= t*W/p)
    for (std::size_t t = 1; t < p; ++t) {
        const std::uint64_t target = static_cast<std::uint64_t>(t) * W;
        auto it = std::lower_bound(E.begin(), E.end(), target,
                            [p](std::uint64_t e, std::uint64_t tgt) { return e * p < tgt; });
        offsets[t] = static_cast<std::size_t>(it - E.begin());
    }
    return offsets;
}

inline std::vector<std::size_t> equalOffsets(std::size_t n, std::size_t p) {
    std::vector<std::size_t> o(p+1);
    for (std::size_t t = 0; t <= p; ++t)
        o[t] = t*n/p;
    return o;
}


// template<typename T> // seperate cache line for each struct.
// struct alignas(std::hardware_destructive_interference_size) Payload {
//     std::vector<T> tree;
// };

// template<typename T>
// struct Block {
//     T quadrant;
//     std::size_t lo;
//     std::size_t hi;
// };

template<class Func>
void parallelRun(int n_threads, Func func) {

    std::vector<std::thread> workers;
    if (n_threads > 1) workers.reserve(n_threads-1);

    for (int i = 1; i < n_threads; i++) {
        workers.emplace_back(func, i);
    }
    func(0);
    
    for (auto& worker : workers)
        worker.join();
}

int64_t get_lb_idx(std::span<const Quadrant> sp, Quadrant q) {
    int64_t idx = -1;
    auto first = sp.begin(), last = sp.end();
    auto it = std::lower_bound(first, last, q);
    if (it != last) idx = std::distance(first, it);
    return idx;
}

// Wall-clock seconds since construction (or since the last restart()).
struct Timer {
    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    void restart() { t0 = std::chrono::steady_clock::now(); }
    double seconds() const {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    }
};

// Per-phase timings of one run (seconds).
struct PhaseTimes {
    double sort = 0;        // points -> keys, parallel sort           (Algorithm 1)
    double construct = 0;   // refine into blocks + parallel refine    (Algorithm 1)
    double blocks = 0;      // balancing blocks (BlockPartition)       (Algorithm 4)
    double local = 0;       // parallel BalanceSubtree per block       (Algorithm 7)
    double boundary = 0;    // boundary ripple                         (Algorithm 9)
};

#endif