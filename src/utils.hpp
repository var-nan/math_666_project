#ifndef FEM_UTILS_HPP
#define FEM_UTILS_HPP

#include <vector>
#include <algorithm>
#include <thread>


/// @brief Partitions the space, nearly uniformly.
/// @return offsets vector of size n_partitions+1
std::vector<std::size_t> partition(size_t n, size_t n_partitions) {
    
    std::vector<std::size_t> offsets(n_partitions+1);
    size_t p_size = (n + n_partitions -1)/n_partitions;
    for (std::size_t i = 1, current = p_size; i < n_partitions; i++, current += p_size) {
        offsets[i] = current;
    }
    // set last offset
    offsets.back() = n - (n_partitions-1)*p_size;
    return offsets; 
}

template<typename T>
struct Payload {
    std::vector<T> tree;
};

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

#endif