#ifndef FEM_IO_HPP
#define FEM_IO_HPP

// CSV output for quadtrees and point sets.
//
// Tree CSV format (one row per leaf, in Morton order):
//   # dmax=29
//   x,y,level,owner
//   0,0,1,0
//   ...
// x, y are integer anchors on the 2^DMAX grid. owner is optional
// (thread id, block id, ...); pass an empty vector to write -1 everywhere.
//
// Points CSV format:
//   # dmax=29
//   x,y

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "octant.hpp"   // Quadrant, DMAX, LinearTree

using Points = std::vector<std::pair<std::uint32_t, std::uint32_t>>;

using LinearTree = std::vector<Quadrant>;

// ---------------------------------------------------------------------------
// Writers (plain stdio: much faster than iostreams for millions of rows)
// ---------------------------------------------------------------------------
inline void writeTreeCSV(const std::string& path, const LinearTree& tree,
                         const std::vector<int>& owner = {}) {
    if (!owner.empty() && owner.size() != tree.size())
        throw std::runtime_error("writeTreeCSV: owner.size() != tree.size()");

    std::FILE* f = std::fopen(path.c_str(), "w");
    if (!f) throw std::runtime_error("writeTreeCSV: cannot open " + path);

    std::fprintf(f, "# dmax=%d\n", DMAX);
    std::fprintf(f, "x,y,level,owner\n");
    for (std::size_t i = 0; i < tree.size(); ++i) {
        const Quadrant& q = tree[i];
        std::fprintf(f, "%u,%u,%d,%d\n",
                     static_cast<unsigned>(q.x()), static_cast<unsigned>(q.y()),
                     q.level(), owner.empty() ? -1 : owner[i]);
    }
    std::fclose(f);
}

inline void writePointsCSV(const std::string& path, const Points& pts) {
    std::FILE* f = std::fopen(path.c_str(), "w");
    if (!f) throw std::runtime_error("writePointsCSV: cannot open " + path);
    std::fprintf(f, "# dmax=%d\n", DMAX);
    std::fprintf(f, "x,y\n");
    for (const auto& [x, y] : pts)
        std::fprintf(f, "%u,%u\n", static_cast<unsigned>(x), static_cast<unsigned>(y));
    std::fclose(f);
}

// Owner array from partition offsets: leaf i gets the t with offsets[t] <= i < offsets[t+1].
inline std::vector<int> ownersFromOffsets(const std::vector<std::size_t>& offsets) {
    std::vector<int> owner(offsets.back());
    for (std::size_t t = 0; t + 1 < offsets.size(); ++t)
        for (std::size_t i = offsets[t]; i < offsets[t + 1]; ++i)
            owner[i] = static_cast<int>(t);
    return owner;
}

// ---------------------------------------------------------------------------
// Reproducible point sets in [0, 2^DMAX)^2  (same seed -> same points)
// ---------------------------------------------------------------------------
inline std::uint32_t toGrid(double v) {           // [0,1) -> integer grid, clamped
    const double scale = static_cast<double>(1ULL << DMAX);
    long long c = static_cast<long long>(std::floor(v * scale));
    if (c < 0) c = 0;
    if (c >= (1LL << DMAX)) c = (1LL << DMAX) - 1;
    return static_cast<std::uint32_t>(c);
}

inline Points uniformPoints(std::size_t n, unsigned seed = 1) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    Points p;
    p.reserve(n);
    for (std::size_t i = 0; i < n; ++i) p.push_back({toGrid(U(rng)), toGrid(U(rng))});
    return p;
}

// Gaussian blob centred at (0.5, 0.5); points outside [0,1) are clamped to the border.
inline Points gaussianPoints(std::size_t n, double sigma = 0.1, unsigned seed = 1) {
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> N(0.5, sigma);
    Points p;
    p.reserve(n);
    for (std::size_t i = 0; i < n; ++i) p.push_back({toGrid(N(rng)), toGrid(N(rng))});
    return p;
}

// Points on a circle of radius r around (0.5, 0.5), with a little radial noise.
inline Points circlePoints(std::size_t n, double r = 0.3, double noise = 0.0,
                           unsigned seed = 1) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> A(0.0, 2.0 * 3.14159265358979323846);
    std::normal_distribution<double> R(0.0, noise > 0 ? noise : 1.0);
    Points p;
    p.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        double a = A(rng);
        double rr = r + (noise > 0 ? R(rng) : 0.0);
        p.push_back({toGrid(0.5 + rr * std::cos(a)), toGrid(0.5 + rr * std::sin(a))});
    }
    return p;
}

#endif