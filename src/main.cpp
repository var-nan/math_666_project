// octree_bench: points -> parallel construction -> parallel 2:1 balancing.
//
// Usage:
//   ./octree_bench --dist gaussian --n 1000000 --nmax 1 --threads 8 --reps 5
//                  [--seed 1] [--results results.csv] [--plot prefix] [--check]
//
//   --dist     uniform | gaussian | circle
//   --sigma    standard deviation of the gaussian distribution (default 0.05)
//   --n        number of points
//   --nmax     max points per leaf (N^p_max)
//   --threads  number of std::threads
//   --reps     repetitions (timings of every rep are written)
//   --results  append one CSV row per rep to this file (header written if new)
//   --plot     write <prefix>_points.csv, <prefix>_built.csv, <prefix>_balanced.csv
//              (owner = thread that produced each leaf) for plot_tree.py
//   --check    verify the final tree is complete and balanced (slower)
#include "octree.hpp"

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>

static bool isCompleteTree(const LinearTree& t) {
    if (t.empty() || t.front().morton() != 0) return false;
    for (std::size_t i = 0; i + 1 < t.size(); ++i)
        if (t[i].dld().morton() + 1 != t[i + 1].morton()) return false;
    return t.back().dld() == root.dld();
}

int main(int argc, char** argv) {
    std::string dist = "gaussian", results, plot;
    std::size_t n = 100000, nmax = 1, threads = 1, reps = 1;
    unsigned seed = 1;
    double sigma = 0.05;
    bool check = false;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "missing value for " << a << "\n"; std::exit(1); }
            return argv[++i];
        };
        if (a == "--dist") dist = next();
        else if (a == "--n") n = std::stoull(next());
        else if (a == "--nmax") nmax = std::stoull(next());
        else if (a == "--threads") threads = std::stoull(next());
        else if (a == "--reps") reps = std::stoull(next());
        else if (a == "--sigma") sigma = std::stod(next());
        else if (a == "--seed") seed = static_cast<unsigned>(std::stoul(next()));
        else if (a == "--results") results = next();
        else if (a == "--plot") plot = next();
        else if (a == "--check") check = true;
        else { std::cerr << "unknown option " << a << "\n"; return 1; }
    }
    if (threads < 1 || nmax < 1) { std::cerr << "threads and nmax must be >= 1\n"; return 1; }

    Points pts = dist == "uniform"  ? uniformPoints(n, seed)
               : dist == "gaussian" ? gaussianPoints(n, sigma, seed)
               : dist == "circle"   ? circlePoints(n, 0.3, 0.002, seed)
               : Points{};
    if (pts.empty() && n > 0) { std::cerr << "unknown --dist " << dist << "\n"; return 1; }

    const char* header =
        "dist,n,nmax,threads,rep,leaves_built,leaves_balanced,"
        "t_sort,t_construct,t_blocks,t_local,t_boundary,t_total,"
        "boundary_leaves,ripple_rounds,ripple_splits\n";
    std::FILE* out = nullptr;
    if (!results.empty()) {
        bool fresh = !std::ifstream(results).good();
        out = std::fopen(results.c_str(), "a");
        if (!out) { std::cerr << "cannot open " << results << "\n"; return 1; }
        if (fresh) std::fputs(header, out);
    }
    std::fputs(header, stdout);

    for (std::size_t rep = 0; rep < reps; ++rep) {
        PhaseTimes t;
        BoundaryStats bs;
        Timer total;

        LinearTree built = points2Octree(pts, nmax, threads, &t);
        auto loc = localBalance(built, threads, 8, &t);
        boundaryBalance(loc.tree, loc.blocks, threads, &loc.owner, &bs, &t);

        const double tt = total.seconds();
        char row[512];
        std::snprintf(row, sizeof row,
                      "%s,%zu,%zu,%zu,%zu,%zu,%zu,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%zu,%zu,%zu\n",
                      dist.c_str(), n, nmax, threads, rep, built.size(), loc.tree.size(),
                      t.sort, t.construct, t.blocks, t.local, t.boundary, tt,
                      bs.boundaryLeaves, bs.rounds, bs.splits);
        std::fputs(row, stdout);
        if (out) { std::fputs(row, out); std::fflush(out); }

        if (rep == 0 && check) {
            bool ok = isCompleteTree(loc.tree) && isBalanced(loc.tree);
            std::cerr << "check: " << (ok ? "complete and balanced" : "FAILED") << "\n";
            if (!ok) return 2;
        }
        if (rep == 0 && !plot.empty()) {
            writePointsCSV(plot + "_points.csv", pts);
            writeTreeCSV(plot + "_built.csv", built);
            writeTreeCSV(plot + "_balanced.csv", loc.tree, loc.owner);
        }
    }
    if (out) std::fclose(out);
    return 0;
}
