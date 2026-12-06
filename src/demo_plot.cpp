// Generates example trees + points as CSV for plot_tree.py.
//
// Build:
//   g++ -std=c++20 -O2 -pthread -I<src> demo_plot.cpp -o demo_plot
// Run:
//   ./demo_plot [n_points] [np_max] [n_threads]
// Then, for example:
//   python3 plot_tree.py gaussian_tree.csv --points gaussian_points.csv --curve -o gaussian.pdf
//   python3 plot_tree.py gaussian_tree.csv --color owner -o gaussian_owners.pdf
//   python3 plot_tree.py uniform_tree.csv gaussian_tree.csv circle_tree.csv --titles Uniform Gaussian Circle -o three.pdf

#include "octant.hpp"
#include "construct.hpp"
#include "io.hpp"

#include <cstdlib>
#include <iostream>

int main(int argc, char** argv) {
    std::size_t n = argc > 1 ? std::strtoull(argv[1], nullptr, 10) : 300;
    std::size_t np_max = argc > 2 ? std::strtoull(argv[2], nullptr, 10) : 1;
    std::size_t p = argc > 3 ? std::strtoull(argv[3], nullptr, 10) : 4;

    struct Case { const char* name; Points pts; };
    Case cases[] = {
        {"uniform", uniformPoints(n, 1)},
        {"gaussian", gaussianPoints(n, 0.1, 2)},
        {"circle", circlePoints(n, 0.3, 0.0, 3)},
    };

    for (auto& c : cases) {
        LinearTree tree = points2Octree(c.pts, np_max, p);

        // owner = which thread would own each leaf under an equal-count split
        // (replace with the real per-leaf thread id once you record it)
        auto owner = ownersFromOffsets(partitionWeighted(
            std::vector<std::uint64_t>(tree.size(), 1), p));

        writeTreeCSV(std::string(c.name) + "_tree.csv", tree, owner);
        writePointsCSV(std::string(c.name) + "_points.csv", c.pts);
        std::cout << c.name << ": " << c.pts.size() << " points -> "
                  << tree.size() << " leaves\n";
    }
}