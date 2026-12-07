// End-to-end tests: points -> points2Octree -> localBalance -> boundaryBalance.
// The final tree must equal the brute-force (unique least) balanced refinement,
// and be identical for every thread count.
#include "octree.hpp"
#include <iostream>

static int fails = 0, checks = 0;
#define CHECK(c, m) do { ++checks; if (!(c)) { ++fails; std::cerr << "FAIL [" << __LINE__ << "] " << m << "\n"; } } while (0)

static LinearTree pipeline(const Points& pts, std::size_t nmax, std::size_t p) {
    LinearTree tree = points2Octree(pts, nmax, p);
    auto loc = localBalance(tree, p);
    boundaryBalance(loc.tree, loc.blocks, p, &loc.owner);
    CHECK(loc.owner.size() == loc.tree.size(), "owner array out of sync");
    return loc.tree;
}

int main() {
    // parallel sort
    {
        std::mt19937_64 g(3);
        for (std::size_t n : {0, 1, 5000, 100000}) {
            std::vector<std::uint64_t> v(n);
            for (auto& x : v) x = g();
            auto ref = v;
            std::sort(ref.begin(), ref.end());
            for (std::size_t p : {1, 2, 3, 4, 7, 8, 16}) {
                auto w = v;
                parallelSort(w, p);
                CHECK(w == ref, "parallelSort n=" << n << " p=" << p);
            }
        }
    }

    for (int s = 1; s <= 15; ++s) {
        Points pts = (s % 3 == 0) ? uniformPoints(4000, s)
                   : (s % 3 == 1) ? gaussianPoints(4000, 0.05, s)
                                  : circlePoints(4000, 0.3, 0.0, s);
        for (std::size_t nmax : {1, 4}) {
            LinearTree ref = bruteForceBalance(points2Octree(pts, nmax, 1));
            for (std::size_t p : {1, 2, 3, 4, 8, 16}) {
                LinearTree out = pipeline(pts, nmax, p);
                CHECK(out == ref, "set " << s << " nmax=" << nmax << " p=" << p
                      << ": final tree differs from brute force (" << out.size() << " vs " << ref.size() << ")");
            }
        }
    }
    // edge cases
    CHECK((pipeline({}, 1, 4) == LinearTree{root}), "no points");
    CHECK(pipeline({{0, 0}}, 1, 4) == bruteForceBalance(points2Octree({{0, 0}}, 1, 1)), "one point");

    std::cout << (fails ? "FAILURES" : "ALL PASSED") << ": " << checks - fails << "/" << checks << "\n";
    return fails != 0;
}
