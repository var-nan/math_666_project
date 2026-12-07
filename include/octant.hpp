#ifndef FEM_OCTANT_HPP
#define FEM_OCTANT_HPP

#include <iostream>
#include <bit>
#include <cstdint>
#include <tuple>
#include <algorithm>
#include <type_traits>
#include <array>
#include <compare>

constexpr int DMAX = 29;
constexpr int LEVEL_BITS = 6;

struct Quadrant {
    uint64_t key; // (Morton_id << 6) | level

    // constructor
    Quadrant() = default;

    Quadrant(uint64_t id, int level) { key = (id << LEVEL_BITS) | level; }

    Quadrant(uint32_t x, uint32_t y, int level) {
        uint64_t morton_id = interleaveXY(x,y);
        key = (morton_id << LEVEL_BITS)|level;
    }

    // accessors
    int level() const { return static_cast<int>(key & ((1ULL << LEVEL_BITS)-1)); }

    uint64_t morton() const { return key >> LEVEL_BITS; } // returns the morton id of the quadrant

    // interleaves x and y bits, starting with y.
    static uint64_t interleaveXY(uint32_t x, uint32_t y) {
        uint64_t k = 0;
        for (int i = 0; i < DMAX; i++, x>>=1, y>>=1) {
            uint64_t tmp = ((y&1)<<1)|(x&1);
            k = (tmp << 2*i)|k;
        }
        return k;
    }
    
    std::tuple<uint32_t, uint32_t, uint32_t> retrieveXYL() const {
        uint64_t x_anchor = 0, y_anchor = 0, dup_key = morton(); // remove level info.
        const auto l = level();
        
        for (int i = 0; (i < DMAX) && dup_key; i++) {
            x_anchor = ((dup_key&1) << i) | x_anchor; dup_key = dup_key >> 1;
            y_anchor = ((dup_key&1) << i) | y_anchor; dup_key = dup_key >> 1; 
        }
        return std::tuple<uint32_t, uint32_t, uint32_t>(x_anchor, y_anchor, l);
    }

    uint32_t x() const { return std::get<0>(retrieveXYL()); } // x anchor
    uint32_t y() const { return std::get<1>(retrieveXYL()); } // y anchor
    uint32_t size() const { return 1ULL << (DMAX - level()); } // returns the side length of this quadrant
        
    // tree operations

    // returns the parent of the current quadrant.
    Quadrant parent() const {
        const auto l = level();
        if (l == 0) return *this;

        auto morton_id = morton();
        auto n_clear_bits = (DMAX - (l-1))<<1; // have to clear this number of least significant bits in the id.
        uint64_t parent_id = (~0ULL << n_clear_bits) & morton_id;
        return Quadrant(parent_id, l-1);
    }

    Quadrant child(int k) const {
        bool add_x = k&1, add_y = (k>>1);
        auto [x, y, l] = retrieveXYL();
        
        uint64_t offset = size()>>1;
        return Quadrant(x+ (add_x)*offset, y + (add_y)*offset, l+1);
    }

    std::array<Quadrant,4> children() const {
        std::array<Quadrant, 4> children;
        
        auto [x,y,l] = retrieveXYL();
        uint64_t offset = size() >> 1;
        for (int i = 0; i < 4; i++) { // 
            bool add_x = i&1, add_y = (i>>1);
            children[i] = Quadrant(x+(add_x)*offset, y + (add_y)*offset, l+1);
        }
        return children;
    }

    Quadrant dfd() const { return Quadrant(morton(), DMAX); } // same Id, but Dmax depth
    Quadrant dld() const {
        // set all the least significant bits to 1, this will give the last quadrant.
        int l = level();
        uint64_t sl = (1ULL << (2*(DMAX-l)))-1;
        return Quadrant(morton() | sl, DMAX);
    }

    // Check if current quadrant is an ancestor of b.
    bool isAncestorOf(const Quadrant& b) const {
        // if A is an ancestor of B, then A should be a prefix of B and B should be deeper than A.
        auto a_level = level(), b_level = b.level();
        auto a_remaining = morton();
        auto b_remaining = b.morton() & (~0ULL << (2*(DMAX-a_level))); // clear b's lowest bits in id.
        return (a_remaining == b_remaining) && a_level < b_level;
    }


    /// @brief Returns the neighbors of the current quadrant. An interior quadrant has 8 neighbors,
    /// a quadrant on the boundary has only 5 neighbors and a quadrant at the corners only has 3
    /// neighbors.
    /// @return list of neighbors and the # of neighbors in the list.
    std::pair<std::array<Quadrant, 8>, int> neighbors() const  {
        std::array<Quadrant, 8> result;

        auto [x, y, l] = retrieveXYL();
        int64_t x_l = static_cast<int64_t>(x), y_l = static_cast<int64_t>(y);
        int64_t sz = static_cast<int64_t>(size());

        int p = 0;
        for(int i : std::array{-1, 0, 1}) {
            for (int j : std::array{-1, 0, 1}) {
                if (i == 0 && j == 0) continue;
                int64_t n_x = x_l + i * sz, n_y = y_l + j*sz;
                if (n_x < 0 || n_y < 0 || n_x >= (1LL<<DMAX) || n_y >= (1LL<<DMAX)) continue;
                result[p++] = Quadrant(n_x, n_y, l);
            }
        }
        std::sort(result.begin(), result.begin() +p);
        return {result,p};
    }

    auto operator<=>(const Quadrant&) const = default; // integer order
};

Quadrant nearestCommonAncestor(const Quadrant& a, const Quadrant& b) {
    auto a_id = a.morton(), b_id = b.morton();
    auto a_level = a.level(), b_level = b.level();

    uint64_t xor_mask = a_id ^ b_id; // find the first index where the sequence diverges.
    if (xor_mask == 0) { // one is ancestor of another
        return (a_level < b_level) ? a : b;
    }
    uint64_t idx = std::bit_width(xor_mask) - 1; // find first set bit
    int level = DMAX - (idx >> 1) - 1; 
    int min_level = std::min(a_level, std::min(b_level, level));
    // clear off the bottom bits.
    uint64_t new_id = (a_id & (~0ULL << (2*(DMAX -min_level))));
    return Quadrant(new_id, min_level); 
}


inline std::ostream& operator<<(std::ostream& os, const Quadrant& quadrant) {
    auto [x_anchor, y_anchor, level] = quadrant.retrieveXYL(); 
    os << "Level: " << level << ", x-anchor: " << x_anchor << ", y_anchor: " << y_anchor;
    return os;
}

static Quadrant root{0,0, 0};

static_assert(sizeof(Quadrant) == 8);
static_assert(std::is_trivially_copyable_v<Quadrant>);

#endif