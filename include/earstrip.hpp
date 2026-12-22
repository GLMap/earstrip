// earstrip: ear clipping triangulation of polygons with holes into triangle strips.
// https://github.com/GLMap/earstrip
//
// Copyright (c) 2026 Evgen Bodunov
// SPDX-License-Identifier: ISC

#pragma once

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <exception>
#include <limits>
#include <memory>
#include <new>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

#if defined(_MSC_VER) && !defined(__clang__)
#    include <intrin.h>
#    define EARSTRIP_INLINE __forceinline
#    define EARSTRIP_NOINLINE __declspec(noinline)
#    define EARSTRIP_INLINE_LAMBDA
#    define EARSTRIP_INLINE_BIG __forceinline
#    define EARSTRIP_RARE
#else
#    define EARSTRIP_INLINE inline __attribute__((always_inline))
#    define EARSTRIP_NOINLINE __attribute__((noinline))
#    define EARSTRIP_INLINE_LAMBDA __attribute__((always_inline))
// For a small module EARSTRIP_SMALL_CONSTRAINED keeps the code few polygons reach out of line and optimizes it for size,
// and does not repeat the largest function that is inline otherwise.
#    if defined(EARSTRIP_SMALL_CONSTRAINED)
#        define EARSTRIP_RARE __attribute__((noinline, minsize))
#        define EARSTRIP_INLINE_BIG EARSTRIP_NOINLINE
#    else
#        define EARSTRIP_RARE
#        define EARSTRIP_INLINE_BIG EARSTRIP_INLINE
#    endif
#endif

// Ear tests take four blockers at a time with SSE2, NEON or WebAssembly SIMD (-msimd128). EARSTRIP_NO_SIMD keeps
// the scalar loop.
#if !defined(EARSTRIP_NO_SIMD)
#    if defined(__x86_64__) || defined(_M_X64)
#        include <emmintrin.h>
#        define EARSTRIP_SIMD 1
#    elif (defined(__aarch64__) && !defined(__AARCH64EB__)) || defined(_M_ARM64)
#        include <arm_neon.h>
#        define EARSTRIP_SIMD 1
#    elif defined(__wasm_simd128__)
#        include <wasm_simd128.h>
#        define EARSTRIP_SIMD 1
#    endif
#endif

namespace earstrip {

// How a polygon was covered.
enum class Status {
    Exact,        // the triangles cover the polygon exactly
    HolesLeftOut, // a hole could not be joined to the boundary (it lies outside or crosses it) and is left out
    Approximate,  // the polygon is not simple: crossing edges were bent through a vertex nearby, or the boundary ran out of
                  // ears and the rest was cut by forced cuts
    Refused,      // as Approximate, with forced cuts switched off: the strips cover only what the ears did
    Constrained,  // covered by the constrained triangulation: the rings cross, a hole could not be joined or there are
                  // more than 128 rings; what lies inside ring 0 by non-zero winding and outside every hole
};

// Coordinates of a point: members x and y, or std::get<0> and std::get<1> (std::array, std::pair, std::tuple).
// Specialize for other point types.
template <class P, class = void> struct point_traits {
    static auto x(const P &p)
    {
        using std::get;
        return get<0>(p);
    }
    static auto y(const P &p)
    {
        using std::get;
        return get<1>(p);
    }
};

template <class P> struct point_traits<P, std::void_t<decltype(std::declval<const P &>().x), decltype(std::declval<const P &>().y)>> {
    static auto x(const P &p) { return p.x; }
    static auto y(const P &p) { return p.y; }
};

namespace detail {

inline uint32_t lowestBit(uint64_t v)
{
#if defined(_MSC_VER) && !defined(__clang__)
    unsigned long i;
    _BitScanForward64(&i, v);
    return (uint32_t)i;
#else
    return (uint32_t)__builtin_ctzll(v);
#endif
}

inline uint64_t bits(double v)
{
    v += 0.0; // -0 and 0 are the same position
    uint64_t b;
    std::memcpy(&b, &v, sizeof b);
    return b;
}

// Sorts n items by a strict total order (or one under which equal items are interchangeable). With
// EARSTRIP_SMALL_CONSTRAINED a heap sort, much smaller code than std::sort; either gives the same result.
template <class T, class Less> void sortItems(T *a, size_t n, Less less)
{
#if defined(EARSTRIP_SMALL_CONSTRAINED)
    auto sift = [&](size_t root, size_t end) {
        while (2 * root + 1 < end) {
            size_t child = 2 * root + 1;
            if (child + 1 < end && less(a[child], a[child + 1]))
                child++;
            if (!less(a[root], a[child]))
                return;
            std::swap(a[root], a[child]);
            root = child;
        }
    };
    for (size_t i = n / 2; i > 0; --i)
        sift(i - 1, n);
    for (size_t end = n; end > 1; --end) {
        std::swap(a[0], a[end - 1]);
        sift(0, end - 1);
    }
#else
    std::sort(a, a + n, less);
#endif
}

// A position on the grid of the ear test, 0 to 32767 on both axes, or the offsets of a Spot.
struct Cell {
    int16_t x, y;
};

struct Point {
    double x, y;
};

// A vertex of the boundary, linked to the ones before and after it, counter-clockwise.
struct Node : Point {
    using Link = uint32_t;
    using Area = double;
    Link prev, next;
    Link slot;
};

// The same for whole coordinates close enough to the first vertex, as those of map tiles are: 16 bits hold the position
// relative to it and 32 bits every cross product, exactly.
struct Spot {
    static constexpr int32_t Reach = 1 << 14;
    using Link = uint16_t;
    using Area = int32_t;
    int16_t x, y;
    Link prev, next;
};

// Cross product of two vectors
EARSTRIP_INLINE int32_t cross(int32_t ax, int32_t ay, int32_t bx, int32_t by) { return ax * by - ay * bx; }
// Both products are rounded: were the subtraction fused with one of them, the rounding of the other would bend straight
// corners. GCC fuses even separate statements.
EARSTRIP_INLINE double cross(double ax, double ay, double bx, double by)
{
#if defined(__GNUC__) && !defined(__clang__) && __GNUC__ >= 12
    return __builtin_assoc_barrier(ax * by) - __builtin_assoc_barrier(ay * bx);
#else
    const double left = ax * by, right = ay * bx;
    return left - right;
#endif
}

// Doubled area of the triangle a, b, c, positive counter-clockwise
EARSTRIP_INLINE double turn(const Point &a, const Point &b, const Point &c) { return cross(b.x - a.x, b.y - a.y, c.x - a.x, c.y - a.y); }
EARSTRIP_INLINE int32_t turn(const Spot &a, const Spot &b, const Spot &c) { return cross(b.x - a.x, b.y - a.y, c.x - a.x, c.y - a.y); }

// The ear test. Side, for the grid of the Nodes: one side of a triangle, x * nx + y * ny - limit, negative for the cells
// outside it; the sum wraps, but the difference fits 32 bits. Corner, for Spots: marks the cells in the closed triangle a, b, c
// but not at its corners. A cell's distances from the sides, times their lengths, add up to the doubled area. In the
// triangle none of them is negative and only at a corner one is the whole area. As unsigned numbers negative ones are
// larger than any area, so all three have to be less than it.
#if defined(EARSTRIP_SIMD)
// I4: four 32-bit values. Cells: four cells the way the ear test takes them.
#    if defined(__x86_64__) || defined(_M_X64)
using Cells = __m128i;
using I4 = __m128i;
struct Side {
    I4 normal, limit;
    EARSTRIP_INLINE Side(int32_t x, int32_t y, uint32_t l)
        : normal(_mm_set1_epi32((int32_t)(((uint32_t)x & 0xFFFF) | (uint32_t)y << 16))), limit(_mm_set1_epi32((int32_t)l))
    {
    }
    EARSTRIP_INLINE I4 operator()(Cells p) const { return _mm_sub_epi32(_mm_madd_epi16(p, normal), limit); }
};
EARSTRIP_INLINE Cells load(const Cell *p) { return _mm_loadu_si128((const __m128i *)p); }
EARSTRIP_INLINE I4 noBits() { return _mm_setzero_si128(); }
EARSTRIP_INLINE I4 firstBits() { return _mm_set_epi32(8, 4, 2, 1); }
EARSTRIP_INLINE I4 nextBits(I4 a) { return _mm_slli_epi32(a, 4); }
EARSTRIP_INLINE I4 either(I4 a, I4 b) { return _mm_or_si128(a, b); }
// The bits of the values that are not negative
EARSTRIP_INLINE I4 notNegative(I4 a, I4 bit) { return _mm_andnot_si128(_mm_srai_epi32(a, 31), bit); }
EARSTRIP_INLINE uint32_t fold(I4 a)
{
    const I4 b = _mm_or_si128(a, _mm_unpackhi_epi64(a, a));
    return (uint32_t)_mm_cvtsi128_si32(b) | (uint32_t)_mm_cvtsi128_si32(_mm_shuffle_epi32(b, 1));
}
// Whether any bit is set
EARSTRIP_INLINE bool any(I4 a) { return _mm_movemask_epi8(_mm_cmpeq_epi8(a, _mm_setzero_si128())) != 0xFFFF; }
// Eight values, each 0 or -1, as bytes
EARSTRIP_INLINE uint64_t bytes(I4 a, I4 b) { return (uint64_t)_mm_cvtsi128_si64(_mm_packs_epi16(_mm_packs_epi32(a, b), _mm_setzero_si128())); }
struct Corner {
    I4 at, ab, bc, area;
    EARSTRIP_INLINE static I4 load(const Spot &a)
    {
        int32_t v;
        std::memcpy(&v, &a, sizeof v);
        return _mm_set1_epi32(v);
    }
    // y, -x of every cell x, y: its products with another one add up to their cross product
    EARSTRIP_INLINE static I4 turned(I4 a)
    {
        return _mm_mullo_epi16(_mm_shufflehi_epi16(_mm_shufflelo_epi16(a, 0xB1), 0xB1), _mm_set1_epi32((int32_t)0xFFFF0001));
    }
    EARSTRIP_INLINE Corner(const Spot &a, const Spot &b, const Spot &c, int32_t doubled)
        : at(load(b)), ab(turned(_mm_sub_epi16(load(a), at))), bc(turned(_mm_sub_epi16(at, load(c)))), area(_mm_set1_epi32(doubled ^ INT32_MIN))
    {
    }
    EARSTRIP_INLINE I4 operator()(Cells p) const
    {
        // SSE2 compares signed numbers: all of them, and area from the start, with the top bit turned over
        const I4 d = _mm_sub_epi16(p, at), top = _mm_set1_epi32(INT32_MIN), s = _mm_madd_epi16(d, ab), t = _mm_madd_epi16(d, bc);
        const I4 u = _mm_sub_epi32(_mm_sub_epi32(area, s), t);
        const I4 inS = _mm_cmpgt_epi32(area, _mm_xor_si128(s, top)), inT = _mm_cmpgt_epi32(area, _mm_xor_si128(t, top));
        return _mm_and_si128(_mm_and_si128(inS, inT), _mm_cmpgt_epi32(area, u));
    }
};
#    elif defined(__aarch64__) || defined(_M_ARM64)
using Cells = int16x4x2_t;
using I4 = int32x4_t;
struct Side {
    int16x4_t nx, ny;
    I4 offset;
    EARSTRIP_INLINE Side(int32_t x, int32_t y, uint32_t l)
        : nx(vdup_n_s16((int16_t)x)), ny(vdup_n_s16((int16_t)y)), offset(vdupq_n_s32((int32_t)(0 - l)))
    {
    }
    EARSTRIP_INLINE I4 operator()(const Cells &p) const { return vmlal_s16(vmlal_s16(offset, p.val[0], nx), p.val[1], ny); }
};
EARSTRIP_INLINE Cells load(const Cell *p) { return vld2_s16(&p->x); }
EARSTRIP_INLINE I4 noBits() { return vdupq_n_s32(0); }
EARSTRIP_INLINE I4 firstBits() { return vcombine_s32(vcreate_s32(1 | 2ull << 32), vcreate_s32(4 | 8ull << 32)); }
EARSTRIP_INLINE I4 nextBits(I4 a) { return vshlq_n_s32(a, 4); }
EARSTRIP_INLINE I4 either(I4 a, I4 b) { return vorrq_s32(a, b); }
EARSTRIP_INLINE I4 notNegative(I4 a, I4 bit) { return vandq_s32(vreinterpretq_s32_u32(vcgezq_s32(a)), bit); }
EARSTRIP_INLINE uint32_t fold(I4 a) { return (uint32_t)vaddvq_s32(a); }
EARSTRIP_INLINE bool any(I4 a) { return vmaxvq_u32(vreinterpretq_u32_s32(a)) != 0; }
EARSTRIP_INLINE uint64_t bytes(I4 a, I4 b) { return vget_lane_u64(vreinterpret_u64_s8(vmovn_s16(vcombine_s16(vmovn_s32(a), vmovn_s32(b)))), 0); }
struct Corner {
    int16x4_t x, y, ab, cb, ac;
    uint32x4_t area;
    EARSTRIP_INLINE Corner(const Spot &a, const Spot &b, const Spot &c, int32_t doubled) : area(vdupq_n_u32((uint32_t)doubled))
    {
        const int16x4_t p = vld1_s16(&a.x), q = vld1_s16(&b.x), r = vld1_s16(&c.x);
        ab = vsub_s16(p, q);
        cb = vsub_s16(r, q);
        ac = vsub_s16(p, r);
        x = vdup_lane_s16(q, 0);
        y = vdup_lane_s16(q, 1);
    }
    EARSTRIP_INLINE I4 operator()(const Cells &p) const
    {
        const int16x4_t dx = vsub_s16(p.val[0], x), dy = vsub_s16(p.val[1], y);
        const int32x4_t s = vmlsl_lane_s16(vmull_lane_s16(dx, ab, 1), dy, ab, 0), t = vmlsl_lane_s16(vmull_lane_s16(dy, cb, 0), dx, cb, 1);
        // area - s - t from products of its own, not to wait for s and t
        const int32x4_t u = vmlal_lane_s16(vmlsl_lane_s16(vreinterpretq_s32_u32(area), dx, ac, 1), dy, ac, 0);
        const uint32x4_t most = vmaxq_u32(vmaxq_u32(vreinterpretq_u32_s32(s), vreinterpretq_u32_s32(t)), vreinterpretq_u32_s32(u));
        return vreinterpretq_s32_u32(vcgtq_u32(area, most));
    }
};
#    else
using Cells = v128_t;
using I4 = v128_t;
struct Side {
    I4 normal, limit;
    EARSTRIP_INLINE Side(int32_t x, int32_t y, uint32_t l)
        : normal(wasm_i32x4_splat((int32_t)(((uint32_t)x & 0xFFFF) | (uint32_t)y << 16))), limit(wasm_i32x4_splat((int32_t)l))
    {
    }
    EARSTRIP_INLINE I4 operator()(Cells p) const { return wasm_i32x4_sub(wasm_i32x4_dot_i16x8(p, normal), limit); }
};
EARSTRIP_INLINE Cells load(const Cell *p) { return wasm_v128_load(p); }
EARSTRIP_INLINE I4 noBits() { return wasm_i32x4_splat(0); }
EARSTRIP_INLINE I4 firstBits() { return wasm_i32x4_make(1, 2, 4, 8); }
EARSTRIP_INLINE I4 nextBits(I4 a) { return wasm_i32x4_shl(a, 4); }
EARSTRIP_INLINE I4 either(I4 a, I4 b) { return wasm_v128_or(a, b); }
EARSTRIP_INLINE I4 notNegative(I4 a, I4 bit) { return wasm_v128_andnot(bit, wasm_i32x4_shr(a, 31)); }
EARSTRIP_INLINE uint32_t fold(I4 a)
{
    const uint64_t b = (uint64_t)wasm_i64x2_extract_lane(a, 0) | (uint64_t)wasm_i64x2_extract_lane(a, 1);
    return (uint32_t)b | (uint32_t)(b >> 32);
}
EARSTRIP_INLINE bool any(I4 a) { return wasm_v128_any_true(a); }
EARSTRIP_INLINE uint64_t bytes(I4 a, I4 b)
{
    const I4 narrow = wasm_i16x8_narrow_i32x4(a, b);
    return (uint64_t)wasm_i64x2_extract_lane(wasm_i8x16_narrow_i16x8(narrow, narrow), 0);
}
struct Corner {
    I4 at, ab, bc, area;
    EARSTRIP_INLINE static I4 turned(I4 a)
    {
        return wasm_i16x8_mul(wasm_i16x8_shuffle(a, a, 1, 0, 3, 2, 5, 4, 7, 6), wasm_i32x4_const_splat((int32_t)0xFFFF0001));
    }
    EARSTRIP_INLINE Corner(const Spot &a, const Spot &b, const Spot &c, int32_t doubled) : at(wasm_v128_load32_splat(&b)), area(wasm_i32x4_splat(doubled))
    {
        ab = turned(wasm_i16x8_sub(wasm_v128_load32_splat(&a), at));
        bc = turned(wasm_i16x8_sub(at, wasm_v128_load32_splat(&c)));
    }
    EARSTRIP_INLINE I4 operator()(Cells p) const
    {
        const I4 d = wasm_i16x8_sub(p, at), s = wasm_i32x4_dot_i16x8(d, ab), t = wasm_i32x4_dot_i16x8(d, bc);
        const I4 u = wasm_i32x4_sub(wasm_i32x4_sub(area, s), t);
        return wasm_u32x4_gt(area, wasm_u32x4_max(wasm_u32x4_max(s, t), u));
    }
};
#    endif
#else
struct Side {
    int32_t nx, ny;
    uint32_t limit;
    EARSTRIP_INLINE Side(int32_t x, int32_t y, uint32_t l) : nx(x), ny(y), limit(l) {}
    EARSTRIP_INLINE int32_t operator()(Cell p) const { return (int32_t)((uint32_t)(p.x * nx) + (uint32_t)(p.y * ny) - limit); }
};
struct Corner {
    int32_t x, y, abx, aby, cbx, cby;
    uint32_t area;
    EARSTRIP_INLINE Corner(const Spot &a, const Spot &b, const Spot &c, int32_t doubled)
        : x(b.x), y(b.y), abx(a.x - b.x), aby(a.y - b.y), cbx(c.x - b.x), cby(c.y - b.y), area((uint32_t)doubled)
    {
    }
    EARSTRIP_INLINE bool operator()(Cell p) const
    {
        const int32_t dx = p.x - x, dy = p.y - y;
        const uint32_t s = (uint32_t)(dx * aby - dy * abx), t = (uint32_t)(dy * cbx - dx * cby);
        return (s < area) & (t < area) & (area - s - t < area);
    }
};
#endif

inline bool wholeNumber(double v) { return v == std::floor(v) && std::abs(v) < 4503599627370496.0; }

// The point Spots are measured from; offsets from it are whole numbers from -Reach to Reach - 1. T: the type of a
// coordinate. Whole numbers of up to 32 bits need no doubles.
template <class T> struct Origin {
    static constexpr int32_t Reach = Spot::Reach;
    static constexpr bool Whole = std::is_integral<T>::value && sizeof(T) <= 4;
    using O = std::conditional_t<Whole, std::conditional_t<sizeof(T) <= 2, int32_t, int64_t>, double>;
    O x, y;
    EARSTRIP_INLINE Origin(T px, T py) : x((O)px), y((O)py) {}
    bool whole() const { return Whole || (wholeNumber((double)x) && wholeNumber((double)y)); }
    // Offsets of a point; false when they are no whole numbers or reach too far
    EARSTRIP_INLINE bool offsets(T px, T py, int32_t &dx, int32_t &dy) const
    {
        const O ox = (O)px - x, oy = (O)py - y;
        if constexpr (Whole) {
            using U = std::make_unsigned_t<O>;
            dx = (int32_t)ox;
            dy = (int32_t)oy;
            return ((U)(ox + Reach) | (U)(oy + Reach)) < 2 * Reach;
        } else {
            const bool close = std::abs(ox) < Reach && std::abs(oy) < Reach;
            dx = close ? (int32_t)ox : 0;
            dy = close ? (int32_t)oy : 0;
            return close & (x + dx == (O)px) & (y + dy == (O)py);
        }
    }
};

// The type of a ring's coordinates, double when x and y have different ones
template <class Ring, class X = decltype(std::declval<const Ring &>().x(0)), class Y = decltype(std::declval<const Ring &>().y(0))>
using Coordinate = std::conditional_t<std::is_same<X, Y>::value, X, double>;

// A coordinate as it is, or as a double when it is of no built-in type
template <class T> EARSTRIP_INLINE auto number(const T &v)
{
    if constexpr (std::is_arithmetic<T>::value)
        return v;
    else
        return (double)v;
}

// Rings of a polygon given as a container of containers of points.
template <class Polygon> struct NestedRings {
    struct Ring {
        decltype(std::declval<const Polygon &>()[0]) ring; // a reference, or the ring itself where [] makes one
        using P = std::decay_t<decltype(ring[0])>;
        size_t size() const { return ring.size(); }
        auto x(size_t i) const { return number(point_traits<P>::x(ring[i])); }
        auto y(size_t i) const { return number(point_traits<P>::y(ring[i])); }
    };
    const Polygon &polygon;
    size_t count() const { return polygon.size(); }
    Ring operator[](size_t r) const { return {polygon[r]}; }
};

// Rings of a polygon given as flat coordinates and the vertex index where each hole starts.
template <class T, class H> struct FlatRings {
    struct Ring {
        const T *coords;
        size_t vertices, dim;
        size_t size() const { return vertices; }
        auto x(size_t i) const { return number(coords[i * dim]); }
        auto y(size_t i) const { return number(coords[i * dim + 1]); }
    };
    const T *coords;
    size_t vertices, dim;
    const H *holes;
    size_t holeCount;
    size_t start(size_t r) const { return r == 0 ? 0 : (size_t)holes[r - 1]; }
    size_t end(size_t r) const { return r < holeCount ? (size_t)holes[r] : vertices; }
    size_t count() const { return vertices ? holeCount + 1 : 0; }
    Ring operator[](size_t r) const { return end(r) > start(r) ? Ring{coords + start(r) * dim, end(r) - start(r), dim} : Ring{coords, 0, dim}; }
};

// One block of scratch memory. The ears and the constrained triangulation use it in turn, never at the same time.
struct Storage {
    std::unique_ptr<std::byte[]> block;
    size_t bytes = 0; // meaningless in a moved-from storage

    // Copying a triangulator copies its results, leaving the destination's scratch space alone.
    Storage() = default;
    Storage(const Storage &) noexcept {}
    Storage &operator=(const Storage &) noexcept { return *this; }
    Storage(Storage &&) noexcept = default;
    Storage &operator=(Storage &&) noexcept = default;

    size_t size() const { return block ? bytes : 0; }

    // At least count bytes. A new block has nothing of the old one; growing a bit at a time costs few allocations.
    std::byte *fit(size_t count)
    {
        const size_t have = size();
        if (have < count) {
            const size_t grown = std::max(count, have + have / 5);
            block.reset(); // release the old block before allocating the larger one
            block.reset(new std::byte[grown]);
            bytes = grown;
        }
        return block.get();
    }
};

// EARSTRIP_SMALL_CONSTRAINED optimizes the constrained triangulation for size: it covers few polygons, so its speed
// matters less than the size of a WebAssembly module.
#if defined(EARSTRIP_SMALL_CONSTRAINED) && defined(__clang__)
#    pragma clang attribute push(__attribute__((minsize)), apply_to = function)
#elif defined(EARSTRIP_SMALL_CONSTRAINED) && defined(__GNUC__)
#    pragma GCC push_options
#    pragma GCC optimize("Os")
#endif

// Constrained Delaunay triangulation of the ring edges into strips. The rings' crossings are rerouted through a grid
// point next to them, which becomes an added point, or through a vertex near them. Kept: what lies inside ring 0
// (non-zero winding) and outside every hole. Integer input of 32 bits is used as it is; other input is rounded to a 2^30
// grid over its bounding box.
template <class Index> class Constrained {
    static constexpr uint32_t None = UINT32_MAX;
    // Input and added points the strips can index
    static constexpr uint64_t IndexCount = (uint64_t)std::numeric_limits<Index>::max() + 1;
    // Two triangles per vertex at most, four slots each, with None reserved.
    static constexpr uint32_t MaxPoints = (uint32_t)std::min<uint64_t>(IndexCount - 2, UINT32_MAX / 8);
    // Floating point input is rounded to a grid of this many units over its bounding box
    static constexpr double GridSize = 1 << 30;
    // Up to this coordinate span the in-circle test is exact in 64 bits
    static constexpr int64_t SmallSpan = 1 << 14;

    struct Vertex {
        int64_t x, y;
    };

    // As stored: signed 32-bit input or the 30-bit grid. An added point lies between them.
    struct SmallVertex {
        int32_t x, y;
    };

    // Signed 128-bit integer for the exact predicates; portable to targets without a native one.
    struct Int128 {
        uint64_t lo = 0;
        int64_t hi = 0;

        static void mulUnsigned(uint64_t x, uint64_t y, uint64_t &hi, uint64_t &lo)
        {
            const uint64_t x0 = x & 0xFFFFFFFFu, x1 = x >> 32, y0 = y & 0xFFFFFFFFu, y1 = y >> 32;
            const uint64_t p00 = x0 * y0, p01 = x0 * y1, p10 = x1 * y0, p11 = x1 * y1;
            const uint64_t mid = (p00 >> 32) + (p01 & 0xFFFFFFFFu) + (p10 & 0xFFFFFFFFu);
            lo = (mid << 32) | (p00 & 0xFFFFFFFFu);
            hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
        }

        static Int128 mul(int64_t a, int64_t b)
        {
            Int128 r;
            uint64_t hi;
            mulUnsigned(a < 0 ? 0 - (uint64_t)a : (uint64_t)a, b < 0 ? 0 - (uint64_t)b : (uint64_t)b, hi, r.lo);
            r.hi = (int64_t)hi;
            return (a < 0) != (b < 0) ? -r : r;
        }

        // Product with b; it must fit 127 bits.
        Int128 times(int64_t b) const
        {
            const Int128 m = hi < 0 ? -*this : *this;
            Int128 r;
            uint64_t carry;
            const uint64_t y = b < 0 ? 0 - (uint64_t)b : (uint64_t)b;
            mulUnsigned(m.lo, y, carry, r.lo);
            r.hi = (int64_t)(carry + (uint64_t)m.hi * y);
            return (hi < 0) != (b < 0) ? -r : r;
        }

        Int128 operator-() const
        {
            Int128 r;
            r.lo = 0 - lo;
            r.hi = (int64_t)(~(uint64_t)hi + (lo == 0));
            return r;
        }
        Int128 operator+(Int128 o) const
        {
            Int128 r;
            r.lo = lo + o.lo;
            r.hi = (int64_t)((uint64_t)hi + (uint64_t)o.hi + (r.lo < lo));
            return r;
        }
        Int128 operator-(Int128 o) const { return *this + -o; }
        bool operator<(Int128 o) const { return hi != o.hi ? hi < o.hi : lo < o.lo; }
        bool operator<=(Int128 o) const { return !(o < *this); }
        bool operator==(Int128 o) const { return hi == o.hi && lo == o.lo; }
        int sign() const { return hi < 0 ? -1 : hi > 0 || lo != 0 ? 1 : 0; }
        Int128 abs() const { return hi < 0 ? -*this : *this; }
        double toDouble() const { return hi < 0 ? -(-*this).toDouble() : (double)hi * 18446744073709551616.0 + (double)lo; }

        // Floor of n / d for d > 0 whose quotient fits 62 bits; r gets the remainder in [0, d).
        static int64_t floorDiv(Int128 n, Int128 d, Int128 &r)
        {
            int64_t q = (int64_t)std::floor(n.toDouble() / d.toDouble());
            r = n - d.times(q);
            while (r.sign() < 0) {
                q--;
                r = r + d;
            }
            while (d <= r) {
                q++;
                r = r - d;
            }
            return q;
        }
    };

    // Net number of times ring 0 and the holes run along a half-edge, in its direction
    struct Wind {
        int32_t outer, holes;
        Wind operator+(Wind o) const { return {outer + o.outer, holes + o.holes}; }
        Wind operator-(Wind o) const { return {outer - o.outer, holes - o.holes}; }
        Wind operator-() const { return {-outer, -holes}; }
    };

    struct Segment {
        uint32_t low, high;    // its vertices
        int16_t outer, holes;  // winding from low to high
    };

    struct Pending {
        uint32_t a, b;
        Wind wind;
    };

    struct SortItem {
        int32_t x, y;
        uint32_t index;
    };

    // Each input point is a sort key first, then contributes at most one segment.
    union Item {
        SortItem vertex;
        Segment edge;
    };

    struct Point {
        double x, y;
    };

    enum class WalkEnd : uint8_t { Target, Vertex, Crossing, Failed };
    enum class Location : uint8_t { Vertex, Edge, Triangle, Outside };
    // What the fill knows of a triangle, and the end of its stack
    enum : uint32_t { Unseen = 0, Open, Outside, Used, Bottom = UINT32_MAX >> 2 };

    // Four bits for each of the two windings, outer in the low ones; Overflow marks a full-width entry at the same slot.
    // Allocate it by page so a single high winding doesn't need a second array for the whole mesh.
    using SmallWind = uint8_t;
    static constexpr SmallWind Overflow = 8;
    static constexpr int32_t MaxSmallWind = 7;
    static constexpr uint32_t WindPage = 128;

    // These arrays have room for _capacity vertices each, in the block lent by load().
    Storage *_storage = nullptr;
    size_t _capacity = 0;
    // Slots 4*t .. 4*t+2 are the directed edges of triangle t, with t on their left. Each has its origin and its twin next
    // to each other here, so that a triangle takes half a cache line. Slot 4*t+3 stores hull links during the sweep. Then
    // its origin is the fill's stack link and state of t, its twin the windings of the three edges and of t, a byte each.
    uint32_t *_mesh = nullptr;
    Item *_items = nullptr;
    SmallVertex *_vertices = nullptr; // distinct input points in sweep order, then added points
    uint32_t *_vertexEdge = nullptr;  // a half-edge leaving each vertex, from the end of the sweep on
    Index *_outIndex = nullptr;       // index of each vertex in the result

    std::vector<Point> _input; // original coordinates only when comparing two covers
    std::vector<uint32_t> _ringEnds;
    std::vector<std::vector<Wind>> _overflow;
    std::vector<Pending> _pending;
    std::vector<std::pair<uint32_t, uint32_t>> _crossed;
    std::vector<uint32_t> _stack;
    std::vector<uint32_t> _chain;
    std::vector<uint32_t> _run; // vertices a strip gets in front, in that order
    std::vector<Index> _strips; // or the triangles of the strips
    std::vector<uint32_t> _stripEnds;
    std::vector<uint8_t> _stripCW; // first triangle of the strip runs clockwise
    bool _asList = false;
    Index _last[2] = {};   // for a list, the last two vertices of the strip,
    uint32_t _before = 0;  // how many of them there are
    bool _turned = false;  // and whether its next triangle is turned over
    uint32_t _pointCount = 0; // input points
    uint32_t _inputVertices = 0;
    uint32_t _vertexCount = 0;
    uint32_t _triangleCount = 0;
    uint32_t _extraCount = 0;
    uint64_t _work = 0, _workLimit = 0;
    double _originX = 0, _originY = 0, _scale = 1;
    int64_t _minX = 0, _minY = 0, _span = 0; // bounds of the points on the grid
    bool _wide = false;        // coordinate differences may exceed 32 bits
    bool _exactCircle = false; // in-circle fits 64 bits
    bool _smallArea = false;   // ring areas fit 64 bits
    bool _integral = false;    // every coordinate is an integer of 32 bits: no rounding to the grid
    bool _addPoints = true;    // where segments cross
    bool _bent = false;        // some went through a vertex away from their crossing
    bool _failed = false;      // a limit was hit during segment insertion

    // ---------- fill rule ----------

    // Inside ring 0 and outside the holes (inside a hole its turned winding is negative)
    static bool keep(Wind w) { return w.outer != 0 && w.holes >= 0; }

    // An edge the rule can see: it is kept, split at crossings and never flipped.
    static bool significant(Wind w) { return w.outer != 0 || w.holes != 0; }

    // Equal as far as the rule can tell.
    static bool sameForRule(Wind a, Wind b) { return a.outer == b.outer && a.holes == b.holes; }

    // ---------- the steps ----------

public:
    // Copies the rings into storage, which has to stay as it is until the strips are made. False if a vertex or
    // half-edge index could overflow.
    template <class Rings> bool load(const Rings &rings, bool compare, Storage &storage)
    {
        const uint32_t ringCount = (uint32_t)rings.count();
        uint64_t total = 0;
        for (uint32_t r = 0; r < ringCount; ++r)
            total += rings[r].size();
        _pointCount = 0;
        _ringEnds.clear();
        if (total > MaxPoints || total > std::numeric_limits<size_t>::max() / Stride - Slack)
            return false;
        // A few added points should not need another block.
        _storage = &storage;
        std::byte *block = storage.fit(((size_t)total + Slack) * Stride);
        carve(block, storage.size() / Stride);
        if (compare)
            _input.resize(total);
        _ringEnds.resize(ringCount);
        double minX = std::numeric_limits<double>::infinity(), minY = minX, maxX = -minX, maxY = -minX;
        _integral = true;
        for (uint32_t r = 0; r < ringCount; ++r) {
            const auto ring = rings[r];
            const uint32_t size = (uint32_t)ring.size();
            for (uint32_t i = 0; i < size; ++i) {
                const double x = (double)ring.x(i), y = (double)ring.y(i);
                _integral = _integral && integer(x) && integer(y);
                minX = std::min(minX, x);
                maxX = std::max(maxX, x);
                minY = std::min(minY, y);
                maxY = std::max(maxY, y);
                if (compare)
                    _input[_pointCount] = {x, y};
                _pointCount++;
            }
            _ringEnds[r] = _pointCount;
        }
        const double span = std::max(maxX - minX, maxY - minY);
        if (_pointCount)
            setGrid(minX, minY, span);
        uint32_t used = 0;
        for (uint32_t r = 0; r < ringCount; ++r) {
            const auto ring = rings[r];
            for (uint32_t end = _ringEnds[r], i = 0; used < end; ++i, ++used) {
                const double x = (double)ring.x(i), y = (double)ring.y(i);
                _items[used].vertex = _integral ? SortItem{(int32_t)x, (int32_t)y, used} : SortItem{toGrid((x - _originX) * _scale), toGrid((y - _originY) * _scale), used};
            }
        }
        return true;
    }

    // Triangulates the loaded rings; false when a limit was hit. Without addPoints segments that cross go through a vertex
    // near the crossing.
    EARSTRIP_RARE bool build(bool addPoints)
    {
        _addPoints = addPoints;
        _bent = false;
        _extraCount = 0;
        _vertexCount = _inputVertices = 0;
        _triangleCount = 0;
        _failed = false;
        if (_pointCount < 3)
            return true;
        sortVertices();
        const uint32_t segments = _vertexCount >= 3 ? collectSegments() : 0;
        if (!segments || !sweep())
            return true;
        _work = 0;
        _workLimit = 16 * ((uint64_t)segments + _vertexCount) + (1 << 16);
        _pending.clear();
        for (uint32_t i = 0; i < segments; ++i) {
            const Segment &s = _items[i].edge;
            insertSegment({s.low, s.high, {s.outer, s.holes}});
            while (!_pending.empty()) {
                const Pending part = _pending.back();
                _pending.pop_back();
                insertSegment(part);
            }
            if (_failed) {
                _extraCount = 0;
                return false;
            }
        }
        return true;
    }

    // Only emit strips after the caller has accepted any added vertices. As a list strips() gets their triangles, three
    // counter-clockwise indices each, and the strips' ends stay empty.
    void makeStrips(bool asList)
    {
        _asList = asList;
        _strips.clear();
        _stripEnds.clear();
        _stripCW.clear();
        if (!_triangleCount)
            return;
        // rings that do not cross give two triangles less than vertices and two more for each hole
        if (asList)
            _strips.reserve(3 * ((size_t)_vertexCount + 2 * _ringEnds.size()));
        fillStrips();
    }

    std::vector<Index> &strips() { return _strips; }
    std::vector<uint32_t> &stripEnds() { return _stripEnds; }
    std::vector<uint8_t> &stripClockwise() { return _stripCW; }

    // Added points as x, y pairs; strip index pointCount + k is added point k.
    void extraPoints(std::vector<double> &out) const
    {
        out.clear();
        for (uint32_t k = 0; k < _extraCount; ++k) {
            const Point p = extraPoint(k);
            out.push_back(p.x);
            out.push_back(p.y);
        }
    }
    Status status() const { return _bent ? Status::Approximate : Status::Constrained; }

    // Doubled area of ring 0 minus the holes, as the rings are given.
    double inputRingsArea() const
    {
        double rv = 0;
        uint32_t begin = 0;
        for (uint32_t r = 0; r < _ringEnds.size(); ++r) {
            const uint32_t end = _ringEnds[r];
            double a = 0;
            for (uint32_t i = begin; i < end; ++i) {
                const Point p = _input[i], q = _input[i + 1 < end ? i + 1 : begin];
                a += p.x * q.y - q.x * p.y;
            }
            rv += r == 0 ? std::abs(a) : -std::abs(a);
            begin = end;
        }
        return rv;
    }

    // True when the given strips (over the input points) cover an area strictly closer to the ring area than the
    // constrained ones.
    bool closer(const std::vector<Index> &strips, const std::vector<uint32_t> &ends, double ringsArea) const
    {
        return std::abs(covered(strips, ends) - ringsArea) < std::abs(covered(_strips, _stripEnds) - ringsArea);
    }

private:
    static bool integer(double v) { return v >= -2147483648.0 && v <= 2147483647.0 && v == (double)(int32_t)v; }

    static double cross(Point a, Point b, Point c) { return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x); }

    double covered(const std::vector<Index> &strips, const std::vector<uint32_t> &ends) const
    {
        double sum = 0;
        uint32_t begin = 0;
        for (uint32_t end : ends) {
            for (uint32_t k = begin; k + 2 < end; ++k)
                sum += std::abs(cross(point(strips[k]), point(strips[k + 1]), point(strips[k + 2])));
            begin = end;
        }
        return sum;
    }

    Point point(uint32_t index) const { return index < _pointCount ? _input[index] : extraPoint(index - _pointCount); }

    Point extraPoint(uint32_t k) const
    {
        const Vertex v = at(_inputVertices + k);
        if (_integral)
            return {(double)v.x, (double)v.y};
        return {_originX + (double)v.x / _scale, _originY + (double)v.y / _scale};
    }

    // ---------- input ----------

    // Eight half-edge slots for each vertex: at most two triangles
    static constexpr size_t MeshStride = 16 * sizeof(uint32_t);
    static constexpr size_t Stride = MeshStride + sizeof(Item) + sizeof(SmallVertex) + sizeof(uint32_t) + sizeof(Index);
    static constexpr size_t Slack = 16;

    // Lays the arrays for count vertices out in a block.
    void carve(std::byte *p, size_t count)
    {
        // Every array follows one with at least its own alignment, the indices after 88 bytes for each vertex.
        static_assert(alignof(Item) <= alignof(uint32_t) && alignof(SmallVertex) <= alignof(uint32_t) && (Stride - sizeof(Index)) % alignof(Index) == 0,
                      "Misaligned scratch arrays");
        _capacity = count;
        _mesh = ::new (p) uint32_t[16 * count];
        p += count * MeshStride;
        _items = ::new (p) Item[count];
        p += count * sizeof(Item);
        _vertices = ::new (p) SmallVertex[count];
        p += count * sizeof(SmallVertex);
        _vertexEdge = ::new (p) uint32_t[count];
        p += count * sizeof(uint32_t);
        _outIndex = ::new (p) Index[count];
    }

    // The grid of the input points and the exactness modes of the predicates.
    void setGrid(double minX, double minY, double span)
    {
        if (_integral) {
            _minX = (int64_t)minX;
            _minY = (int64_t)minY;
            _span = (int64_t)span;
        } else {
            _originX = minX;
            _originY = minY;
            _scale = span > 0 && std::isfinite(span) ? GridSize / span : 1;
            _minX = _minY = 0;
            _span = (int64_t)GridSize;
        }
        _wide = _span > INT32_MAX;
        _exactCircle = _span <= SmallSpan;
        _smallArea = _span < (1 << 23);
    }

    static int32_t toGrid(double v) { return std::isfinite(v) ? (int32_t)std::llround(std::clamp(v, 0.0, GridSize)) : 0; }

    // Before the sweep the mesh holds counters and a permutation behind them, _vertexEdge the second permutation.
    // The two stable counting passes preserve the input order of ties, including repeated points.
    template <class T, class First, class Second, class Less>
    void sortPairs(T *items, uint32_t n, uint64_t range, First first, Second second, Less less)
    {
        if (n <= 32) {
            for (uint32_t i = 1; i < n; ++i) {
                const T item = items[i];
                uint32_t j = i;
                for (; j > 0 && less(item, items[j - 1]); --j)
                    items[j] = items[j - 1];
                items[j] = item;
            }
            return;
        }
        if (n < 128 || range > 6ULL * n || range > 65536) {
            sortItems(items, n, less);
            return;
        }

        uint32_t *ends = _mesh;
        auto pass = [&](auto key, const uint32_t *src, uint32_t *dst) {
            std::fill_n(ends, range, 0);
            for (uint32_t i = 0; i < n; ++i)
                ends[key(items[i])]++;
            for (uint32_t i = 1; i < range; ++i)
                ends[i] += ends[i - 1];
            for (uint32_t i = n; i > 0; --i) {
                const uint32_t j = src ? src[i - 1] : i - 1;
                dst[--ends[key(items[j])]] = j;
            }
        };
        uint32_t *temp = ends + range, *order = _vertexEdge;
        pass(second, nullptr, temp);
        pass(first, temp, order);

        // Move each cycle in place, marking visited indices by pointing them at themselves.
        for (uint32_t i = 0; i < n; ++i) {
            if (order[i] == i)
                continue;
            const T item = items[i];
            uint32_t j = i;
            while (order[j] != i) {
                const uint32_t k = order[j];
                items[j] = items[k];
                order[j] = j;
                j = k;
            }
            items[j] = item;
            order[j] = j;
        }
    }

    // Sorts the points by x, then y, and merges equal ones into vertices; a vertex keeps the last index of its point.
    void sortVertices()
    {
        const uint32_t n = _pointCount;
        Item *items = _items;
        auto less = [](const Item &a, const Item &b) {
            const SortItem &p = a.vertex, &q = b.vertex;
            return p.x != q.x ? p.x < q.x : p.y != q.y ? p.y < q.y : p.index < q.index;
        };
        sortPairs(items, n, _span + 1, [&](const Item &v) { return v.vertex.x - _minX; }, [&](const Item &v) { return v.vertex.y - _minY; }, less);
        // This map is consumed before the segment sort reuses the mesh.
        uint32_t *vertexOf = _mesh;
        uint32_t count = 0;
        for (uint32_t i = 0; i < n;) {
            const SortItem &p = items[i].vertex;
            uint32_t j = i;
            while (j + 1 < n && items[j + 1].vertex.x == p.x && items[j + 1].vertex.y == p.y)
                j++;
            _vertices[count] = {p.x, p.y};
            _outIndex[count] = (Index)items[j].vertex.index;
            for (uint32_t k = i; k <= j; ++k)
                vertexOf[items[k].vertex.index] = count;
            count++;
            i = j + 1;
        }
        _vertexCount = _inputVertices = count;
    }

    // Room for one more vertex and the two triangles it can add.
    void reserveVertex()
    {
        const size_t count = _capacity;
        if (_vertexCount < count)
            return;
        const uint32_t *mesh = _mesh, *vertexEdge = _vertexEdge;
        const Item *items = _items;
        const SmallVertex *vertices = _vertices;
        const Index *outIndex = _outIndex;
        Storage larger;
        const size_t size = count + count / 5 + Slack;
        carve(larger.fit(size * Stride), size);
        std::memcpy(_mesh, mesh, count * MeshStride);
        std::memcpy(_items, items, count * sizeof(Item));
        std::memcpy(_vertices, vertices, count * sizeof(SmallVertex));
        std::memcpy(_vertexEdge, vertexEdge, count * sizeof(uint32_t));
        std::memcpy(_outIndex, outIndex, count * sizeof(Index));
        *_storage = std::move(larger);
    }

    // Ring edges as segments between vertices with their net winding: ring 0 turned counterclockwise, holes clockwise,
    // a flat ring as given. Returns the number of segments left after merging equal ones.
    uint32_t collectSegments()
    {
        Item *items = _items;
        uint32_t n = 0;
        const uint32_t *vertexOf = _mesh;
        uint32_t begin = 0;
        for (uint32_t r = 0; r < _ringEnds.size(); ++r) {
            const uint32_t end = _ringEnds[r];
            if (end - begin >= 2) {
                const int areaSign = ringAreaSign(vertexOf, begin, end);
                const int32_t sign = areaSign == 0 || (areaSign > 0) == (r == 0) ? 1 : -1;
                for (uint32_t i = begin; i < end; ++i) {
                    const uint32_t a = vertexOf[i], b = vertexOf[i + 1 < end ? i + 1 : begin];
                    if (a == b)
                        continue;
                    const int16_t s = (int16_t)(a < b ? sign : -sign);
                    items[n++].edge = {std::min(a, b), std::max(a, b), r == 0 ? s : (int16_t)0, r == 0 ? (int16_t)0 : s};
                }
            }
            begin = end;
        }
        sortPairs(items, n, _vertexCount, [](const Item &v) { return v.edge.low; }, [](const Item &v) { return v.edge.high; },
                  [](const Item &a, const Item &b) { return a.edge.low != b.edge.low ? a.edge.low < b.edge.low : a.edge.high < b.edge.high; });
        uint32_t kept = 0;
        for (uint32_t i = 0; i < n;) {
            Segment merged = items[i].edge;
            uint32_t j = i + 1;
            // the windings change by one at a time; when one is at its limit the rest make another segment
            for (; j < n && items[j].edge.low == merged.low && items[j].edge.high == merged.high && std::abs(merged.outer) < INT16_MAX && std::abs(merged.holes) < INT16_MAX; ++j) {
                merged.outer = (int16_t)(merged.outer + items[j].edge.outer);
                merged.holes = (int16_t)(merged.holes + items[j].edge.holes);
            }
            if (significant({merged.outer, merged.holes}))
                items[kept++].edge = merged;
            i = j;
        }
        return kept;
    }

    // Sign of the area of the ring of input points [begin, end) on the vertices. Exact.
    int ringAreaSign(const uint32_t *vertexOf, uint32_t begin, uint32_t end) const
    {
        const Vertex o = at(vertexOf[begin]);
        if (_smallArea) {
            int64_t area = 0;
            for (uint32_t i = begin; i < end; ++i) {
                const Vertex p = at(vertexOf[i]), q = at(vertexOf[i + 1 < end ? i + 1 : begin]);
                area += (p.x - o.x) * (q.y - o.y) - (q.x - o.x) * (p.y - o.y);
            }
            return (area > 0) - (area < 0);
        }
        Int128 area;
        for (uint32_t i = begin; i < end; ++i) {
            const Vertex p = at(vertexOf[i]), q = at(vertexOf[i + 1 < end ? i + 1 : begin]);
            area = area + Int128::mul(p.x - o.x, q.y - o.y) - Int128::mul(q.x - o.x, p.y - o.y);
        }
        return area.sign();
    }

    // ---------- predicates ----------

    // Sign of the turn a -> b -> c: 1 counterclockwise, -1 clockwise, 0 collinear. Exact.
    int orient(const Vertex &a, const Vertex &b, const Vertex &c) const
    {
        const int64_t abx = b.x - a.x, aby = b.y - a.y, acx = c.x - a.x, acy = c.y - a.y;
        if (!_wide) {
            const int64_t d = abx * acy - aby * acx;
            return (d > 0) - (d < 0);
        }
        return (Int128::mul(abx, acy) - Int128::mul(aby, acx)).sign();
    }

    int orient(uint32_t a, uint32_t b, uint32_t c) const { return orient(at(a), at(b), at(c)); }

    // True when d lies inside the circle through the counterclockwise triangle a, b, c; inexact results count as outside.
    EARSTRIP_INLINE bool inCircle(uint32_t ia, uint32_t ib, uint32_t ic, uint32_t id) const
    {
        const Vertex a = at(ia), b = at(ib), c = at(ic), d = at(id);
        if (_exactCircle) {
            // The angles at c and d add up to more than half a turn: the sine of the sum, from the cross and dot
            // products at both, is negative. Equal to the usual determinant, with a third less multiplications.
            const int64_t ax = a.x - c.x, ay = a.y - c.y, bx = b.x - c.x, by = b.y - c.y;
            const int64_t px = a.x - d.x, py = a.y - d.y, qx = b.x - d.x, qy = b.y - d.y;
            return (ax * by - ay * bx) * (px * qx + py * qy) + (ax * bx + ay * by) * (qx * py - qy * px) < 0;
        }
        const double adx = (double)(a.x - d.x), ady = (double)(a.y - d.y), bdx = (double)(b.x - d.x), bdy = (double)(b.y - d.y);
        const double cdx = (double)(c.x - d.x), cdy = (double)(c.y - d.y);
        const double al = adx * adx + ady * ady, bl = bdx * bdx + bdy * bdy, cl = cdx * cdx + cdy * cdy;
        const double det = al * (bdx * cdy - bdy * cdx) + bl * (cdx * ady - cdy * adx) + cl * (adx * bdy - ady * bdx);
        const double bound = al * (std::abs(bdx * cdy) + std::abs(bdy * cdx)) + bl * (std::abs(cdx * ady) + std::abs(cdy * adx)) +
                             cl * (std::abs(adx * bdy) + std::abs(ady * bdx));
        return det > bound * 1e-14;
    }

    // For collinear a, p, q other than a: p and q lie on the same side of a.
    static bool sameDirection(const Vertex &a, const Vertex &p, const Vertex &q)
    {
        return p.x != a.x ? (p.x > a.x) == (q.x > a.x) : (p.y > a.y) == (q.y > a.y);
    }

    // For collinear a, p, q with p and q on the same side of a: p is nearer to a than q.
    static bool nearer(const Vertex &a, const Vertex &p, const Vertex &q)
    {
        return q.x != a.x ? std::abs(p.x - a.x) < std::abs(q.x - a.x) : std::abs(p.y - a.y) < std::abs(q.y - a.y);
    }

    // Grid point for the crossing of the properly crossing segments ab and cd: of the corners of the grid cell holding the
    // crossing and the segment ends, the one that moves both segments over the least area, a corner on a tie. A corner lies
    // in the bounding box of both segments.
    Vertex crossing(uint32_t ia, uint32_t ib, uint32_t ic, uint32_t id) const
    {
        const Vertex a = at(ia), b = at(ib), c = at(ic), d = at(id);
        const int64_t ux = b.x - a.x, uy = b.y - a.y, vx = d.x - c.x, vy = d.y - c.y;
        Int128 den = Int128::mul(ux, vy) - Int128::mul(uy, vx);
        Int128 num = Int128::mul(c.x - a.x, vy) - Int128::mul(c.y - a.y, vx);
        if (den.sign() < 0) {
            den = -den;
            num = -num;
        }
        // crossing = a + (num * u) / den, num / den in (0, 1)
        Int128 rx, ry; // remainders in [0, den)
        const int64_t fx = a.x + Int128::floorDiv(num.times(ux), den, rx), fy = a.y + Int128::floorDiv(num.times(uy), den, ry);
        const double px = (double)fx + rx.toDouble() / den.toDouble(), py = (double)fy + ry.toDouble() / den.toDouble();
        auto cost = [&](const Vertex &v) {
            return (Int128::mul(ux, v.y - a.y) - Int128::mul(uy, v.x - a.x)).abs() + (Int128::mul(vx, v.y - c.y) - Int128::mul(vy, v.x - c.x)).abs();
        };
        auto distance = [&](const Vertex &v) { return ((double)v.x - px) * ((double)v.x - px) + ((double)v.y - py) * ((double)v.y - py); };
        // the cell corners, a tie going to the nearer one
        Vertex corner = {fx + (den <= rx + rx), fy + (den <= ry + ry)};
        Int128 cornerCost = cost(corner);
        double cornerDistance = distance(corner);
        for (int k = 0; k < 4; ++k) {
            const Vertex v = {fx + (k & 1), fy + (k >> 1)};
            if ((v.x != fx && rx.sign() == 0) || (v.y != fy && ry.sign() == 0))
                continue;
            const Int128 vc = cost(v);
            const double vd = distance(v);
            if (vc < cornerCost || (vc == cornerCost && vd < cornerDistance)) {
                corner = v;
                cornerCost = vc;
                cornerDistance = vd;
            }
        }
        // a segment end adds no vertex, but must move less area than the corner
        Vertex end = a;
        Int128 endCost = cost(a);
        double endDistance = distance(a);
        for (const Vertex &v : {b, c, d}) {
            const Int128 vc = cost(v);
            const double vd = distance(v);
            if (vc < endCost || (vc == endCost && vd < endDistance)) {
                end = v;
                endCost = vc;
                endDistance = vd;
            }
        }
        return endCost < cornerCost ? end : corner;
    }

    // ---------- mesh ----------

    // The low two bits give the edge within its triangle.
    static uint32_t nextEdge(uint32_t e) { return (e & 3) == 2 ? e - 2 : e + 1; }
    static uint32_t prevEdge(uint32_t e) { return (e & 3) == 0 ? e + 2 : e - 1; }

    static uint32_t spare(uint32_t t) { return 4 * t + 3; }

    EARSTRIP_INLINE uint32_t &org(uint32_t e) { return _mesh[2 * (size_t)e]; }
    EARSTRIP_INLINE uint32_t &twin(uint32_t e) { return _mesh[2 * (size_t)e + 1]; }
    EARSTRIP_INLINE uint32_t org(uint32_t e) const { return _mesh[2 * (size_t)e]; }
    EARSTRIP_INLINE uint32_t twin(uint32_t e) const { return _mesh[2 * (size_t)e + 1]; }
    EARSTRIP_INLINE Vertex at(uint32_t v) const { return {_vertices[v].x, _vertices[v].y}; }

    // The mesh reserves two triangles per vertex, hence two spare origin slots
    // per vertex even when the hull contains more vertices than there are triangles.
    uint32_t &hullNext(uint32_t v) { return org(spare(2 * v)); }
    uint32_t &hullPrev(uint32_t v) { return org(spare(2 * v + 1)); }
    uint32_t &hullEdge(uint32_t v) { return twin(spare(v)); }

    // The winding of half-edge e, or of triangle t for spare(t), in the bytes of its triangle's spare twin
    EARSTRIP_INLINE SmallWind &smallWind(uint32_t e) { return reinterpret_cast<SmallWind *>(&twin(e | 3))[e & 3]; }
    EARSTRIP_INLINE SmallWind smallWind(uint32_t e) const { return reinterpret_cast<const SmallWind *>(&_mesh[2 * (size_t)(e | 3) + 1])[e & 3]; }

    EARSTRIP_INLINE Wind wind(uint32_t e) const
    {
        const SmallWind v = smallWind(e);
        return v == Overflow ? _overflow[e / WindPage][e % WindPage] : Wind{(int8_t)(v << 4) >> 4, (int8_t)v >> 4};
    }

    EARSTRIP_INLINE void setWind(uint32_t e, Wind w)
    {
        if (w.outer >= -MaxSmallWind && w.outer <= MaxSmallWind && w.holes >= -MaxSmallWind && w.holes <= MaxSmallWind)
            smallWind(e) = (SmallWind)((w.outer & 15) | (w.holes & 15) << 4);
        else
            setOverflow(e, w);
    }

    EARSTRIP_RARE void setOverflow(uint32_t e, Wind w)
    {
        const uint32_t page = e / WindPage;
        if (_overflow.size() <= page)
            _overflow.resize(page + 1);
        if (_overflow[page].empty())
            _overflow[page].resize(WindPage);
        _overflow[page][e % WindPage] = w;
        smallWind(e) = Overflow;
    }

    // The overflow marker is nonzero, so testing for a constraint needs no lookup.
    bool constrainedEdge(uint32_t e) const { return smallWind(e) != 0; }

    // During the sweep the spare slots hold the hull.
    template <bool Sweep = false> EARSTRIP_INLINE uint32_t newTriangle(uint32_t a, uint32_t b, uint32_t c)
    {
        const uint32_t e = 4 * _triangleCount++;
        org(e) = a;
        org(e + 1) = b;
        org(e + 2) = c;
        twin(e) = twin(e + 1) = twin(e + 2) = None;
        if constexpr (!Sweep)
            org(e + 3) = twin(e + 3) = 0; // unseen, without windings
        return e;
    }

    void link(uint32_t e, uint32_t f)
    {
        twin(e) = f;
        if (f != None)
            twin(f) = e;
    }

    void addWind(uint32_t e, uint32_t from, Wind w)
    {
        if (org(e) != from)
            w = -w;
        w = wind(e) + w;
        setWind(e, w);
        if (twin(e) != None)
            setWind(twin(e), -w);
    }

    // Calls f with the half-edges leaving v until it returns true; returns that half-edge or None.
    template <class F> uint32_t findOut(uint32_t v, F &&f) const
    {
        const uint32_t e0 = _vertexEdge[v];
        uint32_t e = e0;
        while (true) {
            if (f(e))
                return e;
            const uint32_t t = twin(prevEdge(e));
            if (t == None)
                break;
            if (t == e0)
                return None;
            e = t;
        }
        // on the boundary: the other way round
        e = e0;
        while (twin(e) != None) {
            e = nextEdge(twin(e));
            if (f(e))
                return e;
        }
        return None;
    }

    // Half-edge a -> b, or b -> a when that one has no twin, or None.
    uint32_t findEdge(uint32_t a, uint32_t b) const
    {
        uint32_t rv = None;
        findOut(a, [&](uint32_t e) {
            if (org(nextEdge(e)) == b) {
                rv = e;
                return true;
            }
            if (org(prevEdge(e)) == b) {
                rv = twin(prevEdge(e)) != None ? twin(prevEdge(e)) : prevEdge(e);
                return true;
            }
            return false;
        });
        return rv;
    }

    // Boundary half-edge leaving v, or None inside.
    uint32_t boundaryOut(uint32_t v) const
    {
        const uint32_t e0 = _vertexEdge[v];
        uint32_t e = e0;
        while (twin(e) != None) {
            e = nextEdge(twin(e));
            if (e == e0)
                return None;
        }
        return e;
    }

    // Boundary half-edges after and before boundary half-edge e.
    uint32_t nextBoundary(uint32_t e) const
    {
        uint32_t g = nextEdge(e);
        while (twin(g) != None)
            g = nextEdge(twin(g));
        return g;
    }

    uint32_t prevBoundary(uint32_t e) const
    {
        uint32_t g = prevEdge(e);
        while (twin(g) != None)
            g = prevEdge(twin(g));
        return g;
    }

    // Replaces the diagonal e of a convex quad by the other one. With e = a -> b, c its apex and d the apex of its twin,
    // e's triangle becomes a, d, c and the twin's becomes b, c, d; the edges c -> a and d -> b stay in place.
    template <bool Sweep = false> EARSTRIP_INLINE void flip(uint32_t e)
    {
        const uint32_t f = twin(e);
        const uint32_t e1 = nextEdge(e), e2 = prevEdge(e), f1 = nextEdge(f), f2 = prevEdge(f);
        const uint32_t a = org(e), b = org(f), c = org(e2), d = org(f2);
        const uint32_t te = twin(e1), tf = twin(f1);
        org(e1) = d;
        org(f1) = c;
        link(e, tf);
        link(f, te);
        link(e1, f1);
        // All winding numbers stay zero until the first segment is inserted.
        if constexpr (!Sweep) {
            setWind(e, wind(f1));
            setWind(f, wind(e1));
            smallWind(e1) = smallWind(f1) = SmallWind(0);
            _vertexEdge[a] = e;
            _vertexEdge[b] = f;
            _vertexEdge[c] = e2;
            _vertexEdge[d] = f2;
        } else {
            if (tf == None)
                hullEdge(a) = e;
            if (te == None)
                hullEdge(b) = f;
        }
    }

    // Every stacked edge faces the inserted vertex, even after a flip. Its twin starts at the other endpoint.
    // Flip until the adjacent triangles are locally Delaunay, keeping the edges the fill rule sees.
    template <bool Sweep = false> void legalize(uint32_t apex)
    {
        uint32_t flips = 0;
        while (!_stack.empty()) {
            uint32_t e = _stack.back();
            _stack.pop_back();
            while (true) {
                const uint32_t f = twin(e);
                if (f == None || (!Sweep && constrainedEdge(e)) || !inCircle(org(e), org(f), apex, org(prevEdge(f))))
                    break;
                flip<Sweep>(e);
                if (++flips > 64 * _triangleCount + 1024) { // guard against a bad float predicate
                    _stack.clear();
                    return;
                }
                _stack.push_back(e);
                e = prevEdge(f); // process the second edge immediately
            }
        }
    }

    // ---------- Delaunay triangulation of the vertices ----------

    // Adds the vertices in sorted order, each outside the hull of the previous ones; false when all are collinear.
    bool sweep()
    {
        const uint32_t n = _vertexCount;
        uint32_t k = 2;
        while (k < n && orient(0, 1, k) == 0)
            k++;
        if (k == n)
            return false;
        // fan from vertex k over the collinear run 0 .. k - 1, the run on the hull
        const bool left = orient(0, 1, k) > 0;
        for (uint32_t i = 0; i + 1 < k; ++i) {
            const uint32_t e = left ? newTriangle<true>(i, i + 1, k) : newTriangle<true>(i + 1, i, k);
            if (i > 0)
                link(left ? e + 2 : e + 1, left ? e - 3 : e - 2);
        }
        const uint32_t last = 4 * (k - 2);
        if (left) {
            for (uint32_t i = 0; i + 1 < k; ++i)
                setHull(i, i + 1, 4 * i);
            setHull(k - 1, k, last + 1);
            setHull(k, 0, 2);
        } else {
            for (uint32_t i = 0; i + 1 < k; ++i)
                setHull(i + 1, i, 4 * i);
            setHull(0, k, 1);
            setHull(k, k - 1, last + 2);
        }
        _stack.clear();
        for (uint32_t q = k + 1; q < n; ++q)
            addRight(q, q - 1);
        // The hull is no longer needed.
        for (uint32_t e = 0; e < 4 * _triangleCount; e += 4) {
            _vertexEdge[org(e)] = e;
            _vertexEdge[org(e + 1)] = e + 1;
            _vertexEdge[org(e + 2)] = e + 2;
            org(e + 3) = twin(e + 3) = 0; // unseen, without windings
        }
        return true;
    }

    void setHull(uint32_t from, uint32_t to, uint32_t e)
    {
        hullNext(from) = to;
        hullPrev(to) = from;
        hullEdge(from) = e;
    }

    // Joins vertex q to the hull edges it sees, starting next to the previous vertex p.
    void addRight(uint32_t q, uint32_t p)
    {
        uint32_t lo = p, hi = p;
        while (orient(hullPrev(lo), lo, q) < 0)
            lo = hullPrev(lo);
        while (orient(hi, hullNext(hi), q) < 0)
            hi = hullNext(hi);
        uint32_t prev = None;
        for (uint32_t u = lo; u != hi;) {
            const uint32_t w = hullNext(u);
            const uint32_t e = newTriangle<true>(w, u, q);
            link(e, hullEdge(u));
            link(e + 1, prev);
            if (prev == None)
                setHull(lo, q, e + 1);
            prev = e + 2;
            _stack.push_back(e);
            u = w;
        }
        setHull(q, hi, prev);
        legalize<true>(q);
    }

    // ---------- constraints ----------

    // Makes the segment a -> b a chain of edges and adds its winding; a crossing with an edge the rule sees reroutes both
    // through one vertex.
    EARSTRIP_INLINE void insertSegment(const Pending &s)
    {
        if (s.a == s.b)
            return;
        const uint32_t h = findEdge(s.a, s.b);
        if (h != None)
            addWind(h, s.a, s.wind);
        else
            insertMissing(s);
    }

    // Most segments already have an edge. Only splits need the pending stack.
    void insertMissing(const Pending &s)
    {
        uint32_t hit = None;
        switch (walk(s.a, s.b, hit)) {
        case WalkEnd::Target:
            makeEdge(s.a, s.b);
            break;
        case WalkEnd::Vertex:
            makeEdge(s.a, hit);
            _pending.push_back({hit, s.b, s.wind});
            break;
        case WalkEnd::Crossing:
            resolve(s, hit);
            return;
        case WalkEnd::Failed:
            assert(false);
            return;
        }
        const uint32_t h = findEdge(s.a, hit == None ? s.b : hit);
        assert(h != None);
        if (h != None)
            addWind(h, s.a, s.wind);
    }

    // Walks from vertex a towards vertex b listing the crossed edges; stops at b, at a vertex on the way (hit) or at a
    // crossed edge the rule sees (hit = that half-edge).
    WalkEnd walk(uint32_t a, uint32_t b, uint32_t &hit)
    {
        _crossed.clear();
        const Vertex va = at(a), vb = at(b);
        uint32_t h = None;
        findOut(a, [&](uint32_t e) {
            const uint32_t x = org(nextEdge(e)), y = org(prevEdge(e));
            const Vertex &vx = at(x), &vy = at(y);
            const int ox = orient(va, vx, vb);
            if (ox == 0 && sameDirection(va, vx, vb)) {
                hit = x;
                return true;
            }
            const int oy = orient(va, vy, vb);
            if (oy == 0 && sameDirection(va, vy, vb)) {
                hit = y;
                return true;
            }
            if (ox > 0 && oy < 0) {
                h = nextEdge(e);
                return true;
            }
            return false;
        });
        if (hit != None)
            return WalkEnd::Vertex;
        if (h == None)
            return WalkEnd::Failed;
        // h runs from the right of a -> b to its left; a straight walk crosses each triangle once
        for (uint32_t step = 0; step <= _triangleCount; ++step) {
            if (constrainedEdge(h)) {
                hit = h;
                return WalkEnd::Crossing;
            }
            _crossed.emplace_back(org(h), org(nextEdge(h)));
            const uint32_t t = twin(h);
            if (t == None)
                return WalkEnd::Failed;
            const uint32_t z = org(prevEdge(t));
            if (z == b)
                return WalkEnd::Target;
            const int o = orient(va, vb, at(z));
            if (o == 0) {
                hit = z;
                return WalkEnd::Vertex;
            }
            h = o > 0 ? nextEdge(t) : prevEdge(t);
        }
        assert(false);
        return WalkEnd::Failed;
    }

    // Flips the crossed edges until a -> b is an edge: a convex quad gets the other diagonal, which is queued again while
    // it still crosses; a concave one waits.
    void makeEdge(uint32_t a, uint32_t b)
    {
        const Vertex va = at(a), vb = at(b);
        size_t head = 0;
        const size_t limit = 64 + 8 * _crossed.size() * _crossed.size();
        for (size_t step = 0; head < _crossed.size() && step < limit; ++step) {
            const auto [u, v] = _crossed[head++];
            const uint32_t g = findEdge(u, v);
            if (g == None || twin(g) == None) {
                assert(false);
                continue;
            }
            const uint32_t c = org(prevEdge(g)), d = org(prevEdge(twin(g)));
            if (orient(c, d, u) * orient(c, d, v) < 0) {
                flip(g);
                if (orient(va, vb, at(c)) * orient(va, vb, at(d)) < 0)
                    _crossed.emplace_back(c, d);
            } else {
                _crossed.emplace_back(u, v);
            }
        }
        assert(head == _crossed.size());
    }

    // Segment s crosses edge h: both go through a vertex at the rounded crossing point or, without added points, near it.
    void resolve(const Pending &s, uint32_t h)
    {
        if (++_work > _workLimit) {
            fail();
            return;
        }
        const uint32_t r = org(h), l = org(nextEdge(h));
        const Wind w = wind(h);
        setWind(h, Wind{0, 0});
        if (twin(h) != None)
            setWind(twin(h), Wind{0, 0});
        const uint32_t x = _addPoints ? insertPoint(crossing(s.a, s.b, r, l), r) : vertexNear(s.a, s.b, r, l);
        if (x == None) {
            fail();
            return;
        }
        _pending.push_back({x, l, w});
        _pending.push_back({r, x, w});
        _pending.push_back({x, s.b, s.wind});
        _pending.push_back({s.a, x, s.wind});
    }

    // The vertex at the rounded crossing point of a -> b and c -> d or, when there is none, the end that lies nearest to
    // the other segment: bending that one through it changes the least area, half the smallest of these turns.
    uint32_t vertexNear(uint32_t a, uint32_t b, uint32_t c, uint32_t d)
    {
        uint32_t x = None;
        if (locate(crossing(a, b, c, d), c, x) == Location::Vertex)
            return x;
        _bent = true;
        auto turn = [&](uint32_t from, uint32_t to, uint32_t v) {
            const Vertex p = at(from), q = at(to), r = at(v);
            return (Int128::mul(q.x - p.x, r.y - p.y) - Int128::mul(q.y - p.y, r.x - p.x)).abs();
        };
        const uint32_t ends[] = {a, b, c, d};
        const Int128 turns[] = {turn(c, d, a), turn(c, d, b), turn(a, b, c), turn(a, b, d)};
        return ends[std::min_element(turns, turns + 4) - turns];
    }

    void fail()
    {
        _failed = true;
        _pending.clear();
    }

    // ---------- added points ----------

    uint32_t insertPoint(Vertex p, uint32_t from)
    {
        uint32_t where = None;
        const Location location = locate(p, from, where);
        if (location == Location::Vertex)
            return where;
        if (_pointCount + _extraCount >= MaxPoints)
            return None;
        reserveVertex();
        const uint32_t x = _vertexCount++;
        _vertices[x] = {(int32_t)p.x, (int32_t)p.y};
        _outIndex[x] = (Index)(_pointCount + _extraCount++);
        _stack.clear();
        if (location == Location::Triangle)
            splitTriangle(where, x);
        else if (location == Location::Edge)
            splitEdge(where, x);
        else
            extendHull(where, x);
        legalize(x);
        return x;
    }

    // Finds point p walking straight from vertex s: a vertex, an edge or a triangle holding it (where), or outside
    // beyond a boundary edge it sees.
    Location locate(Vertex p, uint32_t s, uint32_t &where) const
    {
        for (uint32_t guard = 0; guard <= _vertexCount; ++guard) {
            const Vertex vs = at(s);
            if (vs.x == p.x && vs.y == p.y) {
                where = s;
                return Location::Vertex;
            }
            uint32_t h = None, next = None;
            bool done = false;
            Location found = Location::Vertex;
            auto onRay = [&](uint32_t v, uint32_t edge) {
                const Vertex &vv = at(v);
                if (vv.x == p.x && vv.y == p.y) {
                    where = v;
                    found = Location::Vertex;
                    done = true;
                } else if (nearer(vs, p, vv)) {
                    where = edge;
                    found = Location::Edge;
                    done = true;
                } else {
                    next = v;
                }
            };
            findOut(s, [&](uint32_t e) {
                const uint32_t x = org(nextEdge(e)), y = org(prevEdge(e));
                const Vertex &vx = at(x), &vy = at(y);
                const int ox = orient(vs, vx, p);
                if (ox == 0 && sameDirection(vs, vx, p)) {
                    onRay(x, e);
                    return true;
                }
                const int oy = orient(vs, vy, p);
                if (oy == 0 && sameDirection(vs, vy, p)) {
                    onRay(y, prevEdge(e));
                    return true;
                }
                if (ox > 0 && oy < 0) {
                    const int o = orient(vx, vy, p);
                    if (o > 0) {
                        where = e / 4;
                        found = Location::Triangle;
                        done = true;
                    } else if (o == 0) {
                        where = nextEdge(e);
                        found = Location::Edge;
                        done = true;
                    } else {
                        h = nextEdge(e);
                    }
                    return true;
                }
                return false;
            });
            if (done)
                return found;
            if (next != None) {
                s = next;
                continue;
            }
            if (h == None) {
                // outside, in the outer angle of hull vertex s
                const uint32_t out = boundaryOut(s);
                if (out != None) {
                    if (orient(vs, at(org(nextEdge(out))), p) < 0) {
                        where = out;
                        return Location::Outside;
                    }
                    const uint32_t in = prevBoundary(out);
                    if (orient(at(org(in)), vs, p) < 0) {
                        where = in;
                        return Location::Outside;
                    }
                }
                assert(false);
                where = s;
                return Location::Vertex;
            }
            // h runs from the right of s -> p to its left
            for (uint32_t step = 0;; ++step) {
                if (step > _triangleCount) {
                    assert(false);
                    where = s;
                    return Location::Vertex;
                }
                const uint32_t t = twin(h);
                if (t == None) {
                    where = h;
                    return Location::Outside;
                }
                const uint32_t l = org(t), r = org(nextEdge(t)), z = org(prevEdge(t));
                const Vertex &vz = at(z);
                const int o1 = orient(at(r), vz, p), o2 = orient(vz, at(l), p);
                if (o1 >= 0 && o2 >= 0) {
                    if (o1 > 0 && o2 > 0) {
                        where = t / 4;
                        return Location::Triangle;
                    }
                    if (o1 == 0 && o2 == 0) {
                        where = z;
                        return Location::Vertex;
                    }
                    where = o1 == 0 ? nextEdge(t) : prevEdge(t);
                    return Location::Edge;
                }
                const int oz = orient(vs, p, vz);
                if (oz == 0) {
                    s = z;
                    break;
                }
                h = oz > 0 ? nextEdge(t) : prevEdge(t);
            }
        }
        assert(false);
        where = s;
        return Location::Vertex;
    }

    // Splits triangle t into three around the new vertex x.
    void splitTriangle(uint32_t t, uint32_t x)
    {
        const uint32_t e0 = 4 * t, e1 = e0 + 1, e2 = e0 + 2;
        const uint32_t a = org(e0), b = org(e1), c = org(e2);
        const uint32_t t1 = twin(e1), t2 = twin(e2);
        const Wind w1 = wind(e1), w2 = wind(e2);
        const uint32_t g = newTriangle(b, c, x), k = newTriangle(c, a, x);
        org(e2) = x;
        twin(e1) = twin(e2) = None;
        smallWind(e1) = smallWind(e2) = SmallWind(0);
        // t: a -> b -> x, g: b -> c -> x, k: c -> a -> x
        link(g, t1);
        setWind(g, w1);
        link(k, t2);
        setWind(k, w2);
        link(e1, g + 2);
        link(g + 1, k + 2);
        link(k + 1, e2);
        _vertexEdge[a] = e0;
        _vertexEdge[b] = g;
        _vertexEdge[c] = k;
        _vertexEdge[x] = e2;
        _stack.push_back(e0);
        _stack.push_back(g);
        _stack.push_back(k);
    }

    // Splits the edge of half-edge h and the triangles beside it at the new vertex x; both halves keep its winding.
    void splitEdge(uint32_t h, uint32_t x)
    {
        const uint32_t h1 = nextEdge(h), h2 = prevEdge(h), f = twin(h);
        const uint32_t a = org(h), b = org(h1), c = org(h2);
        const uint32_t th1 = twin(h1);
        const Wind wh1 = wind(h1), w = wind(h);
        // h's triangle becomes a -> x -> c, a new one x -> b -> c
        const uint32_t g = newTriangle(x, b, c);
        org(h1) = x;
        link(g + 1, th1);
        setWind(g + 1, wh1);
        link(h1, g + 2);
        setWind(h1, Wind{0, 0});
        setWind(g, w);
        _vertexEdge[a] = h;
        _vertexEdge[b] = g + 1;
        _vertexEdge[c] = h2;
        _vertexEdge[x] = h1;
        _stack.push_back(h2);
        _stack.push_back(g + 1);
        if (f == None) {
            twin(h) = None;
            twin(g) = None;
            return;
        }
        // f's triangle b -> a -> d becomes b -> x -> d, a new one x -> a -> d
        const uint32_t f1 = nextEdge(f), f2 = prevEdge(f);
        const uint32_t d = org(f2);
        const uint32_t tf1 = twin(f1);
        const Wind wf1 = wind(f1);
        const uint32_t k = newTriangle(x, a, d);
        org(f1) = x;
        link(k + 1, tf1);
        setWind(k + 1, wf1);
        link(f1, k + 2);
        setWind(f1, Wind{0, 0});
        setWind(k, -w);
        link(h, k);
        link(g, f);
        _vertexEdge[d] = f2;
        _stack.push_back(f2);
        _stack.push_back(k + 1);
    }

    // Joins the new vertex x, outside the hull, to the boundary edges it sees around boundary half-edge h.
    void extendHull(uint32_t h, uint32_t x)
    {
        const Vertex vx = at(x);
        auto sees = [&](uint32_t e) { return orient(at(org(e)), at(org(nextEdge(e))), vx) < 0; };
        uint32_t first = h;
        for (uint32_t e = prevBoundary(first); e != h && sees(e); e = prevBoundary(e))
            first = e;
        _chain.clear();
        uint32_t e = first;
        do {
            _chain.push_back(e);
            e = nextBoundary(e);
        } while (e != first && sees(e));
        uint32_t prev = None;
        for (uint32_t edge : _chain) {
            const uint32_t u = org(edge), w = org(nextEdge(edge));
            const uint32_t g = newTriangle(w, u, x);
            link(g, edge);
            setWind(g, -wind(edge));
            link(g + 1, prev);
            prev = g + 2;
            _vertexEdge[u] = g + 1;
            _stack.push_back(g);
        }
        _vertexEdge[x] = prev;
    }

    // ---------- fill and strips ----------

    // Winding numbers of the triangles from the outside in, and the kept ones as strips in the same pass: where the flood
    // finds a kept triangle in no strip yet, a strip starts there and follows its zig-zag both ways.
    void fillStrips()
    {
        uint32_t start = None;
        for (uint32_t e = 0; e < 4 * _triangleCount; ++e) {
            if ((e & 3) != 3 && twin(e) == None) {
                start = e;
                break;
            }
        }
        if (start == None)
            return;
        const uint32_t first = start / 4;
        const Wind initial = wind(start);
        setWind(spare(first), initial);
        uint32_t top = Bottom;
        queue(first, keep(initial), top);
        while (top != Bottom) {
            const uint32_t t = top;
            top = org(spare(t)) >> 2;
            if (state(t) == Used)
                continue; // already explored while growing a strip
            explore(t, top);
            if (open(t))
                walkStrip(t, top);
        }
    }

    uint32_t state(uint32_t t) const { return org(spare(t)) & 3; }

    // A kept triangle whose winding is known and that is in no strip yet.
    bool open(uint32_t t) const { return state(t) == Open; }

    // Puts triangle t on the stack: its spare origin gets the previous top, 30 bits, and its state below that.
    EARSTRIP_INLINE void queue(uint32_t t, bool kept, uint32_t &top)
    {
        org(spare(t)) = top << 2 | (kept ? Open : Outside);
        top = t;
    }

    // Triangle t is in a strip; it can still be on the stack.
    void take(uint32_t t) { org(spare(t)) |= Used; }

    // Gives the unseen neighbors of t their winding and queues them.
    EARSTRIP_INLINE void explore(uint32_t t, uint32_t &top)
    {
        const Wind w = wind(spare(t));
        for (uint32_t e = 4 * t; e < 4 * t + 3; ++e) {
            const uint32_t f = twin(e);
            if (f == None) {
                assert(sameForRule(w, wind(e)));
                continue;
            }
            const uint32_t n = f / 4;
            // Twins have opposite windings. Crossing back checks that the two
            // directions agree, including for triangles reached along another path.
            const Wind nw = w - wind(e);
            if (state(n) != Unseen) {
                assert(sameForRule(wind(spare(n)), nw));
                continue;
            }
            setWind(spare(n), nw);
            queue(n, keep(nw), top);
        }
    }

    // A strip through triangle t. It leaves t forwards through one edge and backwards through the edge before it, so with
    // two open neighbors it takes the pair of edges that leads to both. Then it goes on forwards through the edge of its
    // last two vertices and backwards through the edge of its first two while the triangle behind is open.
    void walkStrip(uint32_t t, uint32_t &top)
    {
        bool on[3];
        for (uint32_t i = 0; i < 3; ++i)
            on[i] = twin(4 * t + i) != None && open(twin(4 * t + i) / 4);
        uint32_t k = 0;
        for (uint32_t i = 0; i < 3; ++i) {
            if (on[i] && on[(i + 2) % 3]) {
                k = i;
                break;
            }
            if (on[i] && !on[k])
                k = i;
        }
        const uint32_t exit = 4 * t + k;
        // r, p, q runs counterclockwise and leaves forwards through p -> q, backwards through r -> p
        const uint32_t p = org(exit), q = org(nextEdge(exit)), r = org(prevEdge(exit));
        take(t);
        _run.clear();
        for (uint32_t e = prevEdge(exit), front = r;;) {
            const uint32_t f = twin(e);
            if (f == None || !open(f / 4))
                break;
            const uint32_t n = f / 4, z = org(prevEdge(f));
            take(n);
            explore(n, top);
            _run.push_back(z);
            // the first two strip vertices are now z and front: the edge of n between them
            e = org(nextEdge(f)) == front ? nextEdge(f) : prevEdge(f);
            front = z;
        }
        // r, p, q runs counterclockwise; each vertex put in front turns the first triangle over
        const bool clockwise = _run.size() & 1;
        _turned = clockwise;
        _before = 0;
        for (size_t i = _run.size(); i > 0; --i)
            put(_run[i - 1]);
        put(r);
        put(p);
        put(q);
        for (uint32_t e = exit, last = q;;) {
            const uint32_t f = twin(e);
            if (f == None || !open(f / 4))
                break;
            const uint32_t n = f / 4, z = org(prevEdge(f));
            take(n);
            explore(n, top);
            put(z);
            // the last two strip vertices are now last and z: the edge of n between them
            e = org(f) == last ? prevEdge(f) : nextEdge(f);
            last = z;
        }
        if (!_asList) {
            _stripEnds.push_back((uint32_t)_strips.size());
            _stripCW.push_back(clockwise);
        }
    }

    // Adds a vertex to the strip or, for a list, the triangle it makes with the two before it.
    void put(uint32_t v)
    {
        const Index z = _outIndex[v];
        if (_asList) {
            if (_before == 2) {
                _strips.push_back(_last[_turned]);
                _strips.push_back(_last[!_turned]);
                _strips.push_back(z);
                _turned = !_turned;
            } else {
                _before++;
            }
            _last[0] = _last[1];
            _last[1] = z;
        } else {
            _strips.push_back(z);
        }
    }
};

#if defined(EARSTRIP_SMALL_CONSTRAINED) && defined(__clang__)
#    pragma clang attribute pop
#elif defined(EARSTRIP_SMALL_CONSTRAINED) && defined(__GNUC__)
#    pragma GCC pop_options
#endif

} // namespace detail

// Triangulates polygons into triangle strips. An instance is meant to be reused: its buffers only grow.
// Index is the type of the vertex indices in the strips; a polygon may have at most as many vertices as it can count.
template <class Index = uint32_t> class Triangulator {
    static_assert(std::is_unsigned<Index>::value, "Index must be an unsigned integer type");

public:
    // A polygon as a container of rings, each a container of points; ring 0 is the outer ring, the others are holes.
    // Indices count the vertices of all rings in order. Either orientation is fine, a repeated closing point too.
    template <class Polygon> Status run(const Polygon &polygon) { return runRings(detail::NestedRings<Polygon>{polygon}); }

    // A polygon as flat coordinates, dim numbers per vertex (x and y first), and the vertex index where each hole starts.
    template <class T, class H = uint32_t>
    Status run(const T *coords, size_t vertexCount, size_t dim = 2, const H *holeStarts = nullptr, size_t holeCount = 0)
    {
        return runRings(detail::FlatRings<T, H>{coords, vertexCount, dim, holeStarts, holeCount});
    }

    // Vertex indices of all strips, one after another, and the end of each strip in them. Within a strip the triangles
    // alternate as a GPU expects; stripClockwise() tells, per strip, whether its first triangle runs clockwise.
    const std::vector<Index> &strips() const { return _strips; }
    const std::vector<uint32_t> &stripEnds() const { return _stripEnds; }
    const std::vector<uint8_t> &stripClockwise() const { return _stripCW; }

    // The same triangles as a list, three indices each, every one counter-clockwise (positive area with y up).
    void triangles(std::vector<Index> &out) const { writeTriangles(out, 0, 0); }

    // Append the triangles of the last run, adding first to every index. The sums must fit in Index.
    template <class Alloc> void appendTriangles(std::vector<Index, Alloc> &out, Index first) const
    {
        const size_t offset = out.size(), count = _list.size();
        if (!count) {
            writeTriangles(out, offset, first);
            return;
        }
        out.resize(offset + count);
        Index *o = out.data() + offset;
        const Index *in = _list.data();
        for (size_t i = 0; i < count; ++i)
            o[i] = first + in[i];
    }

    // Writes a triangle list instead of strips: run() then fills triangleList() (three indices per triangle, each
    // counter-clockwise, the same as triangles()) and leaves strips() empty.
    void setTriangleList(bool on) { _listMode = on; }
    const std::vector<Index> &triangleList() const { return _list; }

    // True when the last run left out a hole that could not be joined to the boundary.
    bool holesLeftOut() const { return _droppedHoles; }

    // When the boundary runs out of ears, cut the corners that do the least damage instead of giving up (default on).
    // Only used when the constrained triangulation is off or fails. Off, crossings that lack extra points are refused too.
    void setForcedCuts(bool on) { _forcedCuts = on; }

    // Polygons the ears cannot finish, those with a hole the ears leave out (when that covers the rings' area better)
    // and those with more than 128 rings go to the constrained triangulation (default on): Status::Constrained.
    void setConstrained(bool on) { _constrained = on; }

    // Lets the constrained triangulation add points where rings cross (default on); off, it bends the crossing edges through
    // a vertex nearby (Status::Approximate), so every index is an input vertex.
    void setExtraPoints(bool on) { _extraAllowed = on; }

    // Points added by the last run as x, y pairs: index n + k in the strips is point k, n being the number of input
    // vertices of all rings.
    const std::vector<double> &extraPoints() const { return _extra; }

    // Frees the buffers, which otherwise keep the size of the largest polygon seen, and the last result; the settings
    // stay. The next run allocates again.
    void shrink()
    {
        const bool listMode = _listMode, forcedCuts = _forcedCuts, constrained = _constrained, extraAllowed = _extraAllowed;
        *this = Triangulator();
        _listMode = listMode;
        _forcedCuts = forcedCuts;
        _constrained = constrained;
        _extraAllowed = extraAllowed;
    }

private:
    using Node = detail::Node;
    using Spot = detail::Spot;
    using Cell = detail::Cell;
    using Point = detail::Point;

    static constexpr uint32_t None = UINT32_MAX;
    // Joining a hole to the boundary scans the boundary: with more rings the constrained triangulation is faster
    static constexpr uint32_t MaxEarRings = 128;
    // Sort longer blocker lists into buckets of about BlockersPerBucket along their longer axis.
    static constexpr uint32_t SmallBlockers = 80;
    static constexpr uint32_t BlockersPerBucket = 2;
    static constexpr uint32_t MaxBuckets = 1 << 14;
    // The grid of the ear test on Nodes has cells 0 to GridSize on both axes.
    static constexpr int32_t GridSize = INT16_MAX;
    // Fewer blockers than this are tested one by one on the Nodes: four at a time pays from here on.
    static constexpr uint32_t FewBlockers = 8;
    // So many blockers on Spots fit in registers.
    static constexpr uint32_t InRegisters = 8;
#if defined(EARSTRIP_SIMD)
    template <class N> static constexpr bool UseRegisters = std::is_same<N, Spot>::value;
#else
    template <class N> static constexpr bool UseRegisters = false;
#endif
    // Tests of four or eight cells at a time can run over the end.
    static constexpr uint32_t Padding = 8;
    // Largest boundary the second run splits at its crossings; larger ones go straight to forced cuts.
    static constexpr uint32_t SplitLimit = 4096;
    // A bridge looks at the boundary in blocks of this many nodes and passes over those its ray cannot meet.
    template <class N> static constexpr uint32_t BlockShift = std::is_same<N, Spot>::value ? 2 : 4;
    template <class N> static constexpr uint32_t BlockSize = 1u << BlockShift<N>;

    // The boundary is a cycle of linked nodes, Spots where the coordinates allow it. The node of a vertex has its index; the
    // copies the bridges make come after all vertices. A node linked to itself is out of use: a repeated point or one of
    // a hole without an area.
    template <class N> static constexpr bool Small = std::is_same<N, Spot>::value;
    template <class N> using Link = typename N::Link;
    template <class N> using Number = std::conditional_t<Small<N>, int32_t, double>;
    // The slots of Nodes are in the room their alignment leaves.
    struct NodeSlots {
        Node *n;
        EARSTRIP_INLINE uint32_t &operator[](size_t v) const { return n[v].slot; }
    };
    template <class N> using Slots = std::conditional_t<Small<N>, uint16_t *, NodeSlots>;
    // The slot of a node that is no blocker
    template <class N> static constexpr Link<N> Free = std::numeric_limits<Link<N>>::max();
    // The cell of a blocker that is gone, left of every corner
    template <class N> static constexpr Cell Gone = {Small<N> ? -Spot::Reach - 1 : -1, 0};

    struct Hole {
        uint32_t first, size; // its nodes
        uint32_t node;        // the rightmost one, None for a hole without an area
    };

    // The bounds of eight blocks, laid out for the compiler to test all of them at once. Both endpoints of every edge in a block
    // contribute to its bounds. The upper ones are negated, so that all are minima.
    template <class N> struct Blocks {
        using C = decltype(N::x);
        C minX[8], minusMaxX[8], minY[8], minusMaxY[8];
        EARSTRIP_INLINE bool misses(uint32_t k, C left, C right, C lo, C hi) const
        {
            return (right < minX[k]) | ((C)-left < minusMaxX[k]) | (hi < minY[k]) | ((C)-lo < minusMaxY[k]);
        }
    };

    // The scratch arrays, laid out for each polygon in one block of memory that only grows.
    struct Workspace {
        detail::Storage storage;
        void *nodes = nullptr; // Nodes or Spots
        Cell *cells = nullptr; // blocker positions on the grid, scanned independently of the nodes
        void *items = nullptr; // node of each blocker
        void *slots = nullptr; // chain of equal positions while joining rings, then the item of each node

        template <class N> EARSTRIP_INLINE void lay(uint64_t count)
        {
            constexpr size_t links = Small<N> ? 2 : 1, stride = sizeof(N) + sizeof(Cell) + links * sizeof(Link<N>);
            if (count > std::min<uint64_t>(UINT32_MAX, std::numeric_limits<size_t>::max() / stride - 2 * Padding)) {
#if defined(__cpp_exceptions) || defined(_CPPUNWIND)
                throw std::bad_array_new_length();
#else
                std::terminate();
#endif
            }
            // Every array follows one with at least its own alignment.
            static_assert(std::is_trivially_default_constructible<N>::value && std::is_trivially_destructible<N>::value,
                          "Scratch nodes must have trivial construction and destruction");
            static_assert(sizeof(Cell) % alignof(Link<N>) == 0, "Misaligned blocker indices");
            const size_t n = (size_t)count + Padding;
            std::byte *p = storage.fit(n * stride + Padding * sizeof(Cell));
            nodes = ::new (p) N[n];
            p += n * sizeof(N);
            cells = ::new (p) Cell[n + Padding];
            p += (n + Padding) * sizeof(Cell);
            items = ::new (p) Link<N>[links * n];
            slots = static_cast<Link<N> *>(items) + (links - 1) * n;
        }
    } _work;

    template <class N> EARSTRIP_INLINE N *nodes() const { return static_cast<N *>(_work.nodes); }
    template <class N> EARSTRIP_INLINE Link<N> *items() const { return static_cast<Link<N> *>(_work.items); }
    template <class N> EARSTRIP_INLINE Slots<N> slots() const
    {
        if constexpr (Small<N>)
            return static_cast<uint16_t *>(_work.slots);
        else
            return {nodes<Node>()};
    }

    std::vector<Index> _strips;
    std::vector<uint32_t> _stripEnds;
    std::vector<uint8_t> _stripCW; // first triangle of the strip runs clockwise
    std::vector<Index> _list;      // triangle list mode output
    bool _listMode = false;
    bool _direct = false; // the ears write triangles into _list, not strips
    uint32_t _vertices = 0;         // of all rings
    std::vector<uint32_t> _copies;  // vertex of each copy
    std::vector<Hole> _holes;
    std::vector<uint32_t> _order;   // holes by decreasing rightmost x
    std::vector<uint32_t> _queue;   // merged node ranges to look for touching holes
    std::vector<uint32_t> _scratch; // walking order during splitting, blockers during indexing
    std::vector<uint32_t> _loops;   // start node and length of loops still to clip
    // A single bucket stays compact. In multiple buckets removed blockers leave a Gone cell.
    std::vector<uint32_t> _bucketStart; // first item of each bucket
    detail::Storage _blocks;                       // bounds of the nodes in blocks, for the bridges and crossings
    double _gridX = 0, _gridY = 0, _gridScale = 1; // corner of the grid and cells per unit
    bool _exactGrid = false;                       // the grid holds the positions as they are, without rounding
    bool _finite = true;                           // the grid covers the boundary
    bool _reversed = false;                        // the last ring ran against its place on the boundary
    uint32_t _gridNodes = 0;                       // nodes to lay the grid over before its first use, 0 once it is there
    int32_t _bucketOrigin = 0, _bucketRange = 0;   // cells the buckets span along their axis
    uint32_t _bucketScale = 0;                     // buckets per cell, 16 bits after the point
    uint32_t _buckets = 1;
    bool _axisY = false;
    uint32_t _live = 0;         // blockers still reflex
    uint32_t _built = 0;        // items in the index when it was built
    uint32_t _blockerCount = 0; // blockers found by the last classification
    bool _droppedHoles = false;
    uint32_t _outerSize = 0;
    uint32_t _wide = 0;    // polygons that go to the Nodes without a try, after one whose coordinates did not fit Spots
    bool _forced = false;  // a forced cut was made or the boundary untangled
    bool _careful = false; // second run of a polygon the ears could not finish
    bool _forcedCuts = true;
    bool _constrained = true;
    bool _extraAllowed = true;
    detail::Constrained<Index> _cdt;
    std::vector<double> _extra; // points the constrained triangulation added

    // Where the cutting is: a boundary of count nodes through v, and where the next index goes
    struct Cut {
        uint32_t v, count;
        Index *out;
    };

    template <class N> static bool samePos(const N &a, const N &b) { return a.x == b.x && a.y == b.y; }

    template <class Alloc> void writeTriangles(std::vector<Index, Alloc> &out, size_t offset, Index first) const
    {
        // Every strip starts with a triangle and adds one for each further index.
        const size_t count = _strips.size() - 2 * _stripEnds.size();
        out.resize(offset + 3 * count);
        if (!count)
            return;
        Index *o = out.data() + offset;
        const Index *strip = _strips.data();
        uint32_t begin = 0;
        for (size_t s = 0; s < _stripEnds.size(); ++s) {
            const uint32_t end = _stripEnds[s];
            const uint32_t cw = _stripCW[s] != 0;
            for (uint32_t k = begin; k + 2 < end; ++k) {
                const uint32_t flip = ((k - begin) & 1) ^ cw;
                o[0] = first + strip[k + flip];
                o[1] = first + strip[k + 1 - flip];
                o[2] = first + strip[k + 2];
                o += 3;
            }
            begin = end;
        }
    }

    template <class Rings> Status runRings(const Rings &rings)
    {
        _extra.clear();
        if (rings.count() == 1) {
            const auto ring = rings[0];
            const size_t count = ring.size();
            if ((count == 3 || count == 4) && emitSmall(ring, (uint32_t)count))
                return Status::Exact;
        }
        resetStrips();
        const Status s = runStrips(rings);
        if (_listMode && !_strips.empty()) {
            triangles(_list);
            _strips.clear();
            _stripEnds.clear();
            _stripCW.clear();
        }
        return s;
    }

    void resetStrips()
    {
        _strips.clear();
        _stripEnds.clear();
        _stripCW.clear();
        _list.clear();
        _droppedHoles = false;
        _forced = false;
    }

    // The ears are only right on a simple boundary. When they run out, the polygon is cut again from the start with
    // its crossings untangled first, so that no ear cut before the stall spans the wrong area.
    template <class Rings> Status runStrips(const Rings &rings)
    {
        _careful = false;
        // With many rings the constrained triangulation goes first; when it fails, it would fail again after the ears
        const bool manyRings = _constrained && rings.count() > MaxEarRings;
        if (manyRings && cover(rings, false))
            return _cdt.status();
        const Status s = runOnce(rings);
        if (_constrained && !manyRings && (s == Status::Refused || s == Status::HolesLeftOut) && cover(rings, s == Status::HolesLeftOut))
            return _cdt.status();
        if (s != Status::Refused || !_forcedCuts)
            return s;
        _careful = true;
        resetStrips();
        runOnce(rings);
        return Status::Approximate;
    }

    // Replaces the result by the constrained triangulation; false keeps what the ears did: when it hits a limit, is only
    // approximate with forced cuts off or, with compare, covers an area no closer to the rings' than the ears.
    template <class Rings> EARSTRIP_RARE bool cover(const Rings &rings, bool compare)
    {
        if (!_cdt.load(rings, compare, _work.storage) || !_cdt.build(_extraAllowed) || (!_forcedCuts && _cdt.status() == Status::Approximate))
            return false;
        const bool asList = _listMode && !compare;
        auto swapStrips = [&] {
            std::swap(asList ? _list : _strips, _cdt.strips());
            std::swap(_stripEnds, _cdt.stripEnds());
            std::swap(_stripCW, _cdt.stripClockwise());
        };
        // What the ears wrote before they ran out is of no more use, unless it is to be compared.
        if (!compare)
            resetStrips();
        // Reuse the larger buffer unless we still need the ears' result for the comparison.
        if (!compare && (asList ? _list : _strips).capacity() > _cdt.strips().capacity())
            swapStrips();
        _cdt.makeStrips(asList);
        if (compare) {
            const double area = _cdt.inputRingsArea();
            if (_cdt.closer(_strips, _stripEnds, area))
                return false;
        }
        swapStrips();
        _cdt.extraPoints(_extra);
        _droppedHoles = false;
        return true;
    }

    template <class Rings> Status runOnce(const Rings &rings)
    {
        const uint32_t ringCount = (uint32_t)rings.count();
        if (ringCount == 0 || rings[0].size() < 3)
            return Status::Exact;
        uint64_t vertices = 0;
        for (uint32_t r = 0; r < ringCount; ++r)
            vertices += rings[r].size();
        // Each hole can add two copies of the endpoints of its bridge.
        const uint64_t count = vertices + 2ULL * (ringCount - 1);
        _vertices = (uint32_t)vertices;
        // The second run and the comparison with the constrained triangulation need strips.
        _direct = _listMode && !_careful;
        Status status = Status::Exact;
        // Spots write a copy's node as its index at first. The second run needs doubles for its crossings.
        const bool spots = !_careful && count <= Free<Spot> && count - 1 <= std::numeric_limits<Index>::max();
        if (spots && !_wide) {
            if (runOn<Spot>(rings, count, status))
                return status;
            _wide = 16;
        }
        _wide -= _wide != 0;
        runOn<Node>(rings, count, status);
        return status;
    }

    // Cuts the polygon on one kind of nodes; false when its coordinates do not fit them.
    template <class N, class Rings> bool runOn(const Rings &rings, uint64_t count, Status &status)
    {
        const auto outer = rings[0];
        const detail::Origin<detail::Coordinate<decltype(outer)>> origin(outer.x(0), outer.y(0));
        if (Small<N> && !origin.whole())
            return false;
        // The second run can make two copies for every node of a boundary it splits.
        _work.template lay<N>(count + (_careful ? 2 * std::min<uint64_t>(count, SplitLimit) : 0));
        _holes.clear();
        _copies.clear();
        _outerSize = (uint32_t)outer.size();
        if (rings.count() > 1)
            return runJoined<N>(rings, origin, status);

        double area = 0;
        uint32_t kept = 0, rightmost;
        // a ring that runs the other way than the one before it takes a second pass
        while (true) {
            if (!loadRing<N, true>(outer, origin, 0, area, kept, rightmost))
                return false;
            if (kept < 3 || (kept == 3 && area == 0))
                return true;
            if ((area < 0) == _reversed)
                break;
            _reversed = !_reversed;
        }
        if (kept == 3 || (_blockerCount == 0 && turnsOnce<N>(kept))) {
            emitConvex<N>(kept, area < 0);
            return true;
        }
        status = clip<N>(0, kept);
        return true;
    }

    // The same for a polygon with holes: joins them to the outer ring first.
    template <class N, class Rings, class Origin> bool runJoined(const Rings &rings, const Origin &origin, Status &status)
    {
        double area = 0;
        uint32_t kept = 0, rightmost = 0;
        N *n = nodes<N>();
        for (uint32_t r = 0, first = 0; r < (uint32_t)rings.count(); ++r) {
            const uint32_t size = (uint32_t)rings[r].size();
            if (!loadRing<N, false>(rings[r], origin, first, area, kept, rightmost))
                return false;
            const bool hole = kept >= 3 && area != 0;
            if (r == 0 && kept < 3)
                return true;
            if (r > 0 && !hole) {
                for (uint32_t v = first; v < first + size; ++v)
                    retire<N>(v, n[0].x, n[0].y);
            } else if ((r > 0 ? area > 0 : area < 0) != _reversed) {
                turnOver<N>(first);
            }
            if (r > 0)
                _holes.push_back({first, size, hole ? rightmost : None});
            first += size;
        }
        const bool touching = findTouches<N>();
        boundBlocks<N>((uint32_t)(_vertices + 2 * _holes.size()));
        // the table of the search is done with, and its room free for the marks
        std::fill_n(marks(), _vertices, (uint8_t)0);
        merge(0, _outerSize);
        _order.clear();
        for (uint32_t h = 0; h < _holes.size(); ++h)
            if (_holes[h].node != None)
                _order.push_back(h);
        detail::sortItems(_order.data(), _order.size(), [&](uint32_t a, uint32_t b) {
            const N &p = n[_holes[a].node], &q = n[_holes[b].node];
            return p.x != q.x ? p.x > q.x : p.y != q.y ? p.y < q.y : a < b;
        });
        // Rings touching the boundary join at the shared vertex; the rest get a bridge, rightmost first.
        if (touching)
            joinTouchingRings<N>(0, _outerSize);
        for (uint32_t h : _order) {
            if (merged(_holes[h].first))
                continue;
            if (!bridge<N>(_holes[h].node)) {
                _droppedHoles = true;
                continue;
            }
            merge(_holes[h].first, _holes[h].size);
            if (touching)
                joinTouchingRings<N>(_holes[h].first, _holes[h].size);
        }
        _direct = _direct && !(_droppedHoles && _constrained);
        status = clip<N>(0, classify<N>(0));
        return true;
    }

    // Cuts the boundary of count nodes through v, whose blockers are listed.
    template <class N> Status clip(uint32_t v, uint32_t count)
    {
        bool complete;
        if constexpr (Small<N>) {
            complete = cutBoundary<N>(v, count);
            // copies got their node for an index
            if (!_copies.empty())
                for (Index &i : _direct ? _list : _strips)
                    if (i >= _vertices)
                        i = (Index)_copies[i - _vertices];
        } else {
            _gridNodes = _vertices + (uint32_t)_copies.size();
            complete = _careful ? clipLoops(v, count) : cutBoundary<N>(v, count);
        }
        if (!complete)
            return Status::Refused;
        if (_forced)
            return Status::Approximate;
        return _droppedHoles ? Status::HolesLeftOut : Status::Exact;
    }

    // Takes node v out of use.
    template <class N> void retire(uint32_t v, Number<N> x, Number<N> y)
    {
        N &node = nodes<N>()[v];
        node.x = (decltype(N::x))x;
        node.y = (decltype(N::y))y;
        node.prev = node.next = (Link<N>)v;
    }

    // Copies a ring into the nodes from first on and links them, passing over repeated points. A Single ring also gets its
    // reflex corners listed as blockers in the same pass. Which way a ring has to run on the boundary is known only at its
    // end: the pass takes it to be like the ring before it, _reversed or not. Returns the kept count, the sign of
    // the area and the rightmost node; false when the coordinates do not fit the nodes.
    template <class N, bool Single, class Ring, class Origin>
    EARSTRIP_INLINE bool loadRing(const Ring &ring, const Origin &origin, uint32_t first, double &area, uint32_t &kept, uint32_t &rightmost)
    {
        using C = Number<N>;
        using Sum = std::conditional_t<Small<N>, int64_t, double>;
        using T = detail::Coordinate<Ring>;
        const uint32_t size = (uint32_t)ring.size();
        kept = 0;
        if (size < 3)
            return true;
        N *n = nodes<N>();
        Cell *cells = _work.cells;
        Link<N> *item = items<N>();
        const Slots<N> slot = slots<N>();
        const bool reversed = _reversed;
        auto read = [&](uint32_t i, C &x, C &y) EARSTRIP_INLINE_LAMBDA {
            if constexpr (Small<N>) {
                return origin.offsets((T)ring.x(i), (T)ring.y(i), x, y);
            } else {
                x = (double)ring.x(i);
                y = (double)ring.y(i);
                return true;
            }
        };
        // Repeated points stay out of the boundary, but joining holes and the second run look at all the nodes.
        auto skip = [&](uint32_t v, C x, C y) EARSTRIP_INLINE_LAMBDA {
            if constexpr (!Single || !Small<N>)
                retire<N>(v, x, y);
        };
        uint32_t found = 0;
        // node v at x, y with its neighbors in the ring; t is the turn there
        auto corner = [&](uint32_t v, uint32_t before, uint32_t after, C x, C y, typename N::Area t) EARSTRIP_INLINE_LAMBDA {
            N &node = n[v];
            node.x = (decltype(N::x))x;
            node.y = (decltype(N::y))y;
            node.prev = (Link<N>)(reversed ? after : before);
            node.next = (Link<N>)(reversed ? before : after);
            if constexpr (Single) {
                // written for every node, kept only for reflex ones
                const bool reflex = (reversed ? -t : t) <= 0;
                if constexpr (Small<N>)
                    cells[found] = {(int16_t)x, (int16_t)y};
                item[found] = (Link<N>)v;
                slot[v] = reflex ? (Link<N>)found : Free<N>;
                found += reflex;
            }
        };
        C firstX, firstY, x, y;
        if (!read(0, firstX, firstY))
            return false;
        // before - last - x, y are the vertices kept so far
        uint32_t i = 1;
        for (; i < size; ++i) {
            if (!read(i, x, y))
                return false;
            if (x != firstX || y != firstY)
                break;
            skip(first + i, x, y);
        }
        if (i == size)
            return true;
        const uint32_t second = first + i;
        uint32_t before = first, last = second, right = x > firstX ? second : first, count = 2;
        C lastX = x, lastY = y, rightX = x > firstX ? x : firstX;
        C ex = x - firstX, ey = y - firstY; // the edge to last
        auto advance = [&](C px, C py) EARSTRIP_INLINE_LAMBDA {
            ex = px - lastX;
            ey = py - lastY;
            lastX = px;
            lastY = py;
        };
        // Measure y from the first point so a small ring far from the origin retains its winding.
        const C baseY = Small<N> ? 0 : firstY;
        Sum sum = (Sum)-ex * ((firstY - baseY) + (y - baseY));
        for (++i; i < size; ++i) {
            const uint32_t v = first + i;
            if (!read(i, x, y))
                return false;
            if (x == lastX && y == lastY) {
                skip(v, x, y);
                continue;
            }
            corner(last, before, v, lastX, lastY, detail::cross(ex, ey, x - lastX, y - lastY));
            sum -= (Sum)(x - lastX) * ((lastY - baseY) + (y - baseY));
            if constexpr (!Single) {
                right = x > rightX ? v : right;
                rightX = x > rightX ? x : rightX;
            }
            advance(x, y);
            before = last;
            last = v;
            ++count;
        }
        if (lastX == firstX && lastY == firstY) {
            // the closing point; the corner before it is right but for its link
            skip(last, lastX, lastY);
            last = before;
            (reversed ? n[last].prev : n[last].next) = (Link<N>)first;
            lastX = n[last].x;
            lastY = n[last].y;
            --count;
        } else {
            sum -= (Sum)(firstX - lastX) * ((lastY - baseY) + (firstY - baseY));
            corner(last, before, first, lastX, lastY, detail::cross(ex, ey, firstX - lastX, firstY - lastY));
        }
        if (count >= 3) {
            advance(firstX, firstY);
            corner(first, last, second, firstX, firstY, detail::cross(ex, ey, n[second].x - firstX, n[second].y - firstY));
        }
        if constexpr (Small<N>)
            area = (double)sum;
        else
            area = count == 3 ? triangleTurn(n[first], n[second], n[last]) : sum;
        kept = count;
        rightmost = right;
        _blockerCount = found;
        return true;
    }

    // Turns the links of the ring through v over.
    template <class N> void turnOver(uint32_t v)
    {
        N *n = nodes<N>();
        uint32_t w = v;
        do {
            std::swap(n[w].prev, n[w].next);
            w = n[w].prev;
        } while (w != v);
        _reversed = !_reversed;
    }

    // True when the edges of a ring with convex corners turn around once: they start going up once.
    template <class N> bool turnsOnce(uint32_t count) const
    {
        const N *n = nodes<N>();
        auto up = [n](uint32_t v) {
            const N &a = n[v], &b = n[a.next];
            return (uint32_t)((b.y > a.y) | ((b.y == a.y) & (b.x > a.x)));
        };
        uint32_t v = 0, rounds = 0, last = up(n[0].prev);
        for (uint32_t i = 0; i < count; ++i) {
            const uint32_t now = up(v);
            rounds += now & ~last;
            last = now;
            v = n[v].next;
        }
        return rounds == 1;
    }

    // Lists the reflex corners of the linked boundary through start as blockers; returns the vertex count.
    template <class N> uint32_t classify(uint32_t start)
    {
        const N *n = nodes<N>();
        Link<N> *item = items<N>();
        const Slots<N> slot = slots<N>();
        uint32_t count = 0, found = 0, v = start;
        do {
            const N &node = n[v];
            const bool reflex = turn(n[node.prev], node, n[node.next]) <= 0;
            if constexpr (Small<N>)
                _work.cells[found] = {node.x, node.y};
            item[found] = (Link<N>)v;
            slot[v] = reflex ? (Link<N>)found : Free<N>;
            found += reflex;
            count++;
            v = node.next;
        } while (v != start);
        _blockerCount = found;
        return count;
    }

    // While the holes are joined, the items' room has a mark for every node: is it part of the boundary?
    uint8_t *marks() const { return static_cast<uint8_t *>(_work.items); }
    EARSTRIP_INLINE bool merged(uint32_t v) const { return marks()[v] != 0; }
    void merge(uint32_t first, uint32_t count) { std::fill_n(marks() + first, count, (uint8_t)1); }

    // The hole of a vertex
    const Hole &holeOf(uint32_t v) const
    {
        return *(std::upper_bound(_holes.begin(), _holes.end(), v, [](uint32_t a, const Hole &hole) { return a < hole.first; }) - 1);
    }

    static uint64_t key(const Node &p) { return detail::bits(p.x) * 0x9E3779B97F4A7C15ull ^ detail::bits(p.y) * 0xC2B2AE3D27D4EB4Full; }
    static uint64_t key(const Spot &p) { return ((uint32_t)(uint16_t)p.x | (uint32_t)(uint16_t)p.y << 16) * 0x9E3779B97F4A7C15ull; }

    // Chains nodes at equal positions; false when there are none.
    template <class N> bool findTouches()
    {
        const N *n = nodes<N>();
        const Slots<N> same = slots<N>();
        const uint32_t used = _vertices;
        // The blocker cells and items are not needed yet: that many entries per node have room there.
        const size_t entries = (Small<N> ? 3 : 2) * (size_t)used;
        Link<N> *table = ::new ((void *)_work.cells) Link<N>[entries];
        std::fill_n(table, entries, Free<N>);
        bool found = false;
        for (uint32_t i = 0; i < used; ++i) {
            const N &a = n[i];
            same[i] = (Link<N>)i;
            if (a.next == i)
                continue;
            uint64_t k = key(a);
            k ^= k >> 31;
            k *= 0xBF58476D1CE4E5B9ull;
            size_t h = (size_t)((k >> 32) * entries >> 32);
            while (true) {
                const Link<N> j = table[h];
                if (j == Free<N>) {
                    table[h] = (Link<N>)i;
                    break;
                }
                if (samePos(n[j], a)) {
                    same[i] = same[j];
                    same[j] = (Link<N>)i;
                    found = true;
                    break;
                }
                h = h + 1 < entries ? h + 1 : 0;
            }
        }
        return found;
    }

    // Joins every unmerged hole that shares a vertex with the merged nodes [first, first + count), transitively.
    template <class N> void joinTouchingRings(uint32_t first, uint32_t count)
    {
        const Slots<N> same = slots<N>();
        _queue.clear();
        _queue.push_back(first);
        _queue.push_back(count);
        while (!_queue.empty()) {
            const uint32_t end = _queue.back() + _queue[_queue.size() - 2];
            const uint32_t begin = _queue[_queue.size() - 2];
            _queue.resize(_queue.size() - 2);
            for (uint32_t s = begin; s < end; ++s) {
                for (uint32_t v = same[s]; v != s; v = same[v]) {
                    if (merged(v))
                        continue;
                    const Hole &hole = holeOf(v);
                    if (!joinTouching<N>(hole))
                        continue;
                    merge(hole.first, hole.size);
                    _queue.push_back(hole.first);
                    _queue.push_back(hole.size);
                }
            }
        }
    }

    // Splices a hole into the boundary at a vertex they share; false when it touches nothing merged.
    template <class N> bool joinTouching(const Hole &hole)
    {
        N *n = nodes<N>();
        const Slots<N> same = slots<N>();
        for (uint32_t s = hole.first; s < hole.first + hole.size; ++s) {
            for (uint32_t v = same[s]; v != s; v = same[v]) {
                if (!merged(v))
                    continue;
                const uint32_t vn = n[v].next, sn = n[s].next;
                if (!inSector(v, n[n[s].prev], false) || !inSector(v, n[sn], false) || !inSector(s, n[n[v].prev], false) || !inSector(s, n[vn], false))
                    continue;
                // v -> hole after s ... s -> boundary after v
                n[v].next = (Link<N>)sn;
                n[sn].prev = (Link<N>)v;
                n[s].next = (Link<N>)vn;
                n[vn].prev = (Link<N>)s;
                boundEdge<N>(v);
                boundEdge<N>(s);
                return true;
            }
        }
        return false;
    }

    // Bounds the edges of count nodes in blocks. Bridges scan nodes in storage order. The crossing search scans the edges in
    // walking order.
    template <class N> void boundBlocks(uint32_t count, const uint32_t *cycle = nullptr)
    {
        using C = decltype(N::x);
        const size_t bytes = ((count >> BlockShift<N> >> 3) + 1) * sizeof(Blocks<N>);
        std::uninitialized_fill_n(reinterpret_cast<C *>(_blocks.fit(bytes)), bytes / sizeof(C), std::numeric_limits<C>::max());
        for (uint32_t i = 0; i < (cycle ? count : _vertices); ++i)
            boundEdge<N>(cycle ? cycle[i] : i, i >> BlockShift<N>);
    }

    template <class N> Blocks<N> *blocks() const { return reinterpret_cast<Blocks<N> *>(_blocks.block.get()); }

    // Widens the bounds of node v's block by v and the end of its edge; called whenever the edge changes.
    template <class N> EARSTRIP_INLINE void boundEdge(uint32_t v) { boundEdge<N>(v, v >> BlockShift<N>); }
    template <class N> EARSTRIP_INLINE void boundEdge(uint32_t v, uint32_t block)
    {
        const N *n = nodes<N>();
        const N &a = n[v], &b = n[a.next];
        Blocks<N> &box = blocks<N>()[block >> 3];
        const uint32_t k = block & 7;
        using C = decltype(N::x);
        box.minX[k] = std::min(box.minX[k], std::min(a.x, b.x));
        box.minusMaxX[k] = std::min(box.minusMaxX[k], (C)-std::max(a.x, b.x));
        box.minY[k] = std::min(box.minY[k], std::min(a.y, b.y));
        box.minusMaxY[k] = std::min(box.minusMaxY[k], (C)-std::max(a.y, b.y));
    }

    // True when point p lies in the sector of node t's corner.
    template <class N> bool inSector(uint32_t t, const N &p, bool strict) const
    {
        const N *n = nodes<N>();
        const N &v = n[t], &a = n[v.prev], &c = n[v.next];
        const auto c1 = turn(a, v, p), c2 = turn(v, c, p);
        if (turn(a, v, c) > 0)
            return strict ? c1 > 0 && c2 > 0 : c1 >= 0 && c2 >= 0;
        return strict ? c1 > 0 || c2 > 0 : c1 >= 0 || c2 >= 0;
    }

    // Among the boundary nodes at target's position, the one whose sector contains p, or None.
    template <class N> uint32_t pickCopy(uint32_t target, const N &p) const
    {
        if (inSector(target, p, true))
            return target;
        const Slots<N> same = slots<N>();
        uint32_t loose = inSector(target, p, false) ? target : None;
        for (uint32_t v = same[target]; v != target; v = same[v]) {
            if (!merged(v))
                continue;
            if (inSector(v, p, true))
                return v;
            if (loose == None && inSector(v, p, false))
                loose = v;
        }
        return loose;
    }

    // Calls f with the nodes of the blocks that meet the box; right can shrink on the way.
    template <class N, class F> EARSTRIP_INLINE void scan(Number<N> left, const Number<N> &right, Number<N> lo, Number<N> hi, F f) const
    {
        using C = decltype(N::x);
        const uint32_t used = _vertices + (uint32_t)_copies.size();
        const Blocks<N> *b = blocks<N>();
        for (uint32_t base = 0; base < used; base += 8 * BlockSize<N>, ++b) {
            uint32_t hits = 0; // bit k: block k meets the box
            for (uint32_t k = 0; k < 8; ++k)
                hits |= (uint32_t)!b->misses(k, (C)left, (C)right, (C)lo, (C)hi) << k;
            for (; hits; hits &= hits - 1) {
                const uint32_t first = base + (detail::lowestBit(hits) << BlockShift<N>), end = std::min(used, first + BlockSize<N>);
                for (uint32_t v = first; v < end; ++v)
                    f(v);
            }
        }
    }

    // Joins the hole through its rightmost node m to the boundary (Eberly); false when no boundary vertex is visible.
    template <class N> bool bridge(uint32_t m)
    {
        using C = Number<N>;
        N *n = nodes<N>();
        const C mx = n[m].x, my = n[m].y;
        const N &hp = n[n[m].prev], &hn = n[n[m].next];
        // the nearest crossing so far and its whole part, or infinity
        double bestX = std::numeric_limits<double>::infinity();
        C right = Small<N> ? (C)INT16_MAX : (C)bestX, rayX = right;
        uint32_t edge = None, onEdge = None, onRay = None;
        bool up = false;
        // the boundary is every node of a merged ring, each with its outgoing edge; a block whose edges all lie above,
        // below or left of the ray, or right of the nearest crossing so far, has nothing for it
        scan<N>(mx, right, my, my, [&](uint32_t v) EARSTRIP_INLINE_LAMBDA {
            const N &a = n[v], &b = n[a.next];
            if ((a.x < mx) & (b.x < mx))
                return;
            // nearest vertex lying on the ray itself, which the crossing test passes over
            if (a.y == my && a.x > mx && a.x < rayX && merged(v)) {
                rayX = a.x;
                onRay = v;
            }
            bool through = false;
            if ((a.y <= my) != (b.y <= my)) {
                // computed from the lower end so that coincident bridge edges give the same x
                const N &lo = a.y < b.y ? a : b, &hi = a.y < b.y ? b : a;
                const double x = lo.y == my ? (double)lo.x : lo.x + (double)(my - lo.y) * (hi.x - lo.x) / (hi.y - lo.y);
                if (x >= mx && x <= bestX && merged(v)) {
                    const bool u = b.y > a.y;
                    if (x < bestX || (u && !up)) {
                        bestX = x;
                        right = (C)x;
                        edge = v;
                        up = u;
                    }
                    through = x == mx && lo.y != my;
                }
            } else if (a.y == my && b.y == my) {
                through = ((a.x < mx && mx < b.x) || (b.x < mx && mx < a.x)) && merged(v);
            }
            // m inside this edge with the hole on its inner side
            if (through && turn(a, b, hp) >= 0 && turn(a, b, hn) >= 0)
                onEdge = v;
        });

        if (onEdge != None) {
            // m lies on the edge: insert the hole into it.
            const uint32_t m2 = copy<N>(m), mp = n[m].prev, edgeEnd = n[onEdge].next;
            join<N>(onEdge, m);
            join<N>(mp, m2);
            join<N>(m2, edgeEnd);
            return true;
        }
        if (onRay != None && rayX < bestX) {
            // The ray touches a vertex before any crossing: nothing lies between it and m.
            const uint32_t t = pickCopy(onRay, n[m]);
            if (t != None) {
                splice<N>(t, m);
                return true;
            }
        }
        if (edge == None)
            return false;
        const uint32_t edgeEnd = n[edge].next;
        const N &ea = n[edge], &eb = n[edgeEnd];
        uint32_t hit = ea.y == my && ea.x == bestX ? edge : eb.y == my && eb.x == bestX ? edgeEnd : None;
        if (hit != None) {
            // The ray hits a vertex: visible when m lies in the sector of one of its copies.
            const uint32_t t = pickCopy(hit, n[m]);
            if (t == None)
                return false;
            splice<N>(t, m);
            return true;
        }
        if (!up)
            return false;
        // Visible candidate: the edge end with larger x unless a blocker in triangle m, hit point, p is closer in angle.
        const uint32_t pi = ea.x >= eb.x ? edge : edgeEnd;
        const C px = n[pi].x, py = n[pi].y;
        const bool above = py > my;
        const C y0 = above ? my : py, y1 = above ? py : my;
        const Point from = {(double)mx, (double)my}, on = {bestX, (double)my}, to = {(double)px, (double)py};
        uint32_t best = None;
        double bdx = 0, bdy = 0;
        scan<N>(mx, px, y0, y1, [&](uint32_t v) EARSTRIP_INLINE_LAMBDA {
            const N &r = n[v];
            const bool box = (r.x >= mx) & (r.x <= px) & (r.y >= y0) & (r.y <= y1);
            if (!box || (r.x == px && r.y == py) || r.next == v || !merged(v))
                return;
            const Point p = {(double)r.x, (double)r.y};
            const bool inside = above ? turn(from, on, p) >= 0 && turn(on, to, p) >= 0 && turn(to, from, p) >= 0
                                      : turn(from, to, p) >= 0 && turn(to, on, p) >= 0 && turn(on, from, p) >= 0;
            if (inside && turn(n[r.prev], r, n[r.next]) <= 0) {
                const double dx = p.x - from.x, dy = std::abs(p.y - from.y);
                const double lhs = dy * bdx, rhs = bdy * dx;
                if (best == None || lhs < rhs || (lhs == rhs && dx < bdx)) {
                    best = v;
                    bdx = dx;
                    bdy = dy;
                }
            }
        });
        const uint32_t target = best != None ? best : pi;
        const uint32_t t = pickCopy(target, n[m]);
        splice<N>(t != None ? t : target, m);
        return true;
    }

    // Makes a -> b an edge of the boundary.
    template <class N> void join(uint32_t a, uint32_t b)
    {
        N *n = nodes<N>();
        n[a].next = (Link<N>)b;
        n[b].prev = (Link<N>)a;
        boundEdge<N>(a);
    }

    // Another node at the position of node v
    template <class N> uint32_t copy(uint32_t v)
    {
        const uint32_t c = _vertices + (uint32_t)_copies.size();
        _copies.push_back(v < _vertices ? v : _copies[v - _vertices]);
        N *n = nodes<N>();
        const Slots<N> same = slots<N>();
        n[c] = n[v];
        same[c] = same[v];
        same[v] = (Link<N>)c;
        marks()[c] = 1;
        return c;
    }

    // Bridge between boundary node t and hole node m: t -> m ... hole ... m' -> t'.
    template <class N> void splice(uint32_t t, uint32_t m)
    {
        const N *n = nodes<N>();
        const uint32_t t2 = copy<N>(t), m2 = copy<N>(m), tn = n[t].next, mp = n[m].prev;
        join<N>(t, m);
        join<N>(mp, m2);
        join<N>(m2, t2);
        join<N>(t2, tn);
    }

    // A nearly flat triangle can lose its winding even when subtracting the coordinates.
    // Sum the six signed products as a floating-point expansion, least significant term first.
    // Each product splits into two doubles and adding a double grows the expansion by at most one.
    static double slowTurn(const Point &a, const Point &b, const Point &c)
    {
        double terms[12]{};
        int count = 0;
        auto add = [&](double value) {
            int kept = 0;
            for (int i = 0; i < count; ++i) {
                const double t = terms[i], sum = value + t, part = sum - value;
                const double error = (value - (sum - part)) + (t - part);
                if (error != 0)
                    terms[kept++] = error;
                value = sum;
            }
            if (value != 0)
                terms[kept++] = value;
            count = kept;
        };
        auto product = [&](double x, double y) {
            const double p = x * y;
            add(std::fma(x, y, -p));
            add(p);
        };
        product(a.x, b.y);
        product(-a.y, b.x);
        product(b.x, c.y);
        product(-b.y, c.x);
        product(c.x, a.y);
        product(-c.y, a.x);
        return count ? terms[count - 1] : 0;
    }

    // Only the sign is used. Each product includes two rounded differences and a multiplication.
    EARSTRIP_INLINE static double triangleTurn(const Point &a, const Point &b, const Point &c)
    {
        const double left = (b.x - a.x) * (c.y - a.y), right = (b.y - a.y) * (c.x - a.x);
        const double det = left - right;
        const double bound = (std::abs(left) + std::abs(right)) * (4 * std::numeric_limits<double>::epsilon());
        return std::abs(det) > bound || bound == 0 ? det : slowTurn(a, b, c);
    }

    // A triangle or a strictly convex quad needs no nodes. In list mode write the
    // same indices as triangles() would give for the single strip, in either winding.
    template <class Ring> EARSTRIP_INLINE bool emitSmall(const Ring &ring, uint32_t count)
    {
        auto point = [&](uint32_t i) { return Point{(double)ring.x(i), (double)ring.y(i)}; };
        const Point a = point(0), b = point(1), c = point(2);
        double area;
        if (count == 3) {
            area = triangleTurn(a, b, c);
            count = area == 0 ? 2 : 3; // a flat one has nothing to cover
        } else {
            area = turn(a, b, c);
            if (!convexQuad(a, b, c, point(3), area))
                return false;
        }
        const bool clockwise = area < 0;
        _strips.clear();
        _stripEnds.clear();
        _stripCW.clear();
        _droppedHoles = _forced = false;
        if (_listMode) {
            // the list still has its last size, mostly the same
            _list.resize(3 * (size_t)(count - 2));
            Index *o = _list.data();
            if (count >= 3)
                writeTriangle(o, 0, 1, (Index)(count - 1), clockwise);
            if (count == 4)
                writeTriangle(o + 3, 1, 3, 2, !clockwise);
            return true;
        }
        _list.clear();
        if (count >= 3) {
            _strips.resize(count);
            Index *o = _strips.data();
            o[0] = 0;
            o[1] = 1;
            o[2] = (Index)(count - 1);
            o[count - 1] = 2;
            endStrip(count, clockwise);
        }
        return true;
    }

    // True when all four corners of a single quad turn in the given direction.
    EARSTRIP_INLINE static bool convexQuad(const Point &a, const Point &b, const Point &c, const Point &d, double area)
    {
        const double sign = area < 0 ? -1.0 : 1.0;
        return std::min(std::min(turn(d, a, b) * sign, area * sign), std::min(turn(b, c, d) * sign, turn(c, d, a) * sign)) > 0;
    }

    // A convex ring is one zig-zag strip from its first vertex, wound the way the ring runs.
    template <class N> void emitConvex(uint32_t count, bool clockwise)
    {
        const N *n = nodes<N>();
        // the links run counter-clockwise
        auto after = [&](uint32_t v) -> uint32_t { return clockwise ? n[v].prev : n[v].next; };
        auto before = [&](uint32_t v) -> uint32_t { return clockwise ? n[v].next : n[v].prev; };
        uint32_t lo = after(0), hi = before(0);
        if (_direct) {
            _list.resize(3 * (size_t)(count - 2));
            Index *o = _list.data();
            uint32_t p = 0, q = lo;
            lo = after(lo);
            bool low = false;
            for (uint32_t k = count - 2; k > 0; --k, low = !low, o += 3) {
                const uint32_t z = low ? lo : hi;
                writeTriangle(o, (Index)p, (Index)q, (Index)z, low != clockwise);
                (low ? lo : hi) = low ? after(z) : before(z);
                p = q;
                q = z;
            }
            return;
        }
        _strips.resize(count);
        Index *o = _strips.data();
        o[0] = 0;
        for (uint32_t k = 1; k < count; ++k) {
            o[k] = (Index)lo;
            lo = after(lo);
            if (++k < count) {
                o[k] = (Index)hi;
                hi = before(hi);
            }
        }
        endStrip(count, clockwise);
    }

    // The triangle a strip adds with z after p and q; every other one is turned over.
    EARSTRIP_INLINE static void writeTriangle(Index *o, Index p, Index q, Index z, bool turned)
    {
        o[0] = turned ? q : p;
        o[1] = turned ? p : q;
        o[2] = z;
    }

    // A strip ends before index end; clockwise: its first triangle runs clockwise.
    EARSTRIP_INLINE void endStrip(uint32_t end, bool clockwise)
    {
        _stripEnds.push_back(end);
        _stripCW.push_back(clockwise);
    }

    // Index of a node. Copies of Spots get theirs in the end.
    template <class N> EARSTRIP_INLINE Index indexOf(uint32_t v) const
    {
        if constexpr (Small<N>)
            return (Index)v;
        else
            return (Index)(v < _vertices ? v : _copies[v - _vertices]);
    }

    // Lays the grid of the ear test over the bounding box of the first _gridNodes nodes. Integer coordinates that span at
    // most GridSize keep their exact differences, others are scaled and rounded down.
    void makeGrid()
    {
        const uint32_t used = _gridNodes;
        _gridNodes = 0;
        const Node *n = nodes<Node>();
        double minX = n[0].x, minY = n[0].y, maxX = minX, maxY = minY, sum = minX + minY;
        for (uint32_t i = 1; i < used; ++i) {
            minX = std::min(minX, n[i].x);
            maxX = std::max(maxX, n[i].x);
            minY = std::min(minY, n[i].y);
            maxY = std::max(maxY, n[i].y);
            sum += n[i].x + n[i].y;
        }
        // Not a number would pass the bounds unseen, but not the sum.
        const double extent = std::max(maxX - minX, maxY - minY);
        _finite = std::isfinite(extent) && std::isfinite(sum);
        if (!_finite)
            return;
        _gridX = minX;
        _gridY = minY;
        _gridScale = 1;
        _exactGrid = extent <= GridSize && detail::wholeNumber(minX) && detail::wholeNumber(minY);
        for (uint32_t i = 0; i < used && _exactGrid; i += 64) {
            bool whole = true;
            for (uint32_t k = i; k < std::min(used, i + 64); ++k)
                whole = whole & (minX + (int32_t)(n[k].x - minX) == n[k].x) & (minY + (int32_t)(n[k].y - minY) == n[k].y);
            _exactGrid = whole;
        }
        if (!_exactGrid)
            _gridScale = extent > 0 ? GridSize / extent : 0;
        // the scale of a tiny extent can overflow
        _finite = std::isfinite(_gridScale);
    }

    // The cell of a boundary node
    EARSTRIP_INLINE Cell cellOf(const Node &v) const
    {
        return {(int16_t)(int32_t)((v.x - _gridX) * _gridScale), (int16_t)(int32_t)((v.y - _gridY) * _gridScale)};
    }

    EARSTRIP_INLINE static Cell cellOf(const Spot &v) { return {v.x, v.y}; }

    // Puts the blockers on the grid, many of them sorted into buckets along the longer axis of their bounds, so a query
    // is one contiguous range; fewer stay in one bucket.
    template <class N> void buildIndex()
    {
        const uint32_t count = _live = _built = _blockerCount;
        _buckets = 1;
        if constexpr (!Small<N>) {
            // a few are tested on the nodes
            if (count < FewBlockers)
                return;
            // Most polygons never need the grid. The cleanup or a loop cut off can have more blockers than the boundary had
            // at first, so it is made here, once.
            if (_gridNodes)
                makeGrid();
            if (!_finite)
                return;
        }
        const N *n = nodes<N>();
        Cell *cells = _work.cells;
        Link<N> *item = items<N>();
        std::fill_n(cells + count, Padding, Gone<N>); // an ear test can run over the end
        if (count <= SmallBlockers) {
            // Spots have their cells from the start
            for (uint32_t i = 0; i < count && !Small<N>; ++i)
                cells[i] = cellOf(n[item[i]]);
            return;
        }
        buildBuckets<N>();
    }

    template <class N> EARSTRIP_NOINLINE void buildBuckets()
    {
        const uint32_t count = _blockerCount;
        const N *n = nodes<N>();
        Cell *cells = _work.cells;
        Link<N> *item = items<N>();
        // the items are written in bucket order, so their nodes are read from a copy
        _scratch.assign(item, item + count);
        const uint32_t *blockers = _scratch.data();
        int32_t minX = INT16_MAX, minY = INT16_MAX, maxX = INT16_MIN, maxY = INT16_MIN;
        for (uint32_t i = 0; i < count; ++i) {
            const Cell p = cells[i] = cellOf(n[blockers[i]]);
            minX = std::min<int32_t>(minX, p.x);
            maxX = std::max<int32_t>(maxX, p.x);
            minY = std::min<int32_t>(minY, p.y);
            maxY = std::max<int32_t>(maxY, p.y);
        }
        _axisY = maxY - minY > maxX - minX;
        _bucketOrigin = _axisY ? minY : minX;
        _bucketRange = _axisY ? maxY - minY : maxX - minX;
        const uint32_t buckets = std::min(count / BlockersPerBucket, MaxBuckets);
        _buckets = buckets;
        _bucketScale = (buckets << 16) / (uint32_t)(_bucketRange + 1);
        _bucketStart.assign(buckets + 1, 0);
        uint32_t *start = _bucketStart.data();
        for (uint32_t i = 0; i < count; ++i)
            start[bucket(_axisY ? cells[i].y : cells[i].x) + 1]++;
        for (uint32_t c = 0; c < buckets; ++c)
            start[c + 1] += start[c];
        // fill from each bucket's start, then shift the starts back
        const Slots<N> slot = slots<N>();
        for (uint32_t k = 0; k < count; ++k) {
            const uint32_t b = blockers[k];
            const Cell p = cellOf(n[b]);
            const uint32_t i = start[bucket(_axisY ? p.y : p.x)]++;
            cells[i] = p;
            item[i] = (Link<N>)b;
            slot[b] = (Link<N>)i;
        }
        for (uint32_t c = buckets; c > 0; --c)
            start[c] = start[c - 1];
        start[0] = 0;
    }

    // Bucket of a cell coordinate; the ends of a query can lie outside the blockers' bounds.
    uint32_t bucket(int32_t u) const { return (uint32_t)std::clamp(u - _bucketOrigin, 0, _bucketRange) * _bucketScale >> 16; }

    // Marks the blockers among count items, 32 at most, that lie on the inner side of all three sides: bit k is item k.
    // Without branches; reads up to three items past the last.
    EARSTRIP_INLINE static uint32_t insideMask(const Cell *cells, uint32_t count, const detail::Side &ab, const detail::Side &bc, const detail::Side &ca)
    {
#if defined(EARSTRIP_SIMD)
        using namespace detail;
        I4 hits = noBits(), bit = firstBits();
        for (uint32_t i = 0; i < count; i += 4) {
            const Cells p = load(cells + i);
            hits = either(hits, notNegative(either(either(ab(p), bc(p)), ca(p)), bit));
            bit = nextBits(bit);
        }
        // the items past the last are not in the range
        return fold(hits) & (uint32_t)((uint64_t(1) << count) - 1);
#else
        uint32_t hits = 0;
        for (uint32_t i = 0; i < count; ++i)
            hits |= (uint32_t)((ab(cells[i]) | bc(cells[i]) | ca(cells[i])) >= 0) << i;
        return hits;
#endif
    }

    // The items of the buckets that a triangle with these corners spans
    EARSTRIP_INLINE void itemRange(Cell a, Cell b, Cell c, uint32_t &begin, uint32_t &end) const
    {
        const uint32_t *start = _bucketStart.data();
        const int32_t ua = _axisY ? a.y : a.x, ub = _axisY ? b.y : b.x, uc = _axisY ? c.y : c.x;
        begin = start[bucket(std::min(ua, std::min(ub, uc)))];
        end = start[bucket(std::max(ua, std::max(ub, uc))) + 1];
    }

    // The ear test on Nodes: true when none of the live blockers lies in the closed triangle of the corner b with its
    // neighbors a and c, counter-clockwise, away from its corners.
    EARSTRIP_INLINE_BIG bool emptyCorner(uint32_t live, uint32_t a, uint32_t b, uint32_t c) const
    {
        const Node *n = nodes<Node>();
        if (live < FewBlockers || !_finite)
            return emptyTriangleFew(live, n[a], n[b], n[c], a, c);
        return emptyTriangle(live, n[a], n[b], n[c], a, c);
    }

    // One pass over the buckets the triangle spans marks the blockers in it, a gone one being left of the grid; the
    // rare hits are then checked on the nodes.
    EARSTRIP_NOINLINE bool emptyTriangle(uint32_t live, const Node &a, const Node &b, const Node &c, uint32_t ia, uint32_t ic) const
    {
        const Cell pa = cellOf(a), pb = cellOf(b), pc = cellOf(c);
        uint32_t begin = 0, end = live;
        if (_buckets > 1)
            itemRange(pa, pb, pc, begin, end);
        // Rounding moves a position by less than a cell, half a cell from the middle of that range. With it a side's
        // value changes by at most half the distances, along both axes, between its ends and the blocker, plus three.
        uint32_t slack = 0;
        if (!_exactGrid) {
            const int32_t width = std::max(pa.x, std::max(pb.x, pc.x)) - std::min(pa.x, std::min(pb.x, pc.x));
            const int32_t height = std::max(pa.y, std::max(pb.y, pc.y)) - std::min(pa.y, std::min(pb.y, pc.y));
            slack = 2 * (uint32_t)(width + height) + 8;
        }
        auto side = [&](Cell p, Cell q) {
            const int32_t nx = p.y - q.y, ny = q.x - p.x;
            return detail::Side(nx, ny, (uint32_t)(nx * p.x) + (uint32_t)(ny * p.y) - slack);
        };
        const detail::Side ab = side(pa, pb), bc = side(pb, pc), ca = side(pc, pa);
        const Node *n = nodes<Node>();
        const uint32_t *item = items<Node>();
        const NodeSlots slot = slots<Node>();
        for (uint32_t base = begin; base < end; base += 32) {
            uint32_t hits = insideMask(_work.cells + base, std::min(end - base, 32u), ab, bc, ca);
            // the neighbors lie in the triangle whenever they are blockers
            const uint32_t sa = slot[ia] - base, sc = slot[ic] - base;
            hits &= ~((uint32_t)(sa < 32) << (sa & 31));
            hits &= ~((uint32_t)(sc < 32) << (sc & 31));
            while (hits) {
                const uint32_t v = item[base + detail::lowestBit(hits)];
                const Node &p = n[v];
                hits &= hits - 1;
                if (!_exactGrid && (slot[v] == Free<Node> || !inTriangle(a, b, c, p)))
                    continue;
                if (!samePos(p, a) && !samePos(p, b) && !samePos(p, c))
                    return false;
            }
        }
        return true;
    }

    // True when p lies in the closed triangle a, b, c (counter-clockwise).
    static bool inTriangle(const Node &a, const Node &b, const Node &c, const Node &p)
    {
        return std::min(std::min(turn(a, b, p), turn(b, c, p)), turn(c, a, p)) >= 0;
    }

    // The same for the first count items on the nodes, a few or any number without a grid.
    EARSTRIP_INLINE bool emptyTriangleFew(uint32_t count, const Node &a, const Node &b, const Node &c, uint32_t ia, uint32_t ic) const
    {
        const Node *n = nodes<Node>();
        const uint32_t *item = items<Node>();
        // A single dent is often one of the two ends of the candidate diagonal.
        if (count == 1) {
            const Node &p = n[item[0]];
            return item[0] == ia || item[0] == ic || !inTriangle(a, b, c, p) || samePos(p, a) || samePos(p, b) || samePos(p, c);
        }
        const double abx = b.x - a.x, aby = b.y - a.y, bcx = c.x - b.x, bcy = c.y - b.y, cax = a.x - c.x, cay = a.y - c.y;
        for (uint32_t base = 0; base < count; base += 32) {
            uint32_t hits = 0;
            for (uint32_t i = 0; i < std::min(count - base, 32u); ++i) {
                const uint32_t v = item[base + i];
                const double px = n[v].x, py = n[v].y;
                const double ab = abx * (py - a.y) - aby * (px - a.x), bc = bcx * (py - b.y) - bcy * (px - b.x), ca = cax * (py - c.y) - cay * (px - c.x);
                const double side = std::min(std::min(ab, bc), ca);
                hits |= ((uint32_t)(side >= 0) & (uint32_t)(v != ia) & (uint32_t)(v != ic)) << i;
            }
            for (; hits; hits &= hits - 1) {
                const Node &p = n[item[base + detail::lowestBit(hits)]];
                if (!samePos(p, a) && !samePos(p, b) && !samePos(p, c))
                    return false;
            }
        }
        return true;
    }

    // Rebuilds the buckets from the live items once half of them are gone.
    template <class N> EARSTRIP_NOINLINE void rebuildIndex()
    {
        uint32_t found = 0;
        Cell *cells = _work.cells;
        Link<N> *item = items<N>();
        const Slots<N> slot = slots<N>();
        for (uint32_t i = 0; i < _built; ++i) {
            if (cells[i].x != Gone<N>.x) {
                const Link<N> node = item[i];
                cells[found] = cells[i];
                item[found] = node;
                slot[node] = (Link<N>)found;
                found++;
            }
        }
        _blockerCount = found;
        buildIndex<N>();
    }

    // Drops repeated points and zero-area corners from the boundary through v and lists its blockers again; returns the
    // vertex count.
    template <class N> EARSTRIP_NOINLINE uint32_t cleanup(uint32_t &v, uint32_t count)
    {
        N *n = nodes<N>();
        uint32_t since = 0;
        while (count >= 3 && since < count) {
            const uint32_t a = n[v].prev, b = n[v].next;
            if (turn(n[a], n[v], n[b]) == 0) {
                n[a].next = (Link<N>)b;
                n[b].prev = (Link<N>)a;
                count--;
                v = a;
                since = 0;
            } else {
                v = b;
                since++;
            }
        }
        if (count >= 3)
            classify<N>(v);
        return count;
    }

    // Blockers in the closed triangle a, b, c away from its corners, counted over the whole index.
    uint32_t blockersInside(const Node &a, const Node &b, const Node &c, uint32_t ia, uint32_t ic) const
    {
        const uint32_t end = _buckets == 1 ? _live : _built;
        const uint32_t *item = items<Node>();
        uint32_t hits = 0;
        for (uint32_t i = 0; i < end; ++i) {
            const uint32_t node = item[i];
            const Node &p = nodes<Node>()[node];
            if (slots<Node>()[node] == Free<Node> || node == ia || node == ic || !inTriangle(a, b, c, p))
                continue;
            hits += !samePos(p, a) && !samePos(p, b) && !samePos(p, c);
        }
        return hits;
    }

    // Finds two boundary edges through v that cross properly, a -> b and c -> d in walking order. Quadratic in the
    // boundary, which is why only small boundaries are split.
    EARSTRIP_RARE bool findCrossing(uint32_t v, uint32_t count, uint32_t &ia, uint32_t &ib, uint32_t &ic, uint32_t &id)
    {
        if (count > SplitLimit)
            return false;
        const Node *n = nodes<Node>();
        _scratch.clear();
        uint32_t w = v;
        for (uint32_t i = 0; i < count; ++i, w = n[w].next)
            _scratch.push_back(w);
        _scratch.push_back(v);
        // A split changes the walking order. Rebuild the bounds for this loop before looking for its first crossing.
        if (count > BlockSize<Node>)
            boundBlocks<Node>(count, _scratch.data());
        for (uint32_t i = 0; i + 2 < count; ++i) {
            const Node &a = n[_scratch[i]], &b = n[_scratch[i + 1]];
            const double minX = std::min(a.x, b.x), maxX = std::max(a.x, b.x), minY = std::min(a.y, b.y), maxY = std::max(a.y, b.y);
            const uint32_t end = count - (i == 0); // skip the edge into a
            for (uint32_t j = i + 2; j < end; ++j) {
                const uint32_t block = j >> BlockShift<Node>;
                if ((j & (BlockSize<Node> - 1)) == 0 && blocks<Node>()[block >> 3].misses(block & 7, minX, maxX, minY, maxY)) {
                    j += BlockSize<Node> - 1;
                    continue;
                }
                const Node &c = n[_scratch[j]], &d = n[_scratch[j + 1]];
                if (std::max(c.x, d.x) < minX || std::min(c.x, d.x) > maxX || std::max(c.y, d.y) < minY || std::min(c.y, d.y) > maxY)
                    continue;
                if (turn(a, b, c) * turn(a, b, d) < 0 && turn(c, d, a) * turn(c, d, b) < 0) {
                    ia = _scratch[i];
                    ib = _scratch[i + 1];
                    ic = _scratch[j];
                    id = _scratch[j + 1];
                    return true;
                }
            }
        }
        return false;
    }

    uint32_t cycleLength(uint32_t v) const
    {
        const Node *n = nodes<Node>();
        uint32_t count = 0, w = v;
        do {
            count++;
            w = n[w].next;
        } while (w != v);
        return count;
    }

    // Turns the cycle through v counter-clockwise; false when it has no area.
    bool orient(uint32_t v)
    {
        Node *n = nodes<Node>();
        double area = 0;
        uint32_t w = v;
        do {
            const Node &p = n[w], &q = n[p.next];
            area += p.x * q.y - q.x * p.y;
            w = p.next;
        } while (w != v);
        if (area < 0)
            turnOver<Node>(v);
        return area != 0;
    }

    // Even-odd test of point p against the rings as loaded, before any bridge or cut.
    EARSTRIP_RARE bool insideRings(double px, double py) const
    {
        const Node *n = nodes<Node>();
        bool inside = false;
        auto ring = [&](uint32_t first, uint32_t count) {
            for (uint32_t i = first, j = first + count - 1; i < first + count; j = i++) {
                const Node &a = n[j], &b = n[i];
                if ((a.y > py) != (b.y > py) && px < (b.x - a.x) * (py - a.y) / (b.y - a.y) + a.x)
                    inside = !inside;
            }
        };
        ring(0, _outerSize);
        for (const Hole &hole : _holes)
            ring(hole.first, hole.size);
        return inside;
    }

    // Leads the boundary from u to w past a crossing: straight on, or through a copy of p or q where that moves less area.
    void leadPast(uint32_t u, uint32_t w, double straight, uint32_t p, double byP, uint32_t q, double byQ)
    {
        Node *n = nodes<Node>();
        if (std::min(byP, byQ) <= straight) {
            const uint32_t c = copy<Node>(byP <= byQ ? p : q);
            n[u].next = c;
            n[c].prev = u;
            u = c;
        }
        n[u].next = w;
        n[w].prev = u;
    }

    // True when the rings fill (even-odd) most of what the strips from first on cover, going by about 64 of their triangles.
    EARSTRIP_RARE bool filled(size_t first) const
    {
        const Node *n = nodes<Node>();
        uint32_t k = first ? _stripEnds[first - 1] : 0, seen = 0;
        const uint32_t step = 1 + ((uint32_t)_strips.size() - k) / 64;
        double sum = 0;
        for (size_t s = first; s < _stripEnds.size(); k = _stripEnds[s++]) {
            for (; k + 2 < _stripEnds[s]; ++k) {
                if (seen++ % step)
                    continue;
                const Node &a = n[_strips[k]], &b = n[_strips[k + 1]], &c = n[_strips[k + 2]];
                const double area = std::abs(turn(a, b, c));
                sum += insideRings((a.x + b.x + c.x) / 3, (a.y + b.y + c.y) / 3) ? area : -area;
            }
        }
        return sum >= 0;
    }

    // Second run of a polygon the ears could not finish: the boundary is cut into loops at every crossing x, a -> b
    // crossing c -> d giving a -> x -> d ... and c -> x -> b .... In place of x a loop takes one of the other two ends, or
    // nothing, whichever moves the least area. Each is turned counter-clockwise and clipped on its own, and stays when the
    // rings fill it (even-odd, so both lobes of a figure eight and not a hole).
    EARSTRIP_RARE bool clipLoops(uint32_t v, uint32_t count)
    {
        Node *n = nodes<Node>();
        _loops.clear();
        _loops.push_back(v);
        _loops.push_back(count);
        while (!_loops.empty()) {
            const uint32_t c = _loops.back(), s = _loops[_loops.size() - 2];
            _loops.resize(_loops.size() - 2);
            if (c < 3)
                continue;
            uint32_t ia, ib, ic, id;
            if (findCrossing(s, c, ia, ib, ic, id)) {
                // x and two of the ends make a triangle; the areas of the four are to each other as the products of these
                const double ca = std::abs(turn(n[ic], n[id], n[ia])), cb = std::abs(turn(n[ic], n[id], n[ib]));
                const double cc = std::abs(turn(n[ia], n[ib], n[ic])), cd = std::abs(turn(n[ia], n[ib], n[id]));
                leadPast(ia, id, ca * cd, ic, ca * cc, ib, cb * cd);
                leadPast(ic, ib, cb * cc, ia, ca * cc, id, cb * cd);
                _forced = true;
                for (uint32_t w : {ia, ib}) {
                    _loops.push_back(w);
                    _loops.push_back(cycleLength(w));
                }
                continue;
            }
            if (!orient(s))
                continue;
            const size_t strips = _stripEnds.size(), indices = _strips.size();
            cutBoundary<Node>(s, classify<Node>(s));
            if (!filled(strips)) {
                _strips.resize(indices);
                _stripEnds.resize(strips);
                _stripCW.resize(strips);
            }
        }
        return true;
    }

    // ---- the blockers of the ear test, as the cutting keeps them

#if defined(EARSTRIP_SIMD)
    // Up to eight on Spots, in registers. Each keeps its place, the one in its slot, with eight bits in alive as long as it is
    // a blocker.
    struct Few {
        using Vertex = Spot;
        const uint16_t *slot;
        detail::Cells low, high;
        uint64_t alive;

        // True when a blocker lies in the closed triangle of the corner b away from its corners; area is the turn there.
        EARSTRIP_INLINE bool in(const Spot *n, uint32_t a, uint32_t b, uint32_t c, int32_t area) const
        {
            const detail::Corner corner(n[a], n[b], n[c], area);
            return (detail::bytes(corner(low), corner(high)) & alive) != 0;
        }
        // Takes node v off the blockers once its corner has turned convex.
        EARSTRIP_INLINE void refresh(uint32_t v, int32_t turn)
        {
            const uint32_t place = slot[v];
            const bool gone = (turn > 0) & (place != Free<Spot>);
            alive &= ~(gone ? 0xFFull << (8 * place & 63) : 0);
        }
        EARSTRIP_INLINE bool fitsRegisters() const { return false; }
        EARSTRIP_INLINE bool listed(uint32_t) const { return false; } // the turn tells it as fast
        EARSTRIP_INLINE void leave() const {}
    };
#endif

    // Any number in the index: a list without gaps, or buckets where those taken off leave a Gone cell.
    template <class N> struct Listed {
        using Vertex = N;
        Triangulator *t;
        Cell *cells;
        Link<N> *item;
        Slots<N> slot;
        uint32_t live;
        bool buckets;

        explicit Listed(Triangulator *owner)
            : t(owner), cells(owner->_work.cells), item(owner->template items<N>()), slot(owner->template slots<N>()), live(owner->_live),
              buckets(owner->_buckets > 1)
        {
        }
        EARSTRIP_INLINE bool in(const N *n, uint32_t a, uint32_t b, uint32_t c, typename N::Area area) const
        {
            if constexpr (!Small<N>) {
                return live && !t->emptyCorner(live, a, b, c);
            } else {
                uint32_t begin = 0, end = live;
                if (buckets)
                    t->itemRange(cellOf(n[a]), cellOf(n[b]), cellOf(n[c]), begin, end);
                if (begin == end)
                    return false;
                const detail::Corner corner(n[a], n[b], n[c], area);
#if defined(EARSTRIP_SIMD)
                // looks at the hits once in 64 blockers
                while (true) {
                    detail::I4 hits = detail::noBits();
                    const uint32_t stop = std::min(end, begin + 64);
                    for (; begin < stop; begin += 8)
                        hits = detail::either(hits, detail::either(corner(detail::load(cells + begin)), corner(detail::load(cells + begin + 4))));
                    if (detail::any(hits))
                        return true;
                    if (begin >= end)
                        return false;
                }
#else
                bool hit = false;
                for (; begin < end; ++begin)
                    hit |= corner(cells[begin]);
                return hit;
#endif
            }
        }
        EARSTRIP_INLINE void refresh(uint32_t v, typename N::Area turn)
        {
            if (turn <= 0 || slot[v] == Free<N>)
                return;
            const uint32_t i = slot[v];
            --live;
            if (!buckets) {
                const Link<N> last = item[live];
                cells[i] = cells[live];
                cells[live] = Gone<N>;
                item[i] = last;
                slot[last] = (Link<N>)i;
                slot[v] = Free<N>;
            } else {
                cells[i] = Gone<N>;
                slot[v] = Free<N>;
                if (live * 2 < t->_built) {
                    t->template rebuildIndex<N>();
                    live = t->_live;
                    buckets = t->_buckets > 1;
                }
            }
        }
        // Reflex for sure: saves the turn at v, and a vertex is never cut while it is a blocker, however its turn is rounded.
        EARSTRIP_INLINE bool listed(uint32_t v) const { return slot[v] != Free<N>; }
        // Few enough are left to go on in registers.
        EARSTRIP_INLINE bool fitsRegisters() const { return UseRegisters<N> && live <= InRegisters; }
        void leave() const { t->_live = t->_blockerCount = live; }
    };

    // ---- cutting

    // Room for the indices of count vertices: all of a list, more than most strips take.
    Cut begin(uint32_t v, uint32_t count)
    {
        if (_direct) {
            _list.resize(3 * (size_t)(count - 2));
            return {v, count, _list.data()};
        }
        // On reuse the actual counts drive the growth.
        if (!_stripEnds.capacity()) {
            _stripEnds.reserve(count / 3 + 1);
            _stripCW.reserve(count / 3 + 1);
        }
        const size_t used = _strips.size();
        _strips.resize(used + 2 * (size_t)count);
        return {v, count, _strips.data() + used};
    }

    // Room for count indices more
    EARSTRIP_NOINLINE Index *moreRoom(Index *out, uint32_t count)
    {
        const size_t used = (size_t)(out - _strips.data());
        _strips.resize(used + used / 2 + count);
        return _strips.data() + used;
    }

    // Leaves what was written, no more.
    bool end(const Cut &cut, bool complete)
    {
        std::vector<Index> &out = _direct ? _list : _strips;
        out.resize((size_t)(cut.out - out.data()));
        return complete;
    }

    template <class N> bool cutBoundary(uint32_t v, uint32_t count)
    {
        if (count < 3)
            return true;
        Cut cut = begin(v, count);
        return end(cut, _direct ? cutAll<true, N>(cut) : cutAll<false, N>(cut));
    }

    // Cuts the boundary, whose blockers are listed; false when no ear is left even after the cleanup and forced cuts are off.
    template <bool List, class N> bool cutAll(Cut &cut)
    {
        bool cleaned = false;
        while (true) {
            if (!UseRegisters<N> || _blockerCount > InRegisters)
                buildIndex<N>();
            while (true) {
                const uint32_t count = cut.count;
                if (cutListed<List, N>(cut))
                    return true;
                if (cut.count < count)
                    cleaned = false;
                if (!cleaned || Small<N> || !_careful)
                    break;
                forcedCut(cut);
                if (cut.count < 3)
                    return true;
                cleaned = false;
            }
            if (cleaned)
                return false;
            cut.count = cleanup<N>(cut.v, cut.count);
            cleaned = true;
            if (cut.count < 3)
                return true;
        }
    }

    // Goes over to registers when they can hold the blockers that are left.
    template <bool List, class N> bool cutListed(Cut &cut)
    {
#if defined(EARSTRIP_SIMD)
        if constexpr (Small<N>) {
            if (_blockerCount > InRegisters && cutEars<List>(cut, Listed<N>(this)))
                return true;
            if (_blockerCount > InRegisters)
                return false;
            const uint64_t alive = _blockerCount ? ~0ull >> (64 - 8 * _blockerCount) : 0;
            return cutEars<List>(cut, Few{slots<N>(), detail::load(_work.cells), detail::load(_work.cells + 4), alive});
        }
#endif
        return cutEars<List>(cut, Listed<N>(this));
    }

    // Cuts ears into zig-zag strips, or their triangles for a List. Returns true when nothing is left and false after a
    // whole round without an ear or once the blockers fit in registers.
    template <bool List, class Blockers> EARSTRIP_NOINLINE bool cutEars(Cut &cut, const Blockers &given)
    {
        using N = typename Blockers::Vertex;
        using Area = typename N::Area;
        Blockers blockers = given; // the compiler keeps a local copy in registers
        N *const n = nodes<N>();
        uint32_t v = cut.v, count = cut.count, tried = 0;
        Index *o = cut.out, *first = _strips.data(), *last = first + _strips.size();
        // As in classify(), only a turn of 0 or less is reflex: one that is not a number is not.
        auto ear = [&](uint32_t a, uint32_t b, uint32_t c, Area area) EARSTRIP_INLINE_LAMBDA { return !(area <= 0) && !blockers.in(n, a, b, c, area); };
        auto leave = [&](bool done) {
            blockers.leave();
            cut = {v, count, o};
            return done;
        };
        while (true) {
            const uint32_t a = n[v].prev, b = n[v].next;
            if (blockers.listed(v) || !ear(a, v, b, turn(n[a], n[v], n[b]))) {
                v = b;
                if (++tried < count)
                    continue;
                return leave(false);
            }
            tried = 0;
            // A strip over all that is left takes count indices.
            if (!List && (size_t)(last - o) < count) {
                o = moreRoom(o, count);
                first = _strips.data();
                last = first + _strips.size();
            }
            --count;
            const uint32_t before = n[a].prev, after = n[b].next;
            n[a].next = (Link<N>)b;
            n[b].prev = (Link<N>)a;
            const Area ta = turn(n[before], n[a], n[b]), tb = turn(n[a], n[b], n[after]);
            blockers.refresh(a, ta);
            blockers.refresh(b, tb);
            // The strip goes on with an ear at a or b, or ends with this triangle. p is the next ear, q the other one.
            const bool atA = count >= 3 && ear(before, a, b, ta), more = atA || (count >= 3 && ear(a, b, after, tb));
            uint32_t p = atA ? a : b, q = atA ? b : a;
            if constexpr (List) {
                writeTriangle(o, indexOf<N>(v), indexOf<N>(p), indexOf<N>(q), atA);
            } else {
                o[0] = indexOf<N>(v);
                o[1] = indexOf<N>(p);
                o[2] = indexOf<N>(q);
            }
            o += 3;
            if (!more) {
                if constexpr (!List)
                    endStrip((uint32_t)(o - first), false);
                v = after;
                if (count < 3)
                    return leave(true);
            } else {
                // The strip grows across the edge p - q, with ears before a and after b in turn: cuts p and tries q
                // next. Only the links pointing away from this edge are needed until the strip ends. The new end z is a
                // neighbor of the next ear, so its blocker status cannot affect that test.
                bool side = atA;
                auto step = [&](auto which) EARSTRIP_INLINE_LAMBDA {
                    constexpr bool Before = decltype(which)::value;
                    const uint32_t z = Before ? n[p].prev : n[p].next;
                    if constexpr (List) {
                        writeTriangle(o, indexOf<N>(p), indexOf<N>(q), indexOf<N>(z), !Before);
                        o += 3;
                    } else {
                        *o++ = indexOf<N>(z);
                    }
                    if (--count < 3)
                        return false;
                    const uint32_t cutOff = p;
                    p = q;
                    q = z;
                    side = !Before;
                    const uint32_t i = Before ? q : n[p].prev, k = Before ? n[p].next : q;
                    const Area t = turn(n[i], n[p], n[k]);
                    blockers.refresh(p, t);
                    if (ear(i, p, k, t))
                        return true;
                    // On a crossing boundary p can have turned convex at the skipped update and reflex again now. Once
                    // convex it must stay out of the blockers.
                    blockers.refresh(p, Before ? turn(n[cutOff], n[p], n[k]) : turn(n[i], n[p], n[cutOff]));
                    return false;
                };
                if (!atA || step(std::true_type()))
                    while (step(std::false_type()) && step(std::true_type())) {
                    }
                // v, a, b runs clockwise when the strip went on at a first
                if constexpr (!List)
                    endStrip((uint32_t)(o - first), atA);
                if (count < 3)
                    return leave(true);
                // p - q is an edge of the boundary now
                (side ? n[p].next : n[p].prev) = (Link<N>)q;
                (side ? n[q].prev : n[q].next) = (Link<N>)p;
                blockers.refresh(q, turn(n[n[q].prev], n[q], n[n[q].next]));
                v = q;
            }
            if (blockers.fitsRegisters())
                return leave(false);
        }
    }

    // No ear is left: cuts the convex corner with the fewest blockers in its triangle (the smallest one on a tie),
    // or the corner at v when none is convex, and continues after it.
    EARSTRIP_RARE void forcedCut(Cut &cut)
    {
        Node *n = nodes<Node>();
        uint32_t best = cut.v, bestHits = None, w = cut.v;
        double bestArea = 0;
        for (uint32_t i = 0; i < cut.count; ++i, w = n[w].next) {
            const Node &b = n[w], &a = n[b.prev], &c = n[b.next];
            const double area = turn(a, b, c);
            if (area <= 0)
                continue;
            const uint32_t hits = blockersInside(a, b, c, b.prev, b.next);
            if (hits < bestHits || (hits == bestHits && area < bestArea)) {
                best = w;
                bestHits = hits;
                bestArea = area;
            }
        }
        const uint32_t a = n[best].prev, b = n[best].next;
        n[a].next = b;
        n[b].prev = a;
        Listed<Node> blockers(this);
        blockers.refresh(a, turn(n[n[a].prev], n[a], n[b]));
        blockers.refresh(b, turn(n[a], n[b], n[n[b].next]));
        blockers.leave();
        // With no convex corner left, the forced cut at v can run clockwise.
        const bool clockwise = triangleTurn(n[best], n[b], n[a]) < 0;
        if (_strips.data() + _strips.size() - cut.out < 3)
            cut.out = moreRoom(cut.out, 3);
        *cut.out++ = indexOf<Node>(best);
        *cut.out++ = indexOf<Node>(clockwise ? a : b);
        *cut.out++ = indexOf<Node>(clockwise ? b : a);
        endStrip((uint32_t)(cut.out - _strips.data()), false);
        _forced = true;
        cut.v = b;
        cut.count--;
    }
};

// Triangulates a polygon (a container of rings of points, outer ring first) into a triangle list.
template <class Index = uint32_t, class Polygon> std::vector<Index> triangulate(const Polygon &polygon)
{
    Triangulator<Index> t;
    t.run(polygon);
    std::vector<Index> out;
    t.triangles(out);
    return out;
}

} // namespace earstrip
