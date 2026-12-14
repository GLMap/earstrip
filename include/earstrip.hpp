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
#    define EARSTRIP_RARE
#else
#    define EARSTRIP_INLINE inline __attribute__((always_inline))
// Code few polygons reach: with EARSTRIP_SMALL_CONSTRAINED kept out of line and optimized for size
#    if defined(EARSTRIP_SMALL_CONSTRAINED)
#        define EARSTRIP_RARE __attribute__((noinline, minsize))
#    else
#        define EARSTRIP_RARE
#    endif
#endif

// Ear tests use pairs of doubles with SSE2, NEON or WebAssembly SIMD (-msimd128). Native builds
// with vector extensions can filter four grid points at once. EARSTRIP_NO_SIMD keeps the scalar loop.
#if !defined(EARSTRIP_NO_SIMD)
#    if defined(__x86_64__) || defined(_M_X64)
#        include <emmintrin.h>
#        define EARSTRIP_SIMD 1
#    elif defined(__aarch64__) || defined(_M_ARM64)
#        include <arm_neon.h>
#        define EARSTRIP_SIMD 1
#    elif defined(__wasm_simd128__)
#        include <wasm_simd128.h>
#        define EARSTRIP_SIMD 1
#    endif
#endif

#if defined(EARSTRIP_SIMD) && !defined(__wasm_simd128__) && (defined(__clang__) || (defined(__GNUC__) && __GNUC__ >= 9))
#    define EARSTRIP_GRID 1
#endif

namespace earstrip {

// How a polygon was covered.
enum class Status {
    Exact,        // the triangles cover the polygon exactly
    HolesLeftOut, // a hole could not be joined to the boundary (it lies outside or crosses it) and is left out
    Approximate,  // the boundary ran out of ears (the polygon is not simple); the rest was cut by forced cuts
    Refused,      // as Approximate, with forced cuts switched off: the strips cover only what the ears did
    Constrained,  // covered by the constrained triangulation: the rings cross, a hole could not be joined or there are
                  // more than 128 rings; what lies inside ring 0 by non-zero winding and outside every hole
};

// Coordinates of a point: members x and y, or std::get<0> and std::get<1> (std::array, std::pair, std::tuple).
// Specialize for other point types.
template <class P, class = void> struct point_traits {
    static double x(const P &p)
    {
        using std::get;
        return (double)get<0>(p);
    }
    static double y(const P &p)
    {
        using std::get;
        return (double)get<1>(p);
    }
};

template <class P> struct point_traits<P, std::void_t<decltype(std::declval<const P &>().x), decltype(std::declval<const P &>().y)>> {
    static double x(const P &p) { return (double)p.x; }
    static double y(const P &p) { return (double)p.y; }
};

namespace detail {

inline uint32_t bitWidth(uint32_t v)
{
    uint32_t w = 0;
    while (v) {
        v >>= 1;
        w++;
    }
    return w;
}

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

#if defined(EARSTRIP_SIMD)
// A pair of doubles and a pair of 64-bit masks. minOf(a, b) is std::min(a, b) also when one of them is not a number.
#    if defined(__x86_64__) || defined(_M_X64)
using F2 = __m128d;
using B2 = __m128i;
EARSTRIP_INLINE F2 load(const double *p) { return _mm_loadu_pd(p); }
EARSTRIP_INLINE F2 splat(double v) { return _mm_set1_pd(v); }
EARSTRIP_INLINE F2 sub(F2 a, F2 b) { return _mm_sub_pd(a, b); }
EARSTRIP_INLINE F2 mul(F2 a, F2 b) { return _mm_mul_pd(a, b); }
EARSTRIP_INLINE F2 minOf(F2 a, F2 b) { return _mm_min_pd(b, a); }
EARSTRIP_INLINE B2 notNegative(F2 a) { return _mm_castpd_si128(_mm_cmpge_pd(a, _mm_setzero_pd())); }
EARSTRIP_INLINE B2 noBits() { return _mm_setzero_si128(); }
EARSTRIP_INLINE B2 firstBits() { return _mm_set_epi64x(2, 1); }
EARSTRIP_INLINE B2 nextBits(B2 a) { return _mm_slli_epi64(a, 2); }
EARSTRIP_INLINE B2 both(B2 a, B2 b) { return _mm_and_si128(a, b); }
EARSTRIP_INLINE B2 either(B2 a, B2 b) { return _mm_or_si128(a, b); }
EARSTRIP_INLINE uint64_t fold(B2 a) { return (uint64_t)_mm_cvtsi128_si64(a) | (uint64_t)_mm_cvtsi128_si64(_mm_unpackhi_epi64(a, a)); }
#    elif defined(__aarch64__) || defined(_M_ARM64)
using F2 = float64x2_t;
using B2 = uint64x2_t;
EARSTRIP_INLINE F2 load(const double *p) { return vld1q_f64(p); }
EARSTRIP_INLINE F2 splat(double v) { return vdupq_n_f64(v); }
EARSTRIP_INLINE F2 sub(F2 a, F2 b) { return vsubq_f64(a, b); }
EARSTRIP_INLINE F2 mul(F2 a, F2 b) { return vmulq_f64(a, b); }
EARSTRIP_INLINE F2 minOf(F2 a, F2 b) { return vbslq_f64(vcltq_f64(b, a), b, a); }
EARSTRIP_INLINE B2 notNegative(F2 a) { return vcgezq_f64(a); }
EARSTRIP_INLINE B2 noBits() { return vdupq_n_u64(0); }
EARSTRIP_INLINE B2 firstBits() { return vcombine_u64(vcreate_u64(1), vcreate_u64(2)); }
EARSTRIP_INLINE B2 nextBits(B2 a) { return vshlq_n_u64(a, 2); }
EARSTRIP_INLINE B2 both(B2 a, B2 b) { return vandq_u64(a, b); }
EARSTRIP_INLINE B2 either(B2 a, B2 b) { return vorrq_u64(a, b); }
EARSTRIP_INLINE uint64_t fold(B2 a) { return vgetq_lane_u64(a, 0) | vgetq_lane_u64(a, 1); }
#    else
using F2 = v128_t;
using B2 = v128_t;
EARSTRIP_INLINE F2 load(const double *p) { return wasm_v128_load(p); }
EARSTRIP_INLINE F2 splat(double v) { return wasm_f64x2_splat(v); }
EARSTRIP_INLINE F2 sub(F2 a, F2 b) { return wasm_f64x2_sub(a, b); }
EARSTRIP_INLINE F2 mul(F2 a, F2 b) { return wasm_f64x2_mul(a, b); }
EARSTRIP_INLINE F2 minOf(F2 a, F2 b) { return wasm_f64x2_pmin(a, b); }
EARSTRIP_INLINE B2 notNegative(F2 a) { return wasm_f64x2_ge(a, wasm_f64x2_splat(0)); }
EARSTRIP_INLINE B2 noBits() { return wasm_i64x2_splat(0); }
EARSTRIP_INLINE B2 firstBits() { return wasm_i64x2_make(1, 2); }
EARSTRIP_INLINE B2 nextBits(B2 a) { return wasm_i64x2_shl(a, 2); }
EARSTRIP_INLINE B2 both(B2 a, B2 b) { return wasm_v128_and(a, b); }
EARSTRIP_INLINE B2 either(B2 a, B2 b) { return wasm_v128_or(a, b); }
EARSTRIP_INLINE uint64_t fold(B2 a) { return (uint64_t)wasm_i64x2_extract_lane(a, 0) | (uint64_t)wasm_i64x2_extract_lane(a, 1); }
#    endif
#endif

// Rings of a polygon given as a container of containers of points.
template <class Polygon> struct NestedRings {
    const Polygon &polygon;
    size_t count() const { return polygon.size(); }
    size_t size(size_t r) const { return polygon[r].size(); }
    double x(size_t r, size_t i) const
    {
        using P = std::decay_t<decltype(polygon[r][i])>;
        return point_traits<P>::x(polygon[r][i]);
    }
    double y(size_t r, size_t i) const
    {
        using P = std::decay_t<decltype(polygon[r][i])>;
        return point_traits<P>::y(polygon[r][i]);
    }
};

// Rings of a polygon given as flat coordinates and the vertex index where each hole starts.
template <class T, class H> struct FlatRings {
    const T *coords;
    size_t vertices, dim;
    const H *holes;
    size_t holeCount;
    size_t start(size_t r) const { return r == 0 ? 0 : (size_t)holes[r - 1]; }
    size_t end(size_t r) const { return r < holeCount ? (size_t)holes[r] : vertices; }
    size_t count() const { return vertices ? holeCount + 1 : 0; }
    size_t size(size_t r) const { return end(r) > start(r) ? end(r) - start(r) : 0; }
    double x(size_t r, size_t i) const { return (double)coords[(start(r) + i) * dim]; }
    double y(size_t r, size_t i) const { return (double)coords[(start(r) + i) * dim + 1]; }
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
// point next to them, which becomes an added point. Kept: what lies inside ring 0 (non-zero winding) and outside every
// hole. Integer input of 32 bits is used as it is; other input is rounded to a 2^30 grid over its bounding box.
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
        uint64_t key; // low vertex << 32 | high vertex
        Wind wind;    // from low to high
    };

    struct Pending {
        uint32_t a, b;
        Wind wind;
    };

    struct SortItem {
        int32_t x, y; // signed 32-bit input or the 30-bit grid, widened when making vertices
        uint32_t index;
    };

    enum class WalkEnd : uint8_t { Target, Vertex, Crossing, Failed };
    enum class Location : uint8_t { Vertex, Edge, Triangle, Outside };
    enum : uint8_t { Unseen = 0, Open, Outside, Used };

    struct Point {
        double x, y;
    };

    // Each input point becomes a sort key, then contributes at most one segment.
    // The three passes use trivial types and finish reading a member before replacing it.
    union Item {
        Point input;
        SortItem vertex;
        Segment edge;
    };

    // INT8_MIN in outer marks a full-width entry at the same slot. Allocate it
    // by page so a single high winding doesn't need a second array for the whole mesh.
    struct SmallWind {
        int8_t outer, holes;
    };
    static constexpr uint32_t WindPage = 128;

    std::vector<Item> _items;
    std::vector<Point> _input; // original coordinates only when comparing two covers
    std::vector<uint32_t> _ringEnds;
    std::vector<Vertex> _vertices;     // distinct input points in sweep order, then added points
    std::vector<Index> _outIndex;      // index of each vertex in the result
    std::vector<uint32_t> _vertexEdge; // a half-edge leaving each vertex
    // Slots 4*t .. 4*t+2 are the directed edges of triangle t, with t on their left.
    // Slot 4*t+3 stores hull links during the sweep, then the fill stack link,
    // state and winding of t in _org, _twin and _wind respectively.
    std::vector<uint32_t> _org, _twin;
    std::vector<SmallWind> _wind;
    std::vector<std::vector<Wind>> _overflow;
    std::vector<Pending> _pending;
    std::vector<std::pair<uint32_t, uint32_t>> _crossed;
    std::vector<uint32_t> _stack;
    std::vector<uint32_t> _chain;
    std::vector<uint32_t> _run; // vertices a strip gets in front, in that order
    std::vector<Index> _strips;
    std::vector<uint32_t> _stripEnds;
    std::vector<uint8_t> _stripCW; // first triangle of the strip runs clockwise
    uint32_t _pointCount = 0; // input points
    uint32_t _inputVertices = 0;
    uint32_t _vertexCount = 0;
    uint32_t _triangleCount = 0;
    uint32_t _extraCount = 0;
    uint64_t _work = 0, _workLimit = 0;
    double _originX = 0, _originY = 0, _scale = 1;
    bool _wide = false;        // coordinate differences may exceed 32 bits
    bool _exactCircle = false; // in-circle fits 64 bits
    bool _smallArea = false;   // ring areas fit 64 bits
    bool _integral = false;    // every coordinate is an integer of 32 bits: no rounding to the grid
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
    // Copies the rings. False if a vertex or half-edge index could overflow.
    template <class Rings> bool load(const Rings &rings, bool compare)
    {
        const uint32_t ringCount = (uint32_t)rings.count();
        uint64_t total = 0;
        for (uint32_t r = 0; r < ringCount; ++r)
            total += rings.size(r);
        _pointCount = 0;
        _ringEnds.clear();
        if (total > MaxPoints)
            return false;
        if (_items.size() < total)
            _items.resize(total);
        if (compare)
            _input.resize(total);
        _ringEnds.resize(ringCount);
        uint32_t used = 0;
        _integral = true;
        for (uint32_t r = 0; r < ringCount; ++r) {
            const uint32_t size = (uint32_t)rings.size(r);
            for (uint32_t i = 0; i < size; ++i) {
                const double x = rings.x(r, i), y = rings.y(r, i);
                _integral = _integral && integer(x) && integer(y);
                _items[used].input = {x, y};
                if (compare)
                    _input[used] = {x, y};
                used++;
            }
            _ringEnds[r] = used;
        }
        _pointCount = used;
        return true;
    }

    // Triangulates the loaded rings; false when a limit was hit.
    EARSTRIP_RARE bool build()
    {
        _extraCount = 0;
        _vertexCount = _inputVertices = 0;
        _triangleCount = 0;
        _failed = false;
        if (_pointCount < 3)
            return true;
        sortVertices(toGrid());
        const uint32_t segments = _vertexCount >= 3 ? collectSegments() : 0;
        if (!segments || !sweep())
            return true;
        _work = 0;
        _workLimit = 16 * ((uint64_t)segments + _vertexCount) + (1 << 16);
        _pending.clear();
        for (uint32_t i = 0; i < segments; ++i) {
            const Segment &s = _items[i].edge;
            insertSegment({(uint32_t)(s.key >> 32), (uint32_t)s.key, s.wind});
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

    // Only emit strips after the caller has accepted any added vertices.
    void makeStrips()
    {
        _strips.clear();
        _stripEnds.clear();
        _stripCW.clear();
        if (_triangleCount)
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
    uint32_t extraCount() const { return _extraCount; }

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
    static bool integer(double v) { return v == std::floor(v) && v >= -2147483648.0 && v <= 2147483647.0; }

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
        const Vertex v = _vertices[_inputVertices + k];
        if (_integral)
            return {(double)v.x, (double)v.y};
        return {_originX + (double)v.x / _scale, _originY + (double)v.y / _scale};
    }

    // ---------- input ----------

    struct GridBounds {
        int64_t minX, minY, span;
    };

    // Integer coordinates of the input points and the exactness modes of the predicates.
    GridBounds toGrid()
    {
        const uint32_t n = _pointCount;
        Item *items = _items.data();
        if (!_integral) {
            double minX = items[0].input.x, minY = items[0].input.y, maxX = minX, maxY = minY;
            for (uint32_t i = 1; i < n; ++i) {
                minX = std::min(minX, items[i].input.x);
                maxX = std::max(maxX, items[i].input.x);
                minY = std::min(minY, items[i].input.y);
                maxY = std::max(maxY, items[i].input.y);
            }
            const double span = std::max(maxX - minX, maxY - minY);
            _scale = span > 0 && std::isfinite(span) ? GridSize / span : 1;
            _originX = minX;
            _originY = minY;
            auto grid = [](double v) { return std::isfinite(v) ? (int32_t)std::llround(std::clamp(v, 0.0, GridSize)) : 0; };
            for (uint32_t i = 0; i < n; ++i) {
                const Point p = items[i].input;
                items[i].vertex = {grid((p.x - minX) * _scale), grid((p.y - minY) * _scale), i};
            }
            _wide = false;
            _exactCircle = false;
            _smallArea = false;
            return {0, 0, (int64_t)GridSize};
        } else {
            int64_t minX = (int64_t)items[0].input.x, minY = (int64_t)items[0].input.y, maxX = minX, maxY = minY;
            for (uint32_t i = 0; i < n; ++i) {
                const int64_t x = (int64_t)items[i].input.x, y = (int64_t)items[i].input.y;
                items[i].vertex = {(int32_t)x, (int32_t)y, i};
                minX = std::min(minX, x);
                maxX = std::max(maxX, x);
                minY = std::min(minY, y);
                maxY = std::max(maxY, y);
            }
            const int64_t span = std::max(maxX - minX, maxY - minY);
            _wide = span > INT32_MAX;
            _exactCircle = span <= SmallSpan;
            _smallArea = span < (1 << 23);
            return {minX, minY, span};
        }
    }

    // Before the sweep _twin holds counters, _org and _vertexEdge hold permutations.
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

        uint32_t *ends = _twin.data();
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
        uint32_t *temp = _org.data(), *order = _vertexEdge.data();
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
    void sortVertices(GridBounds bounds)
    {
        const uint32_t n = _pointCount;
        Item *items = _items.data();
        reserveVertices(n);
        auto less = [](const Item &a, const Item &b) {
            const SortItem &p = a.vertex, &q = b.vertex;
            return p.x != q.x ? p.x < q.x : p.y != q.y ? p.y < q.y : p.index < q.index;
        };
        sortPairs(items, n, bounds.span + 1, [&](const Item &v) { return v.vertex.x - bounds.minX; }, [&](const Item &v) { return v.vertex.y - bounds.minY; }, less);
        // This map is consumed before the segment sort reuses _org.
        uint32_t *vertexOf = _org.data();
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

    // Grows the vertex arrays to count vertices and the half-edges to 2 * count triangles.
    void reserveVertices(uint32_t count)
    {
        if (_vertices.size() < count) {
            const size_t size = std::max<size_t>({count, 2 * _vertices.size(), 16});
            _vertices.resize(size);
            _outIndex.resize(size);
            _vertexEdge.resize(size);
        }
        if (_org.size() < 8 * (size_t)count) {
            const size_t size = std::max<size_t>(8 * (size_t)count, 2 * _org.size());
            _org.resize(size);
            _twin.resize(size);
            _wind.resize(size);
        }
    }

    // Ring edges as segments between vertices with their net winding: ring 0 turned counterclockwise, holes clockwise,
    // a flat ring as given. Returns the number of segments left after merging equal ones.
    uint32_t collectSegments()
    {
        Item *items = _items.data();
        uint32_t n = 0;
        const uint32_t *vertexOf = _org.data();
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
                    const int32_t s = a < b ? sign : -sign;
                    const uint64_t key = a < b ? (uint64_t)a << 32 | b : (uint64_t)b << 32 | a;
                    items[n++].edge = {key, r == 0 ? Wind{s, 0} : Wind{0, s}};
                }
            }
            begin = end;
        }
        sortPairs(items, n, _vertexCount, [](const Item &v) { return v.edge.key >> 32; }, [](const Item &v) { return (uint32_t)v.edge.key; },
                  [](const Item &a, const Item &b) { return a.edge.key < b.edge.key; });
        uint32_t kept = 0;
        for (uint32_t i = 0; i < n;) {
            Segment merged = items[i].edge;
            uint32_t j = i + 1;
            for (; j < n && items[j].edge.key == merged.key; ++j)
                merged.wind = merged.wind + items[j].edge.wind;
            if (significant(merged.wind))
                items[kept++].edge = merged;
            i = j;
        }
        return kept;
    }

    // Sign of the area of the ring of input points [begin, end) on the vertices. Exact.
    int ringAreaSign(const uint32_t *vertexOf, uint32_t begin, uint32_t end) const
    {
        const Vertex o = _vertices[vertexOf[begin]];
        if (_smallArea) {
            int64_t area = 0;
            for (uint32_t i = begin; i < end; ++i) {
                const Vertex p = _vertices[vertexOf[i]], q = _vertices[vertexOf[i + 1 < end ? i + 1 : begin]];
                area += (p.x - o.x) * (q.y - o.y) - (q.x - o.x) * (p.y - o.y);
            }
            return (area > 0) - (area < 0);
        }
        Int128 area;
        for (uint32_t i = begin; i < end; ++i) {
            const Vertex p = _vertices[vertexOf[i]], q = _vertices[vertexOf[i + 1 < end ? i + 1 : begin]];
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

    int orient(uint32_t a, uint32_t b, uint32_t c) const { return orient(_vertices[a], _vertices[b], _vertices[c]); }

    // True when d lies inside the circle through the counterclockwise triangle a, b, c; inexact results count as outside.
    EARSTRIP_INLINE bool inCircle(uint32_t ia, uint32_t ib, uint32_t ic, uint32_t id) const
    {
        const Vertex a = _vertices[ia], b = _vertices[ib], c = _vertices[ic], d = _vertices[id];
        if (_exactCircle) {
            // Use the inserted vertex c as the origin so the coefficients of d can be computed before its coordinates arrive.
            const int64_t ax = a.x - c.x, ay = a.y - c.y, bx = b.x - c.x, by = b.y - c.y;
            const int64_t dx = d.x - c.x, dy = d.y - c.y;
            const int64_t al = ax * ax + ay * ay, bl = bx * bx + by * by, dl = dx * dx + dy * dy;
            return (al * by - bl * ay) * dx + (bl * ax - al * bx) * dy + (ay * bx - ax * by) * dl > 0;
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
        const Vertex a = _vertices[ia], b = _vertices[ib], c = _vertices[ic], d = _vertices[id];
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

    // The mesh reserves two triangles per vertex, hence two spare origin slots
    // per vertex even when the hull contains more vertices than there are triangles.
    uint32_t &hullNext(uint32_t v) { return _org[spare(2 * v)]; }
    uint32_t &hullPrev(uint32_t v) { return _org[spare(2 * v + 1)]; }
    uint32_t &hullEdge(uint32_t v) { return _twin[spare(v)]; }

    EARSTRIP_INLINE Wind wind(uint32_t e) const
    {
        const SmallWind v = _wind[e];
        return v.outer == INT8_MIN ? _overflow[e / WindPage][e % WindPage] : Wind{v.outer, v.holes};
    }

    EARSTRIP_INLINE void setWind(uint32_t e, Wind w)
    {
        if (w.outer >= -INT8_MAX && w.outer <= INT8_MAX && w.holes >= -INT8_MAX && w.holes <= INT8_MAX)
            _wind[e] = {(int8_t)w.outer, (int8_t)w.holes};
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
        _wind[e] = {INT8_MIN, 0};
    }

    // The overflow marker is nonzero, so testing for a constraint needs no lookup.
    bool constrainedEdge(uint32_t e) const { return _wind[e].outer != 0 || _wind[e].holes != 0; }

    uint32_t newTriangle(uint32_t a, uint32_t b, uint32_t c)
    {
        const uint32_t e = 4 * _triangleCount++;
        _org[e] = a;
        _org[e + 1] = b;
        _org[e + 2] = c;
        _twin[e] = _twin[e + 1] = _twin[e + 2] = None;
        _wind[e] = _wind[e + 1] = _wind[e + 2] = SmallWind{0, 0};
        return e;
    }

    void link(uint32_t e, uint32_t f)
    {
        _twin[e] = f;
        if (f != None)
            _twin[f] = e;
    }

    void addWind(uint32_t e, uint32_t from, Wind w)
    {
        if (_org[e] != from)
            w = -w;
        w = wind(e) + w;
        setWind(e, w);
        if (_twin[e] != None)
            setWind(_twin[e], -w);
    }

    // Calls f with the half-edges leaving v until it returns true; returns that half-edge or None.
    template <class F> uint32_t findOut(uint32_t v, F &&f) const
    {
        const uint32_t e0 = _vertexEdge[v];
        uint32_t e = e0;
        while (true) {
            if (f(e))
                return e;
            const uint32_t t = _twin[prevEdge(e)];
            if (t == None)
                break;
            if (t == e0)
                return None;
            e = t;
        }
        // on the boundary: the other way round
        e = e0;
        while (_twin[e] != None) {
            e = nextEdge(_twin[e]);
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
            if (_org[nextEdge(e)] == b) {
                rv = e;
                return true;
            }
            if (_org[prevEdge(e)] == b) {
                rv = _twin[prevEdge(e)] != None ? _twin[prevEdge(e)] : prevEdge(e);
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
        while (_twin[e] != None) {
            e = nextEdge(_twin[e]);
            if (e == e0)
                return None;
        }
        return e;
    }

    // Boundary half-edges after and before boundary half-edge e.
    uint32_t nextBoundary(uint32_t e) const
    {
        uint32_t g = nextEdge(e);
        while (_twin[g] != None)
            g = nextEdge(_twin[g]);
        return g;
    }

    uint32_t prevBoundary(uint32_t e) const
    {
        uint32_t g = prevEdge(e);
        while (_twin[g] != None)
            g = prevEdge(_twin[g]);
        return g;
    }

    // Replaces the diagonal e of a convex quad by the other one. With e = a -> b, c its apex and d the apex of its twin,
    // e's triangle becomes a, d, c and the twin's becomes b, c, d; the edges c -> a and d -> b stay in place.
    template <bool Sweep = false> EARSTRIP_INLINE void flip(uint32_t e)
    {
        const uint32_t f = _twin[e];
        const uint32_t e1 = nextEdge(e), e2 = prevEdge(e), f1 = nextEdge(f), f2 = prevEdge(f);
        const uint32_t a = _org[e], b = _org[f], c = _org[e2], d = _org[f2];
        const uint32_t te = _twin[e1], tf = _twin[f1];
        _org[e1] = d;
        _org[f1] = c;
        link(e, tf);
        link(f, te);
        link(e1, f1);
        // All winding numbers stay zero until the first segment is inserted.
        if constexpr (!Sweep) {
            setWind(e, wind(f1));
            setWind(f, wind(e1));
            _wind[e1] = _wind[f1] = SmallWind{0, 0};
        } else {
            if (tf == None)
                hullEdge(a) = e;
            if (te == None)
                hullEdge(b) = f;
        }
        _vertexEdge[a] = e;
        _vertexEdge[b] = f;
        _vertexEdge[c] = e2;
        _vertexEdge[d] = f2;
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
                const uint32_t f = _twin[e];
                if (f == None || (!Sweep && constrainedEdge(e)) || !inCircle(_org[e], _org[f], apex, _org[prevEdge(f)]))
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
            const uint32_t e = left ? newTriangle(i, i + 1, k) : newTriangle(i + 1, i, k);
            if (i > 0)
                link(left ? e + 2 : e + 1, left ? e - 3 : e - 2);
            _vertexEdge[i] = left ? e : e + 1;
        }
        const uint32_t last = 4 * (k - 2);
        if (left) {
            for (uint32_t i = 0; i + 1 < k; ++i)
                setHull(i, i + 1, 4 * i);
            setHull(k - 1, k, last + 1);
            setHull(k, 0, 2);
            _vertexEdge[k - 1] = last + 1;
            _vertexEdge[k] = 2;
        } else {
            for (uint32_t i = 0; i + 1 < k; ++i)
                setHull(i + 1, i, 4 * i);
            setHull(0, k, 1);
            setHull(k, k - 1, last + 2);
            _vertexEdge[k - 1] = last;
            _vertexEdge[k] = last + 2;
        }
        _stack.clear();
        for (uint32_t q = k + 1; q < n; ++q)
            addRight(q, q - 1);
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
            const uint32_t e = newTriangle(w, u, q);
            link(e, hullEdge(u));
            link(e + 1, prev);
            if (prev == None)
                setHull(lo, q, e + 1);
            prev = e + 2;
            _stack.push_back(e);
            u = w;
        }
        setHull(q, hi, prev);
        _vertexEdge[q] = prev;
        legalize<true>(q);
    }

    // ---------- constraints ----------

    // Makes the segment a -> b a chain of edges and adds its winding; a crossing with an edge the rule sees adds a
    // vertex at the rounded crossing point and reroutes both through it.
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
        const Vertex va = _vertices[a], vb = _vertices[b];
        uint32_t h = None;
        findOut(a, [&](uint32_t e) {
            const uint32_t x = _org[nextEdge(e)], y = _org[prevEdge(e)];
            const Vertex &vx = _vertices[x], &vy = _vertices[y];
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
            _crossed.emplace_back(_org[h], _org[nextEdge(h)]);
            const uint32_t t = _twin[h];
            if (t == None)
                return WalkEnd::Failed;
            const uint32_t z = _org[prevEdge(t)];
            if (z == b)
                return WalkEnd::Target;
            const int o = orient(va, vb, _vertices[z]);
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
        const Vertex va = _vertices[a], vb = _vertices[b];
        size_t head = 0;
        const size_t limit = 64 + 8 * _crossed.size() * _crossed.size();
        for (size_t step = 0; head < _crossed.size() && step < limit; ++step) {
            const auto [u, v] = _crossed[head++];
            const uint32_t g = findEdge(u, v);
            if (g == None || _twin[g] == None) {
                assert(false);
                continue;
            }
            const uint32_t c = _org[prevEdge(g)], d = _org[prevEdge(_twin[g])];
            if (orient(c, d, u) * orient(c, d, v) < 0) {
                flip(g);
                if (orient(va, vb, _vertices[c]) * orient(va, vb, _vertices[d]) < 0)
                    _crossed.emplace_back(c, d);
            } else {
                _crossed.emplace_back(u, v);
            }
        }
        assert(head == _crossed.size());
    }

    // Segment s crosses edge h: both go through a vertex at the rounded crossing point.
    void resolve(const Pending &s, uint32_t h)
    {
        if (++_work > _workLimit) {
            fail();
            return;
        }
        const uint32_t r = _org[h], l = _org[nextEdge(h)];
        const Wind w = wind(h);
        setWind(h, Wind{0, 0});
        if (_twin[h] != None)
            setWind(_twin[h], Wind{0, 0});
        const uint32_t x = insertPoint(crossing(s.a, s.b, r, l), r);
        if (x == None) {
            fail();
            return;
        }
        _pending.push_back({x, l, w});
        _pending.push_back({r, x, w});
        _pending.push_back({x, s.b, s.wind});
        _pending.push_back({s.a, x, s.wind});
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
        const uint32_t x = _vertexCount++;
        reserveVertices(_vertexCount);
        _vertices[x] = p;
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
            const Vertex vs = _vertices[s];
            if (vs.x == p.x && vs.y == p.y) {
                where = s;
                return Location::Vertex;
            }
            uint32_t h = None, next = None;
            bool done = false;
            Location found = Location::Vertex;
            auto onRay = [&](uint32_t v, uint32_t edge) {
                const Vertex &vv = _vertices[v];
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
                const uint32_t x = _org[nextEdge(e)], y = _org[prevEdge(e)];
                const Vertex &vx = _vertices[x], &vy = _vertices[y];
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
                    if (orient(vs, _vertices[_org[nextEdge(out)]], p) < 0) {
                        where = out;
                        return Location::Outside;
                    }
                    const uint32_t in = prevBoundary(out);
                    if (orient(_vertices[_org[in]], vs, p) < 0) {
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
                const uint32_t t = _twin[h];
                if (t == None) {
                    where = h;
                    return Location::Outside;
                }
                const uint32_t l = _org[t], r = _org[nextEdge(t)], z = _org[prevEdge(t)];
                const Vertex &vz = _vertices[z];
                const int o1 = orient(_vertices[r], vz, p), o2 = orient(vz, _vertices[l], p);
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
        const uint32_t a = _org[e0], b = _org[e1], c = _org[e2];
        const uint32_t t1 = _twin[e1], t2 = _twin[e2];
        const Wind w1 = wind(e1), w2 = wind(e2);
        const uint32_t g = newTriangle(b, c, x), k = newTriangle(c, a, x);
        _org[e2] = x;
        _twin[e1] = _twin[e2] = None;
        _wind[e1] = _wind[e2] = SmallWind{0, 0};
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
        const uint32_t h1 = nextEdge(h), h2 = prevEdge(h), f = _twin[h];
        const uint32_t a = _org[h], b = _org[h1], c = _org[h2];
        const uint32_t th1 = _twin[h1];
        const Wind wh1 = wind(h1), w = wind(h);
        // h's triangle becomes a -> x -> c, a new one x -> b -> c
        const uint32_t g = newTriangle(x, b, c);
        _org[h1] = x;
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
            _twin[h] = None;
            _twin[g] = None;
            return;
        }
        // f's triangle b -> a -> d becomes b -> x -> d, a new one x -> a -> d
        const uint32_t f1 = nextEdge(f), f2 = prevEdge(f);
        const uint32_t d = _org[f2];
        const uint32_t tf1 = _twin[f1];
        const Wind wf1 = wind(f1);
        const uint32_t k = newTriangle(x, a, d);
        _org[f1] = x;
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
        const Vertex vx = _vertices[x];
        auto sees = [&](uint32_t e) { return orient(_vertices[_org[e]], _vertices[_org[nextEdge(e)]], vx) < 0; };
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
            const uint32_t u = _org[edge], w = _org[nextEdge(edge)];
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
        const uint32_t triangles = _triangleCount;
        // The hull is no longer needed. Each queued triangle stores the previous top in its spare origin slot.
        for (uint32_t t = 0; t < triangles; ++t)
            _twin[spare(t)] = Unseen;
        uint32_t start = None;
        for (uint32_t e = 0; e < 4 * triangles; ++e) {
            if ((e & 3) != 3 && _twin[e] == None) {
                start = e;
                break;
            }
        }
        if (start == None)
            return;
        const uint32_t first = start / 4;
        const Wind initial = wind(start);
        setWind(spare(first), initial);
        _twin[spare(first)] = keep(initial) ? Open : Outside;
        uint32_t top = first;
        _org[spare(first)] = None;
        while (top != None) {
            const uint32_t t = top;
            top = _org[spare(t)];
            if (_twin[spare(t)] == Used)
                continue; // already explored while growing a strip
            explore(t, top);
            if (open(t))
                walkStrip(t, top);
        }
    }

    // A kept triangle whose winding is known and that is in no strip yet.
    bool open(uint32_t t) const { return _twin[spare(t)] == Open; }

    // Gives the unseen neighbors of t their winding and queues them.
    EARSTRIP_INLINE void explore(uint32_t t, uint32_t &top)
    {
        const Wind w = wind(spare(t));
        for (uint32_t e = 4 * t; e < 4 * t + 3; ++e) {
            const uint32_t f = _twin[e];
            if (f == None) {
                assert(sameForRule(w, wind(e)));
                continue;
            }
            const uint32_t n = f / 4;
            // Twins have opposite windings. Crossing back checks that the two
            // directions agree, including for triangles reached along another path.
            const Wind nw = w - wind(e);
            if (_twin[spare(n)] != Unseen) {
                assert(sameForRule(wind(spare(n)), nw));
                continue;
            }
            _twin[spare(n)] = keep(nw) ? Open : Outside;
            setWind(spare(n), nw);
            _org[spare(n)] = top;
            top = n;
        }
    }

    // A strip through triangle t. It leaves t forwards through one edge and backwards through the edge before it, so with
    // two open neighbors it takes the pair of edges that leads to both. Then it goes on forwards through the edge of its
    // last two vertices and backwards through the edge of its first two while the triangle behind is open.
    void walkStrip(uint32_t t, uint32_t &top)
    {
        bool on[3];
        for (uint32_t i = 0; i < 3; ++i)
            on[i] = _twin[4 * t + i] != None && open(_twin[4 * t + i] / 4);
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
        const uint32_t p = _org[exit], q = _org[nextEdge(exit)], r = _org[prevEdge(exit)];
        _twin[spare(t)] = Used;
        _run.clear();
        for (uint32_t e = prevEdge(exit), front = r;;) {
            const uint32_t f = _twin[e];
            if (f == None || !open(f / 4))
                break;
            const uint32_t n = f / 4, z = _org[prevEdge(f)];
            _twin[spare(n)] = Used;
            explore(n, top);
            _run.push_back(z);
            // the first two strip vertices are now z and front: the edge of n between them
            e = _org[nextEdge(f)] == front ? nextEdge(f) : prevEdge(f);
            front = z;
        }
        for (size_t i = _run.size(); i > 0; --i)
            put(_run[i - 1]);
        put(r);
        put(p);
        put(q);
        for (uint32_t e = exit, last = q;;) {
            const uint32_t f = _twin[e];
            if (f == None || !open(f / 4))
                break;
            const uint32_t n = f / 4, z = _org[prevEdge(f)];
            _twin[spare(n)] = Used;
            explore(n, top);
            put(z);
            // the last two strip vertices are now last and z: the edge of n between them
            e = _org[f] == last ? prevEdge(f) : nextEdge(f);
            last = z;
        }
        _stripEnds.push_back((uint32_t)_strips.size());
        // r, p, q runs counterclockwise; each vertex put in front turns the first triangle over
        _stripCW.push_back(_run.size() & 1);
    }

    void put(uint32_t v) { _strips.push_back(_outIndex[v]); }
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

    // Append the triangles from the strips, adding first to every index. The sums must fit in Index.
    template <class Alloc> void appendTriangles(std::vector<Index, Alloc> &out, Index first) const
    {
        writeTriangles(out, out.size(), first);
    }

    // Writes a triangle list instead of strips: run() then fills triangleList() (three indices per triangle, each
    // counter-clockwise, the same as triangles()) and leaves strips() empty.
    void setTriangleList(bool on) { _listMode = on; }
    const std::vector<Index> &triangleList() const { return _list; }

    // True when the last run left out a hole that could not be joined to the boundary.
    bool holesLeftOut() const { return _droppedHoles; }

    // When the boundary runs out of ears, cut the corners that do the least damage instead of giving up (default on).
    // Only used when the constrained triangulation is off or fails.
    void setForcedCuts(bool on) { _forcedCuts = on; }

    // Polygons the ears cannot finish, those with a hole the ears leave out (when that covers the rings' area better)
    // and those with more than 128 rings go to the constrained triangulation (default on): Status::Constrained.
    void setConstrained(bool on) { _constrained = on; }

    // Lets the constrained triangulation add points where rings cross (default on); off, such polygons take the ears'
    // way instead, so every index is an input vertex.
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
    static constexpr uint32_t None = UINT32_MAX;
    // Joining a hole to the boundary scans the boundary: with more rings the constrained triangulation is faster
    static constexpr uint32_t MaxEarRings = 128;
    // Sort longer blocker lists into buckets of about BlockersPerBucket along their longer axis.
    static constexpr uint32_t SmallBlockers = 32;
    // With four points per test, a linear scan stays faster up to a higher threshold.
    static constexpr uint32_t SmallGridBlockers = 80;
    static constexpr double BlockersPerBucket = 2.0;
    // Fewer blockers than this are tested one by one: two at a time pays from here on.
    static constexpr uint32_t FewBlockers = 6;
    // Largest boundary the second run splits at its crossings; larger ones go straight to forced cuts.
    static constexpr uint32_t SplitLimit = 4096;
    // A bridge looks at the boundary in blocks of this many nodes and passes over those its ray cannot meet.
    static constexpr uint32_t BlockShift = 4, BlockSize = 1u << BlockShift, BlockHoles = 4;

    struct Node {
        double x, y;
        uint32_t prev, next;
        Index index;
        uint8_t reflex; // corner is not strictly convex
        // Joining rings uses shared; classification then initializes indexed for clipping.
        union {
            uint8_t shared;  // another ring has a vertex at this position
            uint8_t indexed; // listed in the blocker index
        };
        uint16_t ring; // 0 outer, holes from 1
    };

    struct Hole {
        double x, y;
        uint32_t node; // rightmost vertex
        uint32_t first, count;
        uint16_t ring;
    };

    // Both endpoints of every edge in a block contribute to its bounds.
    struct Block {
        double minY, maxY, maxX;
        bool misses(double lo, double hi, double x) const { return hi < minY || lo > maxY || x > maxX; }
    };

    // These five arrays grow together and are rebuilt from the input on every run.
    struct Workspace {
        std::unique_ptr<std::byte[]> storage;
        size_t capacity = 0;
        Node *nodes = nullptr;
        double *x = nullptr, *y = nullptr; // blocker coordinates, scanned independently of the nodes
        uint32_t *items = nullptr;         // node of each blocker
        uint32_t *slot = nullptr;          // chain of equal positions while joining rings, then node to blocker

        // Copying a triangulator copies its results, leaving the destination's scratch space alone.
        // A move transfers the storage and its views. A moved-from workspace has no usable slots.
        Workspace() = default;
        Workspace(const Workspace &) noexcept {}
        Workspace &operator=(const Workspace &) noexcept { return *this; }
        Workspace(Workspace &&) noexcept = default;
        Workspace &operator=(Workspace &&) noexcept = default;

        size_t size() const { return storage ? capacity : 0; }

        void grow(uint64_t required)
        {
            constexpr size_t stride = sizeof(Node) + 2 * sizeof(double) + 2 * sizeof(uint32_t);
            constexpr size_t limit = std::min<size_t>(UINT32_MAX, (std::numeric_limits<size_t>::max() - 8 * sizeof(double)) / stride);
            if (required > limit) {
#if defined(__cpp_exceptions) || defined(_CPPUNWIND)
                throw std::bad_array_new_length();
#else
                std::terminate();
#endif
            }
            const size_t n = std::max((size_t)required, std::min(limit, size() + size() / 5));
            // An ear test can read three values past the last blocker. Keep the two rows
            // an even number of doubles apart and initialize all lanes the SIMD loads can see.
            const size_t row = (n + 4) & ~size_t(1);
            const size_t bytes = n * stride + 2 * (row - n) * sizeof(double);

            // Node contains both double and uint32_t. Following its array with the two
            // rows of doubles leaves both subsequent arrays naturally aligned.
            static_assert(std::is_trivially_default_constructible<Node>::value && std::is_trivially_destructible<Node>::value,
                          "Scratch nodes must have trivial construction and destruction");
            static_assert(2 * sizeof(double) % alignof(uint32_t) == 0, "Misaligned blocker indices");
            storage.reset(); // release the old block before allocating the larger one
            storage.reset(new std::byte[bytes]);
            std::byte *p = storage.get();
            nodes = ::new (p) Node[n];
            p += n * sizeof(Node);
            x = ::new (p) double[2 * row]();
            y = x + row;
            p += 2 * row * sizeof(double);
            items = ::new (p) uint32_t[2 * n];
            slot = items + n;
            capacity = n;
        }
    } _work;

    std::vector<Index> _strips;
    std::vector<uint32_t> _stripEnds;
    std::vector<uint8_t> _stripCW; // first triangle of the strip runs clockwise
    std::vector<Index> _list;      // triangle list mode output
    bool _listMode = false;
    std::vector<Hole> _holes;
    std::vector<uint8_t> _merged;   // ring is part of the boundary
    std::vector<uint32_t> _order;   // holes by decreasing rightmost x
    std::vector<uint32_t> _queue;   // merged node ranges to look for touching holes
    std::vector<uint32_t> _scratch; // touch hash during joining, walking order during splitting, blockers during indexing
    std::vector<uint32_t> _loops;   // start node and length of loops still to clip
    // A single bucket stays compact. In multiple buckets removed blockers get x = inf.
    std::vector<uint32_t> _bucketStart; // first item of each bucket
    std::vector<Block> _blocks;
    double _bucketOrigin = 0, _bucketScale = 0;
    uint32_t _buckets = 1;
    bool _axisY = false;
    bool _grid = false;        // four-lane filter is safe for the entire boundary
    uint32_t _live = 0;         // blockers still reflex
    uint32_t _built = 0;        // items in the index when it was built
    uint32_t _blockerCount = 0; // blockers found by the last classification
    bool _droppedHoles = false;
    uint32_t _outerCount = 0;
    bool _forced = false;  // a forced cut was made or the boundary untangled
    bool _careful = false; // second run of a polygon the ears could not finish
    bool _forcedCuts = true;
    bool _constrained = true;
    bool _extraAllowed = true;
    detail::Constrained<Index> _cdt;
    std::vector<double> _extra; // points the constrained triangulation added

    static double cross(double ax, double ay, double bx, double by, double cx, double cy) { return (bx - ax) * (cy - ay) - (by - ay) * (cx - ax); }
    static double cross(const Node &a, const Node &b, const Node &c) { return cross(a.x, a.y, b.x, b.y, c.x, c.y); }
    static bool samePos(const Node &a, const Node &b) { return a.x == b.x && a.y == b.y; }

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
        _list.clear();
        _extra.clear();
        resetStrips();
        if (rings.count() == 1) {
            const size_t count = rings.size(0);
            if ((count == 3 || count == 4) && emitSmall(rings, (uint32_t)count))
                return Status::Exact;
        }
        const Status s = runStrips(rings);
        if (_listMode) {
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
            return Status::Constrained;
        const Status s = runOnce(rings);
        if (_constrained && !manyRings && (s == Status::Refused || s == Status::HolesLeftOut) && cover(rings, s == Status::HolesLeftOut))
            return Status::Constrained;
        if (s != Status::Refused || !_forcedCuts)
            return s;
        _careful = true;
        resetStrips();
        runOnce(rings);
        return Status::Approximate;
    }

    // Replaces the result by the constrained triangulation; false keeps what the ears did: when it hits a limit, adds
    // points that are not allowed or, with compare, covers an area no closer to the rings' than the ears.
    template <class Rings> EARSTRIP_RARE bool cover(const Rings &rings, bool compare)
    {
        if (!_cdt.load(rings, compare) || !_cdt.build() || (!_extraAllowed && _cdt.extraCount() > 0))
            return false;
        auto swapStrips = [&] {
            std::swap(_strips, _cdt.strips());
            std::swap(_stripEnds, _cdt.stripEnds());
            std::swap(_stripCW, _cdt.stripClockwise());
        };
        // Reuse the larger buffer unless we still need the ears' result for the comparison.
        if (!compare && _strips.capacity() > _cdt.strips().capacity())
            swapStrips();
        _cdt.makeStrips();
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
        if (ringCount == 0)
            return Status::Exact;
        // Each hole can add two copies of the endpoints of its bridge.
        uint64_t required = rings.size(0) + 2ULL * (ringCount - 1);
        for (uint32_t r = 1; r < ringCount; ++r)
            required += rings.size(r);
        if (_work.size() < required) {
            _work.grow(required);
            // Give the first strips room up front. On reuse, let the actual strip counts drive growth.
            if (!_strips.capacity()) {
                const size_t capacity = (size_t)required + 2;
                _strips.reserve(capacity + capacity / 2);
                _stripEnds.reserve(capacity / 3);
                _stripCW.reserve(capacity / 3);
            }
        }

        double area;
        uint32_t rightmost;
        uint32_t count = loadRing(rings, 0, 0, 0, area, rightmost);
        if (count < 3)
            return Status::Exact;
        const uint32_t outerCount = count;
        _outerCount = count;
        _holes.clear();
        if (ringCount == 1) {
            if (count == 3) {
                // a triangle needs no tests, a flat one has nothing to cover
                if (area != 0)
                    emitConvex(3, area < 0);
                return Status::Exact;
            }
            if (count == 4 && convexQuad(_work.nodes[0], _work.nodes[1], _work.nodes[2], _work.nodes[3], area)) {
                emitConvex(4, area < 0);
                return Status::Exact;
            }
            if (classifyRing(count, area < 0)) {
                emitConvex(count, area < 0);
                return Status::Exact;
            }
#if defined(EARSTRIP_GRID)
            _grid = onGrid(count);
#endif
            return finish(_careful ? clipLoops(0, count) : clip(0, count));
        }

        linkRing(0, count, area < 0);
        setRing(0, count, 0);
        uint32_t used = count;
        uint32_t base = (uint32_t)rings.size(0);
        _holes.clear();
        for (uint32_t r = 1; r < ringCount; ++r) {
            double holeArea;
            const uint32_t holeCount = loadRing(rings, r, used, base, holeArea, rightmost);
            base += (uint32_t)rings.size(r);
            if (holeCount < 3 || holeArea == 0)
                continue;
            linkRing(used, holeCount, holeArea > 0);
            const uint16_t id = (uint16_t)(_holes.size() + 1);
            setRing(used, holeCount, id);
            _holes.push_back({_work.nodes[rightmost].x, _work.nodes[rightmost].y, rightmost, used, holeCount, id});
            used += holeCount;
        }
        findTouches(used);
        boundBlocks(used, (uint32_t)required);
        _merged.assign(_holes.size() + 1, 0);
        _merged[0] = 1;
        _order.clear();
        for (uint32_t h = 0; h < _holes.size(); ++h)
            _order.push_back(h);
        std::sort(_order.begin(), _order.end(), [this](uint32_t a, uint32_t b) {
            const Hole &ha = _holes[a], &hb = _holes[b];
            return ha.x != hb.x ? ha.x > hb.x : ha.y < hb.y;
        });
        // Rings touching the boundary join at the shared vertex; the rest get a bridge, rightmost first.
        joinTouchingRings(0, outerCount);
        for (uint32_t h : _order) {
            const Hole &hole = _holes[h];
            if (_merged[hole.ring])
                continue;
            if (!bridge(hole.node, used)) {
                _droppedHoles = true;
                continue;
            }
            _merged[hole.ring] = 1;
            joinTouchingRings(hole.first, hole.count);
        }
        const uint32_t boundary = classifyCycle(0);
#if defined(EARSTRIP_GRID)
        _grid = onGrid(used);
#endif
        return finish(_careful ? clipLoops(0, boundary) : clip(0, boundary));
    }

    Status finish(bool clipped) const
    {
        if (!clipped)
            return Status::Refused;
        if (_forced)
            return Status::Approximate;
        return _droppedHoles ? Status::HolesLeftOut : Status::Exact;
    }

    // Copies ring r into nodes from first on, skipping repeated points. Returns the kept count, the sign of the area
    // and the rightmost node. Inlining lets the outer ring skip tracking its rightmost point.
    template <class Rings> EARSTRIP_INLINE uint32_t loadRing(const Rings &rings, uint32_t r, uint32_t first, uint32_t indexBase, double &area, uint32_t &rightmost)
    {
        const uint32_t size = (uint32_t)rings.size(r);
        if (size < 3)
            return 0;
        Node *n = _work.nodes + first;
        double lastX = rings.x(r, 0), lastY = rings.y(r, 0), sum = 0, rightX = lastX;
        n[0].x = lastX;
        n[0].y = lastY;
        n[0].index = (Index)indexBase;
        // Measure y from the first point so a small ring far from the origin retains its winding.
        const double originY = lastY;
        uint32_t count = 1, right = 0;
        for (uint32_t i = 1; i < size; ++i) {
            const double x = rings.x(r, i), y = rings.y(r, i);
            if (x == lastX && y == lastY)
                continue;
            Node &node = n[count];
            node.x = x;
            node.y = y;
            node.index = (Index)(indexBase + i);
            sum += (lastX - x) * ((lastY - originY) + (y - originY));
            right = x > rightX ? count : right;
            rightX = x > rightX ? x : rightX;
            ++count;
            lastX = x;
            lastY = y;
        }
        sum += (lastX - n[0].x) * (lastY - originY);
        while (count > 1 && samePos(n[count - 1], n[0]))
            count--;
        area = count == 3 ? triangleTurn(n[0], n[1], n[2]) : sum;
        rightmost = first + (right < count ? right : 0);
        return count;
    }

    // Links nodes [first, first + count) into a cycle, backwards when reversed.
    void linkRing(uint32_t first, uint32_t count, bool reversed)
    {
        Node *n = _work.nodes;
        const uint32_t last = first + count - 1;
        if (!reversed) {
            for (uint32_t i = first; i < last; ++i) {
                n[i].next = i + 1;
                n[i + 1].prev = i;
            }
            n[last].next = first;
            n[first].prev = last;
        } else {
            for (uint32_t i = first; i < last; ++i) {
                n[i].prev = i + 1;
                n[i + 1].next = i;
            }
            n[last].prev = first;
            n[first].next = last;
        }
    }

    void setRing(uint32_t first, uint32_t count, uint16_t ring)
    {
        Node *n = _work.nodes;
        for (uint32_t i = first; i < first + count; ++i)
            n[i].ring = ring;
    }

    // Chains nodes at equal positions and flags positions that several rings share.
    void findTouches(uint32_t used)
    {
        Node *n = _work.nodes;
        const uint32_t bitCount = detail::bitWidth(used * 2 - 1);
        const uint32_t mask = (1u << bitCount) - 1;
        _scratch.assign(mask + 1, None);
        uint32_t *same = _work.slot;
        for (uint32_t i = 0; i < used; ++i) {
            Node &a = n[i];
            a.reflex = a.shared = 0; // bridges copy whole nodes before classification
            same[i] = i;
            uint64_t key = detail::bits(a.x) * 0x9E3779B97F4A7C15ull ^ detail::bits(a.y) * 0xC2B2AE3D27D4EB4Full;
            key ^= key >> 31;
            key *= 0xBF58476D1CE4E5B9ull;
            uint32_t h = (uint32_t)(key >> 40) & mask;
            while (true) {
                const uint32_t j = _scratch[h];
                if (j == None) {
                    _scratch[h] = i;
                    break;
                }
                if (samePos(n[j], a)) {
                    same[i] = same[j];
                    same[j] = i;
                    if (n[j].ring != a.ring)
                        a.shared = n[j].shared = 1;
                    break;
                }
                h = (h + 1) & mask;
            }
        }
    }

    // Joins every unmerged hole that shares a vertex with the merged nodes [first, first + count), transitively.
    void joinTouchingRings(uint32_t first, uint32_t count)
    {
        Node *n = _work.nodes;
        const uint32_t *same = _work.slot;
        _queue.clear();
        _queue.push_back(first);
        _queue.push_back(count);
        while (!_queue.empty()) {
            const uint32_t end = _queue.back() + _queue[_queue.size() - 2];
            const uint32_t begin = _queue[_queue.size() - 2];
            _queue.resize(_queue.size() - 2);
            for (uint32_t s = begin; s < end; ++s) {
                if (!n[s].shared)
                    continue;
                for (uint32_t v = same[s]; v != s; v = same[v]) {
                    const uint16_t ring = n[v].ring;
                    if (_merged[ring] || !joinTouching(_holes[ring - 1]))
                        continue;
                    _merged[ring] = 1;
                    _queue.push_back(_holes[ring - 1].first);
                    _queue.push_back(_holes[ring - 1].count);
                }
            }
        }
    }

    // Bridges scan nodes in storage order. The crossing search scans the edges in walking order.
    void boundBlocks(uint32_t used, uint32_t capacity, const uint32_t *cycle = nullptr)
    {
        const size_t blocks = (capacity >> BlockShift) + 1;
        const double inf = std::numeric_limits<double>::infinity();
        // with few holes the bounds cost more than the bridges save: blocks that hold everything
        const bool few = !cycle && _holes.size() < BlockHoles;
        _blocks.assign(blocks, few ? Block{-inf, inf, inf} : Block{inf, -inf, -inf});
        for (uint32_t i = 0; i < used && !few; ++i)
            boundEdge(cycle ? cycle[i] : i, i >> BlockShift);
    }

    // Widens the bounds of node v's block by v and the end of its edge; called whenever the edge changes.
    EARSTRIP_INLINE void boundEdge(uint32_t v) { boundEdge(v, v >> BlockShift); }
    EARSTRIP_INLINE void boundEdge(uint32_t v, uint32_t block)
    {
        const Node *n = _work.nodes;
        const Node &a = n[v], &b = n[a.next];
        Block &box = _blocks[block];
        box.minY = std::min(box.minY, std::min(a.y, b.y));
        box.maxY = std::max(box.maxY, std::max(a.y, b.y));
        box.maxX = std::max(box.maxX, std::max(a.x, b.x));
    }

    // Splices a hole into the boundary at a vertex they share; false when it touches nothing merged.
    bool joinTouching(const Hole &hole)
    {
        Node *n = _work.nodes;
        const uint32_t *same = _work.slot;
        for (uint32_t s = hole.first; s < hole.first + hole.count; ++s) {
            if (!n[s].shared)
                continue;
            const Node &hs = n[s], &hp = n[hs.prev], &hn = n[hs.next];
            for (uint32_t v = same[s]; v != s; v = same[v]) {
                const Node &bv = n[v];
                if (!_merged[bv.ring])
                    continue;
                const Node &bp = n[bv.prev], &bn = n[bv.next];
                if (!inSector(v, hp.x, hp.y, false) || !inSector(v, hn.x, hn.y, false) || !inSector(s, bp.x, bp.y, false) || !inSector(s, bn.x, bn.y, false))
                    continue;
                // v -> hole after s ... s -> boundary after v
                const uint32_t vn = bv.next, sn = hs.next;
                n[v].next = sn;
                n[sn].prev = v;
                n[s].next = vn;
                n[vn].prev = s;
                boundEdge(v);
                boundEdge(s);
                return true;
            }
        }
        return false;
    }

    // Links a single ring stored in array order, flags its corners and lists the reflex ones as blockers;
    // true when the ring is convex: every corner strictly convex and the edges turn around once.
    bool classifyRing(uint32_t count, bool reversed)
    {
        Node *n = _work.nodes;
        double *itemX = _work.x, *itemY = _work.y;
        uint32_t *itemNode = _work.items;
        uint32_t *slot = _work.slot;
        const double sign = reversed ? -1.0 : 1.0;
        uint32_t found = 0;
        double ex = n[0].x - n[count - 1].x, ey = n[0].y - n[count - 1].y;
        for (uint32_t i = 0; i < count; ++i) {
            const uint32_t prev = i == 0 ? count - 1 : i - 1, next = i + 1 == count ? 0 : i + 1;
            Node &node = n[i];
            const double fx = n[next].x - node.x, fy = n[next].y - node.y;
            const bool reflex = (ex * fy - ey * fx) * sign <= 0;
            node.reflex = node.indexed = reflex;
            node.prev = reversed ? next : prev;
            node.next = reversed ? prev : next;
            // written for every node, kept only for reflex ones
            itemX[found] = node.x;
            itemY[found] = node.y;
            itemNode[found] = i;
            slot[i] = found;
            found += reflex;
            ex = fx;
            ey = fy;
        }
        _blockerCount = found;
        return found == 0 && turnsOnce(count);
    }

    // True when the edges of the single ring turn around once: they switch their x direction twice.
    bool turnsOnce(uint32_t count) const
    {
        const Node *n = _work.nodes;
        uint32_t turns = 0;
        int firstDir = 0, lastDir = 0;
        for (uint32_t i = 0; i < count; ++i) {
            const double fx = n[i + 1 == count ? 0 : i + 1].x - n[i].x;
            const int dir = (fx > 0) - (fx < 0);
            turns += dir != 0 && lastDir != 0 && dir != lastDir;
            firstDir = firstDir ? firstDir : dir;
            lastDir = dir ? dir : lastDir;
        }
        return turns + (firstDir != lastDir) == 2;
    }

    // Flags the corners of the linked boundary and collects blockers; returns the vertex count.
    uint32_t classifyCycle(uint32_t start)
    {
        Node *n = _work.nodes;
        double *itemX = _work.x, *itemY = _work.y;
        uint32_t *itemNode = _work.items;
        uint32_t *slot = _work.slot;
        uint32_t count = 0, found = 0, v = start;
        do {
            Node &node = n[v];
            const bool reflex = cross(n[node.prev], node, n[node.next]) <= 0;
            node.reflex = node.indexed = reflex;
            itemX[found] = node.x;
            itemY[found] = node.y;
            itemNode[found] = v;
            slot[v] = found;
            found += reflex;
            count++;
            v = node.next;
        } while (v != start);
        _blockerCount = found;
        return count;
    }

    // A nearly flat triangle can lose its winding even when subtracting the coordinates.
    // Sum the six signed products as a floating-point expansion, least significant term first.
    // Each product splits into two doubles and adding a double grows the expansion by at most one.
    static double slowTurn(const Node &a, const Node &b, const Node &c)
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
    EARSTRIP_INLINE static double triangleTurn(const Node &a, const Node &b, const Node &c)
    {
        const double left = (b.x - a.x) * (c.y - a.y), right = (b.y - a.y) * (c.x - a.x);
        const double det = left - right;
        const double bound = (std::abs(left) + std::abs(right)) * (4 * std::numeric_limits<double>::epsilon());
        return std::abs(det) > bound || bound == 0 ? det : slowTurn(a, b, c);
    }

    // A triangle or a strictly convex quad needs no node buffers. In list mode write the
    // same indices as triangles() would give for the single strip, in either winding.
    template <class Rings> EARSTRIP_INLINE bool emitSmall(const Rings &rings, uint32_t count)
    {
        auto point = [&](uint32_t i) {
            Node p{};
            p.x = rings.x(0, i);
            p.y = rings.y(0, i);
            return p;
        };
        const Node a = point(0), b = point(1), c = point(2);
        if (count == 3) {
            const double area = triangleTurn(a, b, c);
            if (area == 0)
                return true;
            if (_listMode) {
                if (area < 0)
                    _list.assign({1, 0, 2});
                else
                    _list.assign({0, 1, 2});
            } else {
                _strips.assign({0, 1, 2});
                endStrip(area < 0);
            }
            return true;
        }
        const Node d = point(3);
        const double area = cross(a, b, c);
        if (!convexQuad(a, b, c, d, area))
            return false;
        if (_listMode) {
            if (area < 0)
                _list.assign({1, 0, 3, 1, 3, 2});
            else
                _list.assign({0, 1, 3, 3, 1, 2});
        } else {
            _strips.assign({0, 1, 3, 2});
            endStrip(area < 0);
        }
        return true;
    }

    // True when all four corners of a single quad turn in the given direction.
    EARSTRIP_INLINE static bool convexQuad(const Node &a, const Node &b, const Node &c, const Node &d, double area)
    {
        const double sign = area < 0 ? -1.0 : 1.0;
        return std::min(std::min(cross(d, a, b) * sign, cross(a, b, c) * sign),
                   std::min(cross(b, c, d) * sign, cross(c, d, a) * sign)) > 0;
    }

    // A convex ring is one zig-zag strip, wound the way the ring runs.
    EARSTRIP_INLINE void emitConvex(uint32_t count, bool clockwise)
    {
        const Node *n = _work.nodes;
        uint32_t lo = 1, hi = count - 1;
        put(n[0].index);
        while (lo <= hi) {
            put(n[lo++].index);
            if (lo <= hi)
                put(n[hi--].index);
        }
        endStrip(clockwise);
    }

    // Adds an index to the strip being written.
    EARSTRIP_INLINE void put(Index i) { _strips.push_back(i); }

    // Ends the strip being written; clockwise: its first triangle runs clockwise.
    EARSTRIP_INLINE void endStrip(bool clockwise)
    {
        _stripEnds.push_back((uint32_t)_strips.size());
        _stripCW.push_back(clockwise);
    }

    // True when point p lies in the sector of node t's corner.
    bool inSector(uint32_t t, double px, double py, bool strict) const
    {
        const Node *n = _work.nodes;
        const Node &v = n[t], &a = n[v.prev], &c = n[v.next];
        const double c1 = cross(a.x, a.y, v.x, v.y, px, py), c2 = cross(v.x, v.y, c.x, c.y, px, py);
        if (cross(a, v, c) > 0)
            return strict ? c1 > 0 && c2 > 0 : c1 >= 0 && c2 >= 0;
        return strict ? c1 > 0 || c2 > 0 : c1 >= 0 || c2 >= 0;
    }

    // Among the boundary nodes at target's position, the one whose sector contains p, or None.
    uint32_t pickCopy(uint32_t target, double px, double py) const
    {
        if (inSector(target, px, py, true))
            return target;
        const Node *n = _work.nodes;
        const uint32_t *same = _work.slot;
        uint32_t loose = inSector(target, px, py, false) ? target : None;
        for (uint32_t v = same[target]; v != target; v = same[v]) {
            if (!_merged[n[v].ring])
                continue;
            if (inSector(v, px, py, true))
                return v;
            if (loose == None && inSector(v, px, py, false))
                loose = v;
        }
        return loose;
    }

    // Joins the hole through its rightmost node m to the boundary (Eberly); false when no boundary vertex is visible.
    bool bridge(uint32_t m, uint32_t &used)
    {
        Node *n = _work.nodes;
        const uint8_t *merged = _merged.data();
        const double mx = n[m].x, my = n[m].y;
        const Node &hp = n[n[m].prev], &hn = n[n[m].next];
        double bestX = std::numeric_limits<double>::infinity(), rayX = bestX;
        uint32_t edge = None, onEdge = None, onRay = None;
        bool up = false;
        // the boundary is every node of a merged ring, each with its outgoing edge; a block whose edges all lie above,
        // below or left of the ray has nothing for it
        const Block *blocks = _blocks.data();
        for (uint32_t v = 0; v < used; ++v) {
            if ((v & (BlockSize - 1)) == 0 && blocks[v >> BlockShift].misses(my, my, mx)) {
                v += BlockSize - 1;
                continue;
            }
            const Node &a = n[v];
            if (!merged[a.ring])
                continue;
            const Node &b = n[a.next];
            // nearest vertex lying on the ray itself, which the crossing test passes over
            if (a.y == my && a.x > mx && a.x < rayX) {
                rayX = a.x;
                onRay = v;
            }
            bool through = false;
            if ((a.y <= my) != (b.y <= my)) {
                // computed from the lower end so that coincident bridge edges give the same x
                const Node &lo = a.y < b.y ? a : b, &hi = a.y < b.y ? b : a;
                const double x = lo.y == my ? lo.x : lo.x + (my - lo.y) * (hi.x - lo.x) / (hi.y - lo.y);
                if (x >= mx) {
                    const bool u = b.y > a.y;
                    if (x < bestX || (x == bestX && u && !up)) {
                        bestX = x;
                        edge = v;
                        up = u;
                    }
                    through = x == mx && lo.y != my;
                }
            } else if (a.y == my && b.y == my) {
                through = (a.x < mx && mx < b.x) || (b.x < mx && mx < a.x);
            }
            // m inside this edge with the hole on its inner side
            if (through && cross(a, b, hp) >= 0 && cross(a, b, hn) >= 0)
                onEdge = v;
        }

        if (onEdge != None) {
            // m lies on the edge: insert the hole into it.
            const uint32_t m2 = used++, mp = n[m].prev, edgeEnd = n[onEdge].next;
            n[m2] = n[m];
            n[onEdge].next = m;
            n[m].prev = onEdge;
            n[mp].next = m2;
            n[m2].prev = mp;
            n[m2].next = edgeEnd;
            n[edgeEnd].prev = m2;
            _work.slot[m2] = _work.slot[m];
            _work.slot[m] = m2;
            boundEdge(onEdge);
            boundEdge(mp);
            boundEdge(m2);
            return true;
        }
        if (onRay != None && rayX < bestX) {
            // The ray touches a vertex before any crossing: nothing lies between it and m.
            const uint32_t t = pickCopy(onRay, mx, my);
            if (t != None) {
                splice(t, m, used);
                return true;
            }
        }
        if (edge == None)
            return false;
        const uint32_t edgeEnd = n[edge].next;
        const Node &ea = n[edge], &eb = n[edgeEnd];
        uint32_t hit = ea.y == my && ea.x == bestX ? edge : eb.y == my && eb.x == bestX ? edgeEnd : None;
        if (hit != None) {
            // The ray hits a vertex: visible when m lies in the sector of one of its copies.
            const uint32_t t = pickCopy(hit, mx, my);
            if (t == None)
                return false;
            splice(t, m, used);
            return true;
        }
        if (!up)
            return false;
        // Visible candidate: the edge end with larger x unless a blocker in triangle m, hit point, p is closer in angle.
        const uint32_t pi = ea.x >= eb.x ? edge : edgeEnd;
        const Node &p = n[pi];
        const double ix = bestX, px = p.x, py = p.y;
        const bool above = py > my;
        const double y0 = above ? my : py, y1 = above ? py : my;
        uint32_t best = None;
        double bdx = 0, bdy = 0;
        for (uint32_t v = 0; v < used; ++v) {
            if ((v & (BlockSize - 1)) == 0 && blocks[v >> BlockShift].misses(y0, y1, mx)) {
                v += BlockSize - 1;
                continue;
            }
            const Node &r = n[v];
            const bool box = (r.x >= mx) & (r.x <= px) & (r.y >= y0) & (r.y <= y1);
            if (box && !(r.x == px && r.y == py) && merged[r.ring]) {
                const bool inside = above
                                        ? cross(mx, my, ix, my, r.x, r.y) >= 0 && cross(ix, my, px, py, r.x, r.y) >= 0 && cross(px, py, mx, my, r.x, r.y) >= 0
                                        : cross(mx, my, px, py, r.x, r.y) >= 0 && cross(px, py, ix, my, r.x, r.y) >= 0 && cross(ix, my, mx, my, r.x, r.y) >= 0;
                if (inside && cross(n[r.prev], r, n[r.next]) <= 0) {
                    const double dx = r.x - mx, dy = std::abs(r.y - my);
                    const double lhs = dy * bdx, rhs = bdy * dx;
                    if (best == None || lhs < rhs || (lhs == rhs && dx < bdx)) {
                        best = v;
                        bdx = dx;
                        bdy = dy;
                    }
                }
            }
        }
        const uint32_t target = best != None ? best : pi;
        const uint32_t t = pickCopy(target, mx, my);
        splice(t != None ? t : target, m, used);
        return true;
    }

    // Bridge between boundary node t and hole node m: t -> m ... hole ... m' -> t'.
    void splice(uint32_t t, uint32_t m, uint32_t &used)
    {
        Node *n = _work.nodes;
        const uint32_t t2 = used++, m2 = used++;
        const uint32_t tn = n[t].next, mp = n[m].prev;
        n[t2] = n[t];
        n[m2] = n[m];
        n[t].next = m;
        n[m].prev = t;
        n[mp].next = m2;
        n[m2].prev = mp;
        n[m2].next = t2;
        n[t2].prev = m2;
        n[t2].next = tn;
        n[tn].prev = t2;
        _work.slot[t2] = _work.slot[t];
        _work.slot[t] = t2;
        _work.slot[m2] = _work.slot[m];
        _work.slot[m] = m2;
        boundEdge(t);
        boundEdge(mp);
        boundEdge(m2);
        boundEdge(t2);
    }

    // Sorts the blockers into buckets along the longer axis of their bounds, so a query is one contiguous range;
    // few blockers stay in one bucket.
    void buildIndex()
    {
        const Node *n = _work.nodes;
        const uint32_t count = _blockerCount;
        double *itemX = _work.x, *itemY = _work.y;
        uint32_t *itemNode = _work.items;
        uint32_t *slot = _work.slot;
        _live = _built = count;
        _buckets = 1;
        // a short list stays as the classification wrote it
        if (count <= (_grid ? SmallGridBlockers : SmallBlockers))
            return;
        // the items are written in bucket order, so their nodes are read from a copy
        _scratch.assign(itemNode, itemNode + count);
        const uint32_t *blockers = _scratch.data();
        double minX = n[blockers[0]].x, minY = n[blockers[0]].y, maxX = minX, maxY = minY;
        for (uint32_t i = 0; i < count; ++i) {
            const uint32_t b = blockers[i];
            minX = std::min(minX, n[b].x);
            maxX = std::max(maxX, n[b].x);
            minY = std::min(minY, n[b].y);
            maxY = std::max(maxY, n[b].y);
        }
        _axisY = maxY - minY > maxX - minX;
        const double extent = _axisY ? maxY - minY : maxX - minX;
        const uint32_t buckets = (uint32_t)std::max(1.0, count / BlockersPerBucket);
        _buckets = buckets;
        _bucketOrigin = _axisY ? minY : minX;
        _bucketScale = extent > 0 ? buckets / extent : 0;
        _bucketStart.assign(buckets + 1, 0);
        uint32_t *start = _bucketStart.data();
        for (uint32_t i = 0; i < count; ++i)
            start[bucketOf(n[blockers[i]]) + 1]++;
        for (uint32_t c = 0; c < buckets; ++c)
            start[c + 1] += start[c];
        // fill from each bucket's start, then shift the starts back
        for (uint32_t k = 0; k < count; ++k) {
            const uint32_t b = blockers[k];
            const uint32_t i = start[bucketOf(n[b])]++;
            itemX[i] = n[b].x;
            itemY[i] = n[b].y;
            itemNode[i] = b;
            slot[b] = i;
        }
        for (uint32_t c = buckets; c > 0; --c)
            start[c] = start[c - 1];
        start[0] = 0;
    }

    uint32_t bucket(double u) const { return (uint32_t)std::clamp((int64_t)((u - _bucketOrigin) * _bucketScale), (int64_t)0, (int64_t)_buckets - 1); }
    uint32_t bucketOf(const Node &v) const { return bucket(_axisY ? v.y : v.x); }

#if defined(EARSTRIP_GRID)
    // Integer coordinates within ±2^23 and all their differences fit exactly into a float.
    bool onGrid(uint32_t used) const
    {
        if (_blockerCount < FewBlockers)
            return false;
        using D = double __attribute__((vector_size(16)));
        using M = int64_t __attribute__((vector_size(16)));
        M ok = {-1, -1};
        for (uint32_t i = 0; i < used; ++i) {
            const Node &v = _work.nodes[i];
            const D p = {v.x, v.y}, integers = {std::trunc(v.x), std::trunc(v.y)};
            ok &= (p <= (double)(1 << 23)) & (p >= (double)-(1 << 23)) & (integers == p);
        }
        return ok[0] && ok[1];
    }

    // Compare the two products directly. Rounding them to float can create a tie, but cannot reverse
    // their order. The double check in emptyTriangle resolves such ties and rejects corner copies.
    EARSTRIP_INLINE static uint32_t gridMask(const double *xs, const double *ys, uint32_t count, const Node &a, const Node &b, const Node &c)
    {
        using D = double __attribute__((vector_size(32)));
        using F = float __attribute__((vector_size(16)));
        using M = uint32_t __attribute__((vector_size(16)));
        auto load = [](const double *p) {
            D v;
            std::memcpy(&v, p, sizeof(v));
            return __builtin_convertvector(v, F);
        };
        auto left = [](F ax, F ay, F bx, F by, F px, F py) {
            return (bx - ax) * (py - ay) >= (by - ay) * (px - ax);
        };
        const F ax = F{} + (float)a.x, ay = F{} + (float)a.y;
        const F bx = F{} + (float)b.x, by = F{} + (float)b.y;
        const F cx = F{} + (float)c.x, cy = F{} + (float)c.y;
        M hits{}, bit = {1, 2, 4, 8};
        for (uint32_t i = 0; i < count; i += 4) {
            const F px = load(xs + i), py = load(ys + i);
            const auto ab = left(ax, ay, bx, by, px, py), bc = left(bx, by, cx, cy, px, py), ca = left(cx, cy, ax, ay, px, py);
            hits |= bit & (M)(ab & bc & ca);
            bit <<= 4;
        }
        return (hits[0] | hits[1] | hits[2] | hits[3]) & (uint32_t)((uint64_t(1) << count) - 1);
    }
#endif

    // Marks the blockers among count items, 64 at most, that lie in the closed triangle a, b, c (counter-clockwise): bit
    // k is item k. Without branches; reads one item past an odd count.
    EARSTRIP_INLINE static uint64_t insideMask(const double *xs, const double *ys, uint32_t count, const Node &a, const Node &b, const Node &c)
    {
#if defined(EARSTRIP_SIMD)
        using namespace detail;
        const F2 ax = splat(a.x), ay = splat(a.y), bx = splat(b.x), by = splat(b.y), cx = splat(c.x), cy = splat(c.y);
        const F2 abx = sub(bx, ax), aby = sub(by, ay), bcx = sub(cx, bx), bcy = sub(cy, by), cax = sub(ax, cx), cay = sub(ay, cy);
        B2 hits = noBits(), bit = firstBits();
        for (uint32_t i = 0; i < count; i += 2) {
            const F2 px = load(xs + i), py = load(ys + i);
            const F2 side = minOf(minOf(sub(mul(abx, sub(py, ay)), mul(aby, sub(px, ax))), sub(mul(bcx, sub(py, by)), mul(bcy, sub(px, bx)))),
                sub(mul(cax, sub(py, cy)), mul(cay, sub(px, cx))));
            hits = either(hits, both(notNegative(side), bit));
            bit = nextBits(bit);
        }
        // the item past an odd count is not one
        return fold(hits) & ~((uint64_t)(count & 1) << (count & 63));
#else
        const double abx = b.x - a.x, aby = b.y - a.y, bcx = c.x - b.x, bcy = c.y - b.y, cax = a.x - c.x, cay = a.y - c.y;
        uint64_t hits = 0;
        for (uint32_t i = 0; i < count; ++i) {
            const double px = xs[i], py = ys[i];
            const double side = std::min(std::min(abx * (py - a.y) - aby * (px - a.x), bcx * (py - b.y) - bcy * (px - b.x)), cax * (py - c.y) - cay * (px - c.x));
            hits |= (uint64_t)(side >= 0) << i;
        }
        return hits;
#endif
    }

    // True when no blocker in items [begin, end) lies in the closed triangle a, b, c (counter-clockwise) away from its
    // corners; the neighbors ia and ic are corners themselves. One pass marks the blockers in the triangle, a gone one
    // (x = inf) being on the outer side of an edge; the rare hits are then checked against the corners.
    EARSTRIP_INLINE bool emptyTriangle(uint32_t begin, uint32_t end, const Node &a, const Node &b, const Node &c, uint32_t ia, uint32_t ic) const
    {
        const double *xs = _work.x, *ys = _work.y;
        const uint32_t *slot = _work.slot;
        for (uint32_t base = begin; base < end; base += 32) {
            const uint32_t count = std::min(end - base, 32u);
#if defined(EARSTRIP_GRID)
            uint32_t hits = _grid ? gridMask(xs + base, ys + base, count, a, b, c) : (uint32_t)insideMask(xs + base, ys + base, count, a, b, c);
#else
            uint32_t hits = (uint32_t)insideMask(xs + base, ys + base, count, a, b, c);
#endif
            // the neighbors lie in the triangle whenever they are blockers
            const uint32_t sa = slot[ia] - base, sc = slot[ic] - base;
            hits &= ~((uint32_t)(a.indexed & (sa < 32)) << (sa & 31));
            hits &= ~((uint32_t)(c.indexed & (sc < 32)) << (sc & 31));
            while (hits) {
                const uint32_t i = base + detail::lowestBit(hits);
                hits &= hits - 1;
                const double px = xs[i], py = ys[i];
                if (cross(a.x, a.y, b.x, b.y, px, py) < 0 || cross(b.x, b.y, c.x, c.y, px, py) < 0 || cross(c.x, c.y, a.x, a.y, px, py) < 0)
                    continue;
                if ((px != a.x || py != a.y) && (px != b.x || py != b.y) && (px != c.x || py != c.y))
                    return false;
            }
        }
        return true;
    }

    // The same for the first count items, a few: the pass leaves the neighbors out by their nodes.
    EARSTRIP_INLINE bool emptyTriangleFew(uint32_t count, const Node &a, const Node &b, const Node &c, uint32_t ia, uint32_t ic) const
    {
        const double *xs = _work.x, *ys = _work.y;
        const uint32_t *nodes = _work.items;
        // A single dent is often one of the two ends of the candidate diagonal.
        if (count == 1) {
            if (nodes[0] == ia || nodes[0] == ic)
                return true;
            const Node &p = _work.nodes[nodes[0]];
            const double side = std::min(std::min(cross(a, b, p), cross(b, c, p)), cross(c, a, p));
            return !(side >= 0) || samePos(p, a) || samePos(p, b) || samePos(p, c);
        }
        const double abx = b.x - a.x, aby = b.y - a.y, bcx = c.x - b.x, bcy = c.y - b.y, cax = a.x - c.x, cay = a.y - c.y;
        uint32_t hits = 0;
        for (uint32_t i = 0; i < count; ++i) {
            const double px = xs[i], py = ys[i];
            const double side = std::min(std::min(abx * (py - a.y) - aby * (px - a.x), bcx * (py - b.y) - bcy * (px - b.x)), cax * (py - c.y) - cay * (px - c.x));
            hits |= ((uint32_t)(side >= 0) & (uint32_t)(nodes[i] != ia) & (uint32_t)(nodes[i] != ic)) << i;
        }
        while (hits) {
            const uint32_t i = detail::lowestBit(hits);
            hits &= hits - 1;
            const double px = xs[i], py = ys[i];
            if (cross(a.x, a.y, b.x, b.y, px, py) < 0 || cross(b.x, b.y, c.x, c.y, px, py) < 0 || cross(c.x, c.y, a.x, a.y, px, py) < 0)
                continue;
            if ((px != a.x || py != a.y) && (px != b.x || py != b.y) && (px != c.x || py != c.y))
                return false;
        }
        return true;
    }

    EARSTRIP_INLINE bool isEar(uint32_t v) const
    {
        const Node &b = _work.nodes[v];
        return isEar(b.prev, v, b.next);
    }

    EARSTRIP_INLINE bool isEar(uint32_t ia, uint32_t v, uint32_t ic) const
    {
        const Node *n = _work.nodes;
        const Node &b = n[v];
        if (b.reflex)
            return false;
        if (_live == 0)
            return true;
        const Node &a = n[ia], &c = n[ic];
        if (_buckets == 1)
            return _live < FewBlockers ? emptyTriangleFew(_live, a, b, c, ia, ic) : emptyTriangle(0, _live, a, b, c, ia, ic);
        const uint32_t *start = _bucketStart.data();
        const double lo = _axisY ? std::min(a.y, std::min(b.y, c.y)) : std::min(a.x, std::min(b.x, c.x));
        const double hi = _axisY ? std::max(a.y, std::max(b.y, c.y)) : std::max(a.x, std::max(b.x, c.x));
        return emptyTriangle(start[bucket(lo)], start[bucket(hi) + 1], a, b, c, ia, ic);
    }

    // Updates the corner flag of node v, dropping it from the blockers once it turns convex.
    EARSTRIP_INLINE void refreshCorner(Node &v, const Node &prev, const Node &next, uint32_t id)
    {
        const bool reflex = cross(prev, v, next) <= 0;
        if (v.indexed && !reflex)
            dropBlocker(v, id);
        v.reflex = reflex;
    }

    // Removes node id from the blocker index: swapped out of a single bucket, marked gone in several.
    void dropBlocker(Node &v, uint32_t id)
    {
        v.indexed = 0;
        const uint32_t i = _work.slot[id];
        _live--;
        if (_buckets == 1) {
            const uint32_t last = _work.items[_live];
            _work.x[i] = _work.x[_live];
            _work.y[i] = _work.y[_live];
            _work.items[i] = last;
            _work.slot[last] = i;
        } else {
            _work.x[i] = std::numeric_limits<double>::infinity();
            if (_live * 2 < _built)
                rebuildIndex();
        }
    }

    // Rebuilds the buckets from the live items once half of them are gone.
    void rebuildIndex()
    {
        uint32_t found = 0;
        double *itemX = _work.x, *itemY = _work.y;
        uint32_t *itemNode = _work.items;
        uint32_t *slot = _work.slot;
        for (uint32_t i = 0; i < _built; ++i) {
            if (itemX[i] != std::numeric_limits<double>::infinity()) {
                const uint32_t node = itemNode[i];
                itemX[found] = itemX[i];
                itemY[found] = itemY[i];
                itemNode[found] = node;
                slot[node] = found;
                found++;
            }
        }
        _blockerCount = found;
        buildIndex();
    }

    // Unlinks node v and refreshes the corners of its neighbors.
    EARSTRIP_INLINE void unlink(uint32_t v)
    {
        Node *n = _work.nodes;
        const uint32_t a = n[v].prev, c = n[v].next;
        Node &na = n[a], &nc = n[c];
        na.next = c;
        nc.prev = a;
        refreshCorner(na, n[na.prev], nc, a);
        refreshCorner(nc, na, n[nc.next], c);
    }

    // Drops repeated points and zero-area corners from the boundary through v; returns the vertex count.
    uint32_t cleanup(uint32_t &v, uint32_t count)
    {
        Node *n = _work.nodes;
        uint32_t since = 0;
        while (count >= 3 && since < count) {
            const Node &node = n[v];
            if (cross(n[node.prev], node, n[node.next]) == 0) {
                const uint32_t prev = node.prev;
                unlink(v);
                count--;
                v = prev;
                since = 0;
            } else {
                v = node.next;
                since++;
            }
        }
        if (count >= 3) {
            classifyCycle(v);
            buildIndex();
        }
        return count;
    }

    // Blockers in the closed triangle a, b, c away from its corners, counted over the whole index.
    uint32_t blockersInside(const Node &a, const Node &b, const Node &c, uint32_t ia, uint32_t ic) const
    {
        const uint32_t end = _buckets == 1 ? _live : _built;
        uint32_t hits = 0;
        for (uint32_t i = 0; i < end; ++i) {
            const double px = _work.x[i], py = _work.y[i];
            const uint32_t node = _work.items[i];
            if (node == ia || node == ic || cross(a.x, a.y, b.x, b.y, px, py) < 0 || cross(b.x, b.y, c.x, c.y, px, py) < 0 ||
                cross(c.x, c.y, a.x, a.y, px, py) < 0)
                continue;
            hits += (px != a.x || py != a.y) && (px != b.x || py != b.y) && (px != c.x || py != c.y);
        }
        return hits;
    }

    // Finds two boundary edges through v that cross properly, a -> b and c -> d in walking order. Quadratic in the
    // boundary, which is why only small boundaries are split.
    bool findCrossing(uint32_t v, uint32_t count, uint32_t &ia, uint32_t &ib, uint32_t &ic, uint32_t &id)
    {
        if (count > SplitLimit)
            return false;
        const Node *n = _work.nodes;
        _scratch.clear();
        uint32_t w = v;
        for (uint32_t i = 0; i < count; ++i, w = n[w].next)
            _scratch.push_back(w);
        _scratch.push_back(v);
        // A split changes the walking order. Rebuild the bounds for this loop before looking for its first crossing.
        if (count > BlockSize)
            boundBlocks(count, count, _scratch.data());
        for (uint32_t i = 0; i + 2 < count; ++i) {
            const Node &a = n[_scratch[i]], &b = n[_scratch[i + 1]];
            const double minX = std::min(a.x, b.x), maxX = std::max(a.x, b.x), minY = std::min(a.y, b.y), maxY = std::max(a.y, b.y);
            const uint32_t end = count - (i == 0); // skip the edge into a
            for (uint32_t j = i + 2; j < end; ++j) {
                if ((j & (BlockSize - 1)) == 0 && _blocks[j >> BlockShift].misses(minY, maxY, minX)) {
                    j += BlockSize - 1;
                    continue;
                }
                const Node &c = n[_scratch[j]], &d = n[_scratch[j + 1]];
                if (std::max(c.x, d.x) < minX || std::min(c.x, d.x) > maxX || std::max(c.y, d.y) < minY || std::min(c.y, d.y) > maxY)
                    continue;
                if (cross(a, b, c) * cross(a, b, d) < 0 && cross(c, d, a) * cross(c, d, b) < 0) {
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
        const Node *n = _work.nodes;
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
        Node *n = _work.nodes;
        double area = 0;
        uint32_t w = v;
        do {
            const Node &p = n[w], &q = n[p.next];
            area += p.x * q.y - q.x * p.y;
            w = p.next;
        } while (w != v);
        if (area < 0) {
            w = v;
            do {
                Node &p = n[w];
                std::swap(p.prev, p.next);
                w = p.prev;
            } while (w != v);
        }
        return area != 0;
    }

    // Even-odd test of point p against the rings as loaded, before any bridge or cut.
    bool insideRings(double px, double py) const
    {
        const Node *n = _work.nodes;
        bool inside = false;
        auto ring = [&](uint32_t first, uint32_t count) {
            for (uint32_t i = first, j = first + count - 1; i < first + count; j = i++) {
                const Node &a = n[j], &b = n[i];
                if ((a.y > py) != (b.y > py) && px < (b.x - a.x) * (py - a.y) / (b.y - a.y) + a.x)
                    inside = !inside;
            }
        };
        ring(0, _outerCount);
        for (const Hole &hole : _holes)
            ring(hole.first, hole.count);
        return inside;
    }

    // A point just inside the counter-clockwise loop through v, left of the middle of its longest edge.
    void pointInside(uint32_t v, double &px, double &py) const
    {
        const Node *n = _work.nodes;
        uint32_t best = v, w = v;
        double bestLen = -1;
        do {
            const Node &p = n[w], &q = n[p.next];
            const double len = (q.x - p.x) * (q.x - p.x) + (q.y - p.y) * (q.y - p.y);
            if (len > bestLen) {
                bestLen = len;
                best = w;
            }
            w = p.next;
        } while (w != v);
        const Node &p = n[best], &q = n[p.next];
        const double e = 1e-4;
        px = (p.x + q.x) / 2 - (q.y - p.y) * e;
        py = (p.y + q.y) / 2 + (q.x - p.x) * e;
    }

    // Covers the lobe a loop of two vertices u -> w stands for: the lobe runs from u to w through the crossing x, which
    // lies on the edge s0 -> s1 at ts and on t0 -> t1 at tt; of the two triangles of real vertices around it, the one with
    // the smaller extra wedge is cut.
    void lobe(uint32_t u, uint32_t w, uint32_t extraA, double wedgeA, uint32_t extraB, double wedgeB)
    {
        const Node *n = _work.nodes;
        const uint32_t third = wedgeA <= wedgeB ? extraA : extraB;
        const bool ccw = cross(n[u], n[w], n[third]) > 0;
        put(n[u].index);
        put(n[ccw ? w : third].index);
        put(n[ccw ? third : w].index);
        endStrip(false);
    }

    // Second run of a polygon the ears could not finish: the boundary is cut at every crossing into loops, a -> b
    // crossing c -> d giving a -> d ... and b ... c -> b. Each loop the rings fill (even-odd, so both lobes of a figure
    // eight and not a hole) is turned counter-clockwise and clipped on its own; a loop of two vertices becomes the
    // triangle that covers its lobe best.
    bool clipLoops(uint32_t v, uint32_t count)
    {
        Node *n = _work.nodes;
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
                // the crossing lies on a -> b at t and on c -> d at u
                const double ca = cross(n[ic], n[id], n[ia]), cb = cross(n[ic], n[id], n[ib]);
                const double cc = cross(n[ia], n[ib], n[ic]), cd = cross(n[ia], n[ib], n[id]);
                const double t = ca / (ca - cb), u = cc / (cc - cd);
                const double xx = n[ia].x + t * (n[ib].x - n[ia].x), xy = n[ia].y + t * (n[ib].y - n[ia].y);
                n[ia].next = id;
                n[id].prev = ia;
                n[ic].next = ib;
                n[ib].prev = ic;
                _forced = true;
                const uint32_t la = cycleLength(ia), lb = cycleLength(ib);
                if (la == 2 && insideLobe(ia, id, xx, xy))
                    lobe(id, ia, ic, u, ib, 1 - t);
                if (lb == 2 && insideLobe(ib, ic, xx, xy))
                    lobe(ib, ic, ia, t, id, 1 - u);
                _loops.push_back(ia);
                _loops.push_back(la);
                _loops.push_back(ib);
                _loops.push_back(lb);
                continue;
            }
            if (!orient(s))
                continue;
            double px, py;
            pointInside(s, px, py);
            if (!insideRings(px, py))
                continue;
            clip(s, classifyCycle(s));
        }
        return true;
    }

    // True when the lobe u, w and the crossing x is filled by the rings, tested at its centroid.
    bool insideLobe(uint32_t u, uint32_t w, double xx, double xy) const
    {
        const Node *n = _work.nodes;
        return insideRings((n[u].x + n[w].x + xx) / 3, (n[u].y + n[w].y + xy) / 3);
    }

    // No ear is left: cuts the convex corner with the fewest blockers in its triangle (the smallest one on a tie),
    // or the corner at v when none is convex, and continues after it.
    void forcedCut(uint32_t &v, uint32_t count)
    {
        Node *n = _work.nodes;
        uint32_t best = v, bestHits = None, w = v;
        double bestArea = 0;
        for (uint32_t i = 0; i < count; ++i, w = n[w].next) {
            const Node &b = n[w], &a = n[b.prev], &c = n[b.next];
            const double area = cross(a, b, c);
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
        unlink(best);
        // With no convex corner left, the forced cut at v can run clockwise.
        const bool clockwise = triangleTurn(n[best], n[b], n[a]) < 0;
        put(n[best].index);
        put(n[clockwise ? a : b].index);
        put(n[clockwise ? b : a].index);
        endStrip(false);
        _forced = true;
        v = b;
    }

    // Cuts ears from the boundary through v into zig-zag strips; false when no ear is left even after the cleanup and
    // forced cuts are off.
    bool clip(uint32_t v, uint32_t count)
    {
        if (count < 3)
            return true;
        buildIndex();
        Node *n = _work.nodes;
        uint32_t stall = 0;
        bool cleaned = false;
        while (count >= 3) {
            if (!isEar(v)) {
                v = n[v].next;
                if (++stall < count)
                    continue;
                if (cleaned) {
                    if (!_careful)
                        return false;
                    forcedCut(v, count);
                    count--;
                    stall = 0;
                    cleaned = false;
                    continue;
                }
                count = cleanup(v, count);
                cleaned = true;
                stall = 0;
                continue;
            }
            stall = 0;
            cleaned = false;
            const uint32_t a = n[v].prev, b = n[v].next;
            unlink(v);
            count--;
            put(n[v].index);
            bool sideA, firstA;
            if (count >= 3 && isEar(a)) {
                put(n[a].index);
                put(n[b].index);
                sideA = firstA = true;
            } else if (count >= 3 && isEar(b)) {
                put(n[b].index);
                put(n[a].index);
                sideA = firstA = false;
            } else {
                put(n[b].index);
                put(n[a].index);
                endStrip(false);
                v = n[b].next;
                continue;
            }

            // The strip grows across the edge p-q. Cut p and try q next. Only the links pointing
            // away from this edge are needed until the strip ends. The new endpoint z is a neighbor
            // of the next ear, so its blocker status cannot affect that test.
            uint32_t p = sideA ? a : b, q = sideA ? b : a;
            while (true) {
                const uint32_t z = sideA ? n[p].prev : n[p].next;
                put(n[z].index);
                if (--count < 3) {
                    endStrip(firstA);
                    return true;
                }
                const uint32_t removed = p;
                p = q;
                q = z;
                sideA = !sideA;
                const uint32_t prev = sideA ? n[p].prev : q, next = sideA ? q : n[p].next;
                refreshCorner(n[p], n[prev], n[next], p);
                if (!isEar(prev, p, next)) {
                    // On a crossing boundary p can have turned convex at the skipped update and
                    // reflex again now. Once convex it must stay out of the blocker index.
                    if (n[p].indexed && (sideA ? cross(n[prev], n[p], n[removed]) : cross(n[removed], n[p], n[next])) > 0)
                        dropBlocker(n[p], p);
                    break;
                }
            }
            if (sideA) {
                n[p].next = q;
                n[q].prev = p;
                refreshCorner(n[q], n[p], n[n[q].next], q);
            } else {
                n[p].prev = q;
                n[q].next = p;
                refreshCorner(n[q], n[n[q].prev], n[p], q);
            }
            // v, a, b runs clockwise when the strip went on at a first
            endStrip(firstA);
            v = q;
        }
        return true;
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
