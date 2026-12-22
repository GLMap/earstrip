// The WebAssembly side of the JavaScript package: one triangulator, input and output buffers in linear memory.
#include "earstrip.hpp"
#include <algorithm>
#include <cstddef>
#include <cstring>
#include <vector>

#define EXPORT(name) extern "C" __attribute__((export_name(#name)))

static earstrip::Triangulator<uint32_t> triangulator;
// Leaves the elements a resize adds uninitialized: JavaScript or the next run writes them right after it.
template <class T> struct Uninitialized : std::allocator<T> {
    template <class U> struct rebind { using other = Uninitialized<U>; };
    Uninitialized() = default;
    template <class U> Uninitialized(const Uninitialized<U> &) {}
    template <class U> void construct(U *) {}
    template <class U, class... A> void construct(U *p, A &&...a) { ::new ((void *)p) U(std::forward<A>(a)...); }
};

static std::vector<double, Uninitialized<double>> coords;
static std::vector<uint32_t> holes, starts, holeStarts, offsets;
static std::vector<uint32_t, Uninitialized<uint32_t>> output;
// Where the coordinates of a batch begin in coords
static size_t batchAt;
static earstrip::Status status;

// Where the fast path finds its buffers: coordinates, their capacity, hole starts, their capacity, output, its size;
// for runDirect() also the strip ends, their count, the strips' windings, the added points and their count.
// JavaScript reads it after every call that may move them, so that a polygon costs a single call.
static uint32_t layout[11];

static void publish()
{
    layout[0] = (uint32_t)(uintptr_t)coords.data();
    layout[1] = (uint32_t)coords.capacity();
    layout[2] = (uint32_t)(uintptr_t)holes.data();
    layout[3] = (uint32_t)holes.capacity();
    layout[4] = (uint32_t)(uintptr_t)output.data();
    layout[5] = (uint32_t)output.size();
}

EXPORT(layoutBuffer) const uint32_t *layoutBuffer()
{
    publish();
    return layout;
}

// Makes room for count coordinates and holeCount hole starts, with slack so that growing is rare.
EXPORT(grow) void grow(uint32_t count, uint32_t holeCount)
{
    if (coords.capacity() < count)
        coords.reserve(count + count / 2 + 64);
    if (holes.capacity() < holeCount)
        holes.reserve(holeCount + holeCount / 2 + 16);
    coords.resize(coords.capacity());
    holes.resize(holes.capacity());
    publish();
}

// The fast path: triangulates what JavaScript wrote into the buffers and publishes where the triangle list is.
EXPORT(run) void run(uint32_t vertices, uint32_t dim, uint32_t holeCount)
{
    triangulator.setTriangleList(true);
    triangulator.setExtraPoints(false);
    status = triangulator.run(coords.data(), vertices, dim, holes.data(), holeCount);
    const auto &list = triangulator.triangleList();
    layout[4] = (uint32_t)(uintptr_t)list.data();
    layout[5] = (uint32_t)list.size();
}

// Room for count coordinates and holeCount hole starts; returns the coordinates, holeBuffer() the hole starts.
EXPORT(reserve) double *reserve(uint32_t count, uint32_t holeCount)
{
    coords.resize(count);
    holes.resize(holeCount);
    publish();
    return coords.data();
}
EXPORT(holeBuffer) uint32_t *holeBuffer() { return holes.data(); }

EXPORT(setForcedCuts) void setForcedCuts(uint32_t on) { triangulator.setForcedCuts(on != 0); }
EXPORT(setConstrained) void setConstrained(uint32_t on) { triangulator.setConstrained(on != 0); }

// Frees the triangulator's and the call buffers; WebAssembly memory itself never shrinks, but the allocator reuses it.
EXPORT(shrink) void shrink()
{
    triangulator.shrink();
    for (auto *v : {&holes, &starts, &holeStarts, &offsets})
        std::vector<uint32_t>().swap(*v);
    decltype(output)().swap(output);
    decltype(coords)().swap(coords);
    publish();
}
EXPORT(lastStatus) uint32_t lastStatus() { return (uint32_t)status; }

// Triangle list of the polygon in the buffers; returns the index count, output() the indices.
EXPORT(triangulate) uint32_t triangulate(uint32_t vertices, uint32_t dim, uint32_t holeCount)
{
    triangulator.setTriangleList(true);
    triangulator.setExtraPoints(false);
    status = triangulator.run(coords.data(), vertices, dim, holes.data(), holeCount);
    const auto &list = triangulator.triangleList();
    output.assign(list.begin(), list.end());
    return (uint32_t)output.size();
}
EXPORT(output) const uint32_t *outputBuffer() { return output.data(); }

// Strips of the polygon in the buffers; returns the strip count; stripIndices(), stripEnds() and stripClockwise() follow.
// The strips may index points added where rings cross: extraPoints() holds their x, y pairs.
EXPORT(strip) uint32_t strip(uint32_t vertices, uint32_t dim, uint32_t holeCount)
{
    triangulator.setTriangleList(false);
    triangulator.setExtraPoints(true);
    status = triangulator.run(coords.data(), vertices, dim, holes.data(), holeCount);
    return (uint32_t)triangulator.stripEnds().size();
}
EXPORT(stripIndexCount) uint32_t stripIndexCount() { return (uint32_t)triangulator.strips().size(); }
EXPORT(stripIndices) const uint32_t *stripIndices() { return triangulator.strips().data(); }
EXPORT(stripEnds) const uint32_t *stripEnds() { return triangulator.stripEnds().data(); }
EXPORT(stripClockwise) const uint8_t *stripClockwise() { return triangulator.stripClockwise().data(); }
EXPORT(extraPointCount) uint32_t extraPointCount() { return (uint32_t)triangulator.extraPoints().size() / 2; }

// The output of a batch can take the place of its coordinates, so the indices are written as bytes.
static inline void writeIndex(std::byte *out, size_t at, uint32_t index) { std::memcpy(out + at * sizeof index, &index, sizeof index); }

// The strips as one index buffer for TRIANGLE_STRIP with primitive restart: 0xFFFFFFFF between strips, and
// a strip whose first triangle runs clockwise starts with its first index twice, so every triangle is counter-clockwise.
// Writes at index at of out, which needs room for restartRoom() more, and returns the end.
static size_t restartRoom() { return triangulator.strips().size() + 2 * triangulator.stripEnds().size(); }
static size_t writeRestart(std::byte *out, size_t at, uint32_t first)
{
    const uint32_t *in = triangulator.strips().data(), *ends = triangulator.stripEnds().data();
    const uint8_t *cw = triangulator.stripClockwise().data();
    const size_t count = triangulator.stripEnds().size();
    uint32_t begin = 0;
    for (size_t k = 0; k < count; ++k) {
        if (at)
            writeIndex(out, at++, UINT32_MAX);
        if (cw[k])
            writeIndex(out, at++, first + in[begin]);
        for (uint32_t i = begin; i < ends[k]; ++i)
            writeIndex(out, at++, first + in[i]);
        begin = ends[k];
    }
    return at;
}

// The only polygon's strips as one restart index buffer in output
static void outputRestart()
{
    output.resize(restartRoom());
    output.resize(writeRestart(reinterpret_cast<std::byte *>(output.data()), 0, 0));
}

// The polygon in the buffers as one restart index buffer; returns its length, output() the indices. Added points
// are allowed: extraPoints() holds them.
EXPORT(restart) uint32_t restart(uint32_t vertices, uint32_t dim, uint32_t holeCount)
{
    triangulator.setTriangleList(false);
    triangulator.setExtraPoints(true);
    status = triangulator.run(coords.data(), vertices, dim, holes.data(), holeCount);
    outputRestart();
    return (uint32_t)output.size();
}
EXPORT(extraPoints) const double *extraPoints() { return triangulator.extraPoints().data(); }

// One polygon of the direct calls in a single call: mode 0 a triangle list (input vertices only), 1 strips, 2 one
// restart index buffer (both may add points). Publishes the results in the layout.
EXPORT(runDirect) void runDirect(uint32_t vertices, uint32_t dim, uint32_t holeCount, uint32_t mode)
{
    triangulator.setTriangleList(mode == 0);
    triangulator.setExtraPoints(mode != 0);
    status = triangulator.run(coords.data(), vertices, dim, holes.data(), holeCount);
    const uint32_t *indices = triangulator.triangleList().data();
    size_t count = triangulator.triangleList().size();
    if (mode == 1) {
        indices = triangulator.strips().data();
        count = triangulator.strips().size();
    } else if (mode == 2) {
        outputRestart();
        indices = output.data();
        count = output.size();
    }
    layout[4] = (uint32_t)(uintptr_t)indices;
    layout[5] = (uint32_t)count;
    layout[6] = (uint32_t)(uintptr_t)triangulator.stripEnds().data();
    layout[7] = (uint32_t)triangulator.stripEnds().size();
    layout[8] = (uint32_t)(uintptr_t)triangulator.stripClockwise().data();
    layout[9] = (uint32_t)(uintptr_t)triangulator.extraPoints().data();
    layout[10] = (uint32_t)triangulator.extraPoints().size() / 2;
}

// Room for a batch of the given sizes in one go: count coordinates, holeCount hole starts, polygons + 1 vertex starts
// and hole start offsets. Returns where the coordinates go; holeBuffer(), batchStarts() and batchHoleStarts() the rest.
// A triangle list takes 12 bytes for every vertex and 24 for every hole, the coordinates at least 16 for every vertex.
// Behind a gap of 24 bytes for every hole the coordinates of a polygon therefore lie after the list of all up to it.
EXPORT(reserveAll) double *reserveAll(uint32_t count, uint32_t holeCount, uint32_t polygons)
{
    batchAt = 3 * (size_t)holeCount;
    if (coords.capacity() < batchAt + count)
        decltype(coords)().swap(coords); // release the previous batch before growing: WebAssembly memory cannot shrink
    coords.resize(batchAt + count);
    holes.resize(holeCount);
    starts.resize(polygons + 1);
    holeStarts.resize(polygons + 1);
    publish();
    return coords.data() + batchAt;
}
EXPORT(batchStarts) uint32_t *batchStarts() { return starts.data(); }
EXPORT(batchHoleStarts) uint32_t *batchHoleStarts() { return holeStarts.data(); }

// Estimates the indices of a batch. A simple boundary gives n - 2 triangles and joining a hole adds two corners.
// Empty polygons must not reduce the estimate for other polygons.
static uint64_t estimateOutput(uint32_t polygons, bool restart)
{
    if (!polygons)
        return 0;
    const uint64_t holeCount = holeStarts[polygons] - holeStarts[0];
    if (restart) {
        // About two indices per corner, with extra restarts around holes.
        const uint64_t corners = starts[polygons] - starts[0] + 2 * holeCount;
        return 2 * (corners + holeCount);
    }
    uint64_t triangles = 2 * holeCount;
    for (uint32_t k = 0; k < polygons; ++k) {
        const uint32_t n = starts[k + 1] - starts[k];
        triangles += n > 2 ? n - 2 : 0;
    }
    return 3 * triangles;
}

// Triangle lists of many polygons at once: polygon k has the vertices [starts[k], starts[k + 1]) of the coordinates
// and the holes holeBuffer()[holeStarts[k] .. holeStarts[k + 1]), counted from its first vertex. Indices in the
// output count from the first vertex of the batch; offsets() gives where each polygon's indices begin.
// mode 1 writes one restart index buffer instead of triangles (see writeRestart). With overwrite the output goes over
// the coordinates already read, as long as it fits there; the layout tells where it is.
EXPORT(triangulateBatch) uint32_t triangulateBatch(uint32_t polygons, uint32_t dim, uint32_t mode, uint32_t overwrite)
{
    const bool restart = mode == 1;
    offsets.resize(polygons + 1);
    triangulator.setTriangleList(!restart);
    triangulator.setExtraPoints(false);
    if (!overwrite) {
        const uint64_t estimate = estimateOutput(polygons, restart);
        if (estimate > output.capacity() && estimate <= output.max_size()) {
            // Release the previous batch before growing. WebAssembly memory cannot shrink.
            decltype(output)().swap(output);
            output.reserve((size_t)estimate);
        }
        output.resize(output.capacity());
    }
    // The output has at indices of the room for it.
    std::byte *out = overwrite ? reinterpret_cast<std::byte *>(coords.data()) : reinterpret_cast<std::byte *>(output.data());
    size_t at = 0, room = output.size();
    for (uint32_t k = 0; k < polygons; ++k) {
        offsets[k] = (uint32_t)at;
        const uint32_t first = starts[k];
        const size_t begin = batchAt + (size_t)first * dim, end = batchAt + (size_t)starts[k + 1] * dim;
        triangulator.run(coords.data() + begin, starts[k + 1] - first, dim, holes.data() + holeStarts[k], holeStarts[k + 1] - holeStarts[k]);
        if (overwrite)
            room = std::min(end, coords.size()) * (sizeof(double) / sizeof(uint32_t));
        const uint32_t *list = triangulator.triangleList().data();
        const size_t count = triangulator.triangleList().size(), required = at + (restart ? restartRoom() : count);
        if (required > room) {
            // Out of the coordinates' way, with room for the whole batch, or a fifth more than the estimate was
            if (overwrite)
                decltype(output)().swap(output);
            const uint64_t estimate = overwrite ? estimateOutput(polygons, restart) : (uint64_t)required + required / 5;
            decltype(output) larger;
            larger.resize(std::max(required, (size_t)std::min<uint64_t>(estimate, larger.max_size())));
            if (at)
                std::memcpy(larger.data(), out, at * sizeof(uint32_t));
            output.swap(larger);
            out = reinterpret_cast<std::byte *>(output.data());
            room = output.size();
            overwrite = 0;
        }
        if (restart) {
            at = writeRestart(out, at, first);
        } else {
            for (size_t i = 0; i < count; ++i)
                writeIndex(out, at + i, first + list[i]);
            at += count;
        }
    }
    offsets[polygons] = (uint32_t)at;
    layout[4] = (uint32_t)(uintptr_t)out;
    layout[5] = (uint32_t)at;
    return (uint32_t)at;
}
EXPORT(offsets) const uint32_t *offsetsBuffer() { return offsets.data(); }
