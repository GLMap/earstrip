# earstrip

earstrip triangulates map polygons into zig-zag triangle strips, using about 1.6 indices per triangle on map
tiles. If clipping stalls on rings that cross or touch, earstrip tries a
constrained Delaunay triangulation of the polygon. The library comes as a C++17 header and a WebAssembly module
for JavaScript that takes the same arguments as [earcut](https://github.com/mapbox/earcut).

On 2 million OpenStreetMap polygons from map tiles all over the world, earstrip 0.6.0 produced triangle lists in
823 ms in C++ and strips in 838 ms. The nine other open source libraries we [timed](#numbers) took between 1.4 and
33 seconds. With one JavaScript call per polygon, earstrip processed 3.49 times as many polygons per second as
earcut.js in Node and 3.34 times as many in Bun.

On the same dataset, peak heap use for triangle lists fell by 58% from 0.5.0 when reusing one C++ triangulator.
Processing the whole dataset in one `batch()` call used 40% less WebAssembly linear memory.
[Memory measurements](BENCHMARKS.md#memory) cover all four datasets.

[GLMap](https://globus.software) uses earstrip to draw buildings, parks and lakes from offline maps on the phone.

## C++

Copy [`include/earstrip.hpp`](include/earstrip.hpp) into your project. It needs C++17 or later and nothing but the
standard library, and compiles without warnings under `-Wall -Wextra -pedantic` in Clang and GCC.

```cpp
#include <array>
#include <vector>
#include "earstrip.hpp"

int main() {
    std::vector<std::vector<std::array<double, 2>>> polygon = {
        {{0, 0}, {10, 0}, {10, 10}, {0, 10}}, // outer ring
        {{3, 3}, {7, 3}, {7, 7}, {3, 7}},     // a hole
    };
    earstrip::Triangulator<uint32_t> t; // reuse for subsequent polygons
    t.run(polygon);
    t.strips();     // indices of all strips, one after another
    t.stripEnds();  // where each strip ends
    std::vector<uint32_t> list;
    t.triangles(list); // or as a list, three indices per triangle
}
```

A polygon is a container of rings, the outer ring first, each a container of points. A point can be anything with
`x` and `y` members, a `std::array` or `std::pair`, or your own type through `earstrip::point_traits`; flat
coordinates with the vertex index where each hole starts work too, as in earcut. A `Triangulator` keeps its buffers
between runs. Call `shrink()` to give the memory back.

To pack several polygons into one triangle list, call `t.appendTriangles(list, first)` after each run.
It keeps the existing entries and adds `first` to each new index. List mode, `t.setTriangleList(true)`, is the faster
one for this. Call `t.setExtraPoints(false)` before the first run if the vertex buffer contains only the input points.
Then `first` is the number of input vertices in all preceding polygons, including their holes. The resulting indices
must fit in `Index`.

## JavaScript

```sh
npm install earstrip
```

```js
import earstrip, { ready } from 'earstrip';

await ready;
const triangles = earstrip([0, 0, 10, 0, 10, 10, 0, 10, 3, 3, 7, 3, 7, 7, 3, 7], [4]);
// earcut's arguments and the same kind of array back: three vertex indices per triangle
```

The [package's README](js/README.md) has the rest: the strips themselves, many polygons in one call, and direct calls
that write a polygon into the module's memory and hand back an index buffer for WebGL 2 or WebGPU.

## Polygons that are not simple

Ear clipping assumes a simple polygon, and map data often is not one. Rounding to a tile grid makes rings cross
themselves or each other, touch at a vertex, or push part of a hole outside the outer ring. On such a polygon the
ears run out, or the triangles they leave cover the wrong area.

When clipping stalls or a hole cannot be joined, earstrip tries a constrained Delaunay triangulation of the ring edges. It
fills what lies inside the outer ring by the non-zero winding rule and outside every hole. Where two edges cross it
adds a point next to the crossing: `extraPoints()` has their coordinates, and index `n + k` in the strips is point
`k`. With `setExtraPoints(false)` every index stays an input vertex: both edges are bent through the nearest of their
four ends instead. Polygons with more than 128 rings go there directly, because joining that many holes to the
boundary takes the ears quadratic time. The constrained mesh uses 32-bit edge indices and supports up to 536,870,911
points, including added points, or fewer if limited by the vertex index type. Beyond that limit earstrip falls back to
clipping.

On an older map whose rings were not repaired, 1,468 polygons used constrained triangulation. Their average pixel
error against an even-odd fill was 0.11% with added points, 0.12% using only input vertices and 4.70% with earcut.hpp.
See [the coverage check](BENCHMARKS.md#coverage-on-difficult-polygons) for the sampling method.

`run()` says how a polygon was covered: `Exact`, `Constrained`, `Approximate` when edges were bent, or `HolesLeftOut`
when a hole could not be joined and the constrained triangulation did no better. `setConstrained(false)` turns the
constrained triangulation off; polygons that would need it are then cut again with their crossings split into loops,
each filled by the even-odd rule, and the last corners are cut by force (also `Approximate`). With
`setForcedCuts(false)` earstrip neither bends edges nor forces cuts: what the ears cannot finish is `Refused`.

## Fractions and large coordinates

Map tiles are the best case: their coordinates are small whole numbers, and earstrip cuts them in 16 bits. `run()`
takes any other coordinates as well. It decides for every polygon by itself, and there is nothing to set:

| | In 16 bits | In doubles |
| --- | --- | --- |
| Which polygons | whole coordinates less than 16,384 from the first vertex; up to 65,535 vertices, each hole counting as two more | all others: fractions, whole numbers further apart, more vertices |
| Arithmetic | exact, in 32-bit integers | exact for whole numbers up to 2²⁶ apart, otherwise rounded |
| Working memory, all arrays together | 16 bytes per vertex | 40 bytes per vertex |
| 2 million polygons of zoom 13 tiles | 823 ms | 1,255 ms in degrees |

What counts is how far a polygon reaches, not where it lies.

**Whole numbers** up to 2²⁶, or 67 million, apart lose nothing. With all coordinates multiplied by 1,000, each of the
2.6 million benchmark polygons gets the strips it has in 16 bits.

With **fractions** the calculations are rounded in the last bit, so a vertex on the edge of another ring can count as
lying a hair beside it. Rings that only touch may then count as crossing, and the constrained triangulation takes over
for that polygon. We converted the 2.6 million polygons to degrees with seven decimals, as GeoJSON often has them. This
happened to 151 of them, and no area was off by more than 0.0014%. Without extra points, that is after
`setExtraPoints(false)` and in the triangle lists and batches of the JavaScript package, it was at most 0.022%.
[BENCHMARKS.md](BENCHMARKS.md#coordinates-beyond-16-bits) has the details.

## How it works

The ideas behind earstrip and what each of them saves are told step by step in
[Cutting map polygons into triangles](https://globus.software/blog/2026/10/16/cutting-map-polygons/).

The boundary is a cycle of linked vertices. [In 16 bits](#fractions-and-large-coordinates) a vertex takes eight bytes:
x and y as offsets from the first one, and two links. The orientation tests then get by with 32-bit integers. All other
polygons use doubles and 32-bit links. After a polygon that did not fit, the next 15 go to doubles without a try.

Only a reflex vertex can stop a corner from being an ear, so the ear test reads the dents of the polygon alone. It
keeps their positions together, four bytes per dent, and tests four at a time with SSE2, NEON or WebAssembly SIMD.
With 16-bit vertices the last eight dents stay in registers. A polygon in doubles has these positions on a grid of
16-bit integers over its bounding box, from eight dents on. Integer coordinates that span up to 32,767 keep their
exact differences there. Others are rounded: the test then allows for the rounding, and every possible hit is checked
again in double. `EARSTRIP_NO_SIMD` keeps the scalar loops.

Above 80 dents, the test reads only the buckets along the longer axis that the triangle spans.
After cutting an ear, earstrip tries its neighbours first. Each cut there adds one index to the
strip. The two ends of the strip carry the new edge until the strip stops, when the boundary links are updated.
Convex rings need no ear tests. For a single triangle or strictly convex quad, earstrip writes the result
directly without building the boundary. Larger polygons share one allocation for the boundary, the positions the
ear test reads and the indices that map between the two. The constrained triangulation, which never runs at the same
time as the ears, keeps its mesh in the same allocation. In list mode the ears write the triangles directly, without
strips in between.

Holes are joined to the outer ring by Eberly's bridges, rightmost first, with the cases tile grids produce: a vertex
lying on the ray, and a hole that touches the outer ring at a vertex or inside an edge. A bridge passes over the
boundary in blocks of 4 vertices, 16 in doubles, skipping those whose edges its ray cannot meet or that lie beyond the
nearest crossing found so far. The orientation tests are exact for integer coordinates up to 2²⁶ apart in the ears and
for 32-bit integers in the constrained triangulation, which rounds other input to a 2³⁰ grid over the polygon's bounding
box. For dense integer ranges the constrained triangulation sorts vertices and segments in two stable counting passes
using the sweep's buffers.

## Numbers

Times are the best of seven runs on one thread of an Apple M4 Pro using OpenStreetMap polygons in tile
coordinates. [BENCHMARKS.md](BENCHMARKS.md) has the details.

### C++ and Rust

We timed nine other open source libraries on the same polygons, each with the fastest settings we found. There are
2,018,566 polygons from zoom 13 tiles, 556,832 from zoom 9 and the 56,472 of the world map tiles. Every row but the
second is for triangle lists. The slower libraries got two to five runs instead of seven.

| | Zoom 13 | Zoom 9 | World map | Peak heap, zoom 13 | Not exact |
| --- | ---: | ---: | ---: | ---: | ---: |
| **earstrip 0.6.0** | **823 ms** | **899 ms** | **265 ms** | 1.3 MB | 0 |
| earstrip 0.6.0, strips | 838 ms | 899 ms | 264 ms | 1.2 MB | 0 |
| earcut.hpp 3.2.5 | 2,095 ms | 2,081 ms | 2,974 ms | 1.2 MB | 8 |
| earcut 0.4.12 (Rust) | 2,272 ms | 1,968 ms | 1,989 ms | 1.4 MB | 8 |
| lyon 1.0 (Rust) | 2,960 ms | 1,942 ms | 306 ms | 1.9 MB | 1,353 |
| iTriangle 0.53 (Rust) | 3,704 ms | 3,037 ms | 567 ms | 3.1 MB | 0 |
| libtess2 | 6,564 ms | 4,706 ms | 1,406 ms | 22.5 MB | 1 |
| GEOS 3.15.1 | 15,205 ms | 15,108 ms | 8,271 ms | 2.6 MB | 923 |
| Manifold 4.0 | 27,211 ms | 19,054 ms | 9,145 ms | 3.2 MB | 1 |
| CDT 2.1 | 33,179 ms | 18,850 ms | 2,699 ms | 2.1 MB | 0 |

The last column counts the polygons, of all 2.6 million, that a library refused or did not cover exactly. The few whose
rings cross are left out, 20 at zoom 13 and 519 at zoom 9: the libraries do not agree on what is inside them.

iTriangle can skip its checks for polygons whose rings do not touch either, and poly2tri takes no others. On those
alone:

| | Zoom 13 | Zoom 9 | World map | Peak heap, zoom 13 |
| --- | ---: | ---: | ---: | ---: |
| **earstrip 0.6.0** | **820 ms** | **778 ms** | **66 ms** | 1.3 MB |
| iTriangle 0.53 without checks | 1,416 ms | 1,002 ms | 87 ms | 1.1 MB |
| poly2tri | 18,712 ms | 10,327 ms | 856 ms | 3.6 MB |

earstrip is not the fastest on every polygon. The larger one is, the more reflex vertices each ear test has to look at,
while iTriangle and lyon sweep a line across it once. At zoom 9 iTriangle without checks is faster from about 500
vertices on, and lyon from about 2,000. Only 0.8% of the polygons there have more than 500
([times by size](BENCHMARKS.md#other-libraries)).

### JavaScript

| Zoom 13 tiles | V8 (Node) | JavaScriptCore (Bun) |
| --- | ---: | ---: |
| earstrip, strips inside WebAssembly | 1,020 ms | 988 ms |
| earcut.hpp, lists inside WebAssembly | 3,321 ms | 3,039 ms |
| earstrip, one JavaScript call per polygon | 1,158 ms | 1,252 ms |
| earcut.js 3.2.4, one JavaScript call per polygon | 4,036 ms | 4,182 ms |
| earstrip, one `direct.batch()` call for triangle lists | 1,022 ms | 1,043 ms |
| earstrip, one `direct.batch()` call for a single restart buffer | 1,135 ms | 1,137 ms |

## Building

```sh
make test                          # C++ tests
js/build.sh                        # em++ on PATH or EMSDK set
node js/test/test.mjs              # WebAssembly tests
```

## Checking the numbers

The polygons are in the [bench-data-2](https://github.com/GLMap/earstrip/releases/tag/bench-data-2) release, 235 MB
packed. [DATA.md](DATA.md) describes them. They are OpenStreetMap data under the ODbL. The commands below compare
earstrip with [earcut.hpp](https://github.com/mapbox/earcut.hpp/tree/v3.2.4) and
[earcut.js](https://github.com/mapbox/earcut/tree/v3.2.4). The program for the other libraries is not in this
repository.

```sh
make data                                     # downloads them into data/, checks data/SHA256SUMS
make -B bench/bench EARCUT=/path/to/earcut.hpp/include/mapbox
bench/bench data/z13.bin -r 7 --check         # also z9, omit --check for world and gom4old
js/build.sh                                   # em++ on PATH or EMSDK set
node js/test/test.mjs data/z13.bin            # the WebAssembly build against the native results, every polygon
node --expose-gc --max-old-space-size=12000 js/bench/bench.mjs data/z13.bin --earcut /path/to/earcut/src/earcut.js
EARCUT=/path/to/earcut.hpp/include/mapbox bench/wasm/build.sh
node --expose-gc --max-old-space-size=12000 bench/wasm/bench.mjs data/z13.bin   # the two WebAssembly rows
```

For JavaScriptCore, replace `node --expose-gc --max-old-space-size=12000` with `bun`.

## License

ISC, see [LICENSE](LICENSE). The benchmark polygons are OpenStreetMap data under the ODbL, see [DATA.md](DATA.md).
