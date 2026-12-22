# earstrip 0.6.0 benchmarks

The [four datasets](DATA.md) contain 3,844,439 OpenStreetMap polygons in tile coordinates. The times below
are the best of seven runs on one thread of an Apple M4 Pro, with input preparation outside the timed loop.
The comparison uses earcut.hpp and earcut.js 3.2.4. We built the native benchmarks with Apple Clang 21
and the WebAssembly modules with Emscripten 7.0.1-git. [Checking the numbers](README.md#checking-the-numbers)
has the build and run commands for the timings.

## Native C++

Both libraries reuse their buffers and write 32-bit indices. For the two list columns every index refers to an
input vertex. In earstrip this means calling `setTriangleList(true)` and `setExtraPoints(false)`. The default
strip mode can add vertices where edges cross.

| Dataset | Polygons | earstrip lists | earcut.hpp lists | earstrip strips | Indices per triangle in strips |
| --- | ---: | ---: | ---: | ---: | ---: |
| Zoom 13 tiles | 2,018,586 | 830 ms | 2,089 ms | 846 ms | 1.57 |
| Zoom 9 tiles | 557,351 | 913 ms | 2,139 ms | 918 ms | 1.63 |
| Masovia, unrepaired rings | 1,212,030 | 229 ms | 475 ms | 228 ms | 1.62 |
| World map tiles | 56,472 | 271 ms | 3,060 ms | 270 ms | 1.67 |

A triangle list takes three indices per triangle. The strip column counts the vertex indices alone.
The largest world polygon has 54,193 vertices and 11,674 holes, the largest one at zoom 9 has 39,087 vertices.
The benchmarks use 32-bit indices because earcut.hpp reserves one bit for its Steiner flag. With 16-bit indices,
vertex numbers above 32,767 would wrap. For polygons with more than 128 rings, earstrip tries constrained
triangulation first.

The zoom 13 and zoom 9 tiles are new, so these times do not compare with those published for earlier versions.
Here are both versions on the same files:

| Dataset | Lists, 0.5.0 | Lists, 0.6.0 | Strips, 0.5.0 | Strips, 0.6.0 |
| --- | ---: | ---: | ---: | ---: |
| Zoom 13 tiles | 1,356 ms | 830 ms | 1,261 ms | 846 ms |
| Zoom 9 tiles | 1,302 ms | 913 ms | 1,237 ms | 918 ms |
| Masovia, unrepaired rings | 339 ms | 229 ms | 299 ms | 228 ms |
| World map tiles | 310 ms | 271 ms | 303 ms | 270 ms |

## JavaScript and WebAssembly

Times below are in milliseconds for the whole dataset. The first seven rows use zoom 13. The JavaScript packages
receive the same `Float64Array` per polygon and return a new array of triangle indices. The direct calls let the
caller write into WebAssembly memory and read the output in place.

| Package call | earstrip, Node 26.13.1 | earcut.js, Node | earstrip, Bun 1.3.10 | earcut.js, Bun |
| --- | ---: | ---: | ---: | ---: |
| One call per polygon | 1,158 | 4,036 | 1,252 | 4,182 |
| One `batch()` call, triangle lists | 1,037 | | 1,085 | |
| `direct.run()`, triangle lists | 1,063 | | 1,042 | |
| `direct.run()`, strips | 1,110 | | 1,108 | |
| `direct.run()`, restart buffer | 1,208 | | 1,199 | |
| One `direct.batch()` call, triangle lists | 1,022 | | 1,043 | |
| One `direct.batch()` call, restart buffer | 1,135 | | 1,137 | |
| Zoom 9, one call per polygon | 1,172 | 4,143 | 1,239 | 3,907 |
| World, one call per polygon | 365 | 5,249 | 336 | 4,175 |

The [WebAssembly benchmark](bench/wasm/module.cpp) compiles both C++ libraries into a single module. It uses
16-bit coordinates and 32-bit indices. Output stays in module memory as strips for earstrip and triangle lists for
earcut.hpp. In the first row the whole input is already in memory. In the second row JavaScript copies each polygon
into the module.

| Zoom 13, ms | earstrip, V8 | earcut.hpp, V8 | earstrip, JavaScriptCore | earcut.hpp, JavaScriptCore |
| --- | ---: | ---: | ---: | ---: |
| Loop inside WebAssembly | 1,020 | 3,321 | 988 | 3,039 |
| One call per polygon | 1,075 | 3,369 | 1,062 | 3,112 |

The package's SIMD module is 116,710 bytes, or 46,667 bytes with `gzip -9n`. The scalar module is
105,307 bytes, or 43,911 bytes compressed. These are the WASM binaries before embedding in JavaScript.

## Memory

We rebuilt earstrip 0.5.0 and 0.6.0 with the same tools and measured memory separately from the timings.
Both versions produced identical index and offset arrays for `direct.batch()` in both `'triangles'` and
`'restart'` modes on the zoom 13 and world map tiles. Two polygons differ at zoom 9 and one on the unrepaired rings:
0.6.0 joins holes with the same rightmost point in the order of their index.

| Dataset | C++ peak, 0.5.0 | C++ peak, 0.6.0 | `batch()`, 0.5.0 | `batch()`, 0.6.0 |
| --- | ---: | ---: | ---: | ---: |
| Zoom 13 tiles | 3,178,272 B | 1,339,552 B | 1,293 MB | 780 MB |
| Zoom 9 tiles | 6,741,568 B | 4,413,376 B | 727 MB | 434 MB |
| Masovia, unrepaired rings | 861,280 B | 465,824 B | 413 MB | 260 MB |
| World map tiles | 8,620,304 B | 5,994,128 B | 107 MB | 66 MB |

**C++** measurements use one `Triangulator<uint32_t>` per dataset in triangle list mode with extra points disabled.
We tracked allocations and frees through `new` and `delete`, including their array forms. The peak is the
largest sum of live block sizes from macOS `malloc_size`. It includes the output for the current polygon
and excludes input data and the stack. On zoom 13 the number of allocations fell from 167 to 122 with
reuse, and from 9,356,605 to 4,094,686 when constructing a new triangulator for each polygon.

**WebAssembly** measurements cover the entire dataset in one `batch()` call in a fresh SIMD module in Node. They
give the size of the module's linear memory after it, including the input, output and unused capacity, in decimal MB.
Input and output take most of it. In 0.6.0 `batch()` writes the triangles over its copy of the coordinates, and
`direct.batch()` does so on request. Without that `direct.batch()` still takes 1,295 MB for the triangle lists of
zoom 13 and 1,157 MB for the restart buffer.

## Coverage on difficult polygons

The [native benchmark](bench/bench.cpp) selects polygons where earstrip's default strip mode returned
`Constrained` or `Approximate`. For each polygon it compares the union of the triangles with an even-odd
fill of the rings at the centers of a 128 × 128 grid over its bounding box. The error is the number of missing
or extra pixels divided by the number of filled reference pixels. It can exceed 100% when triangles cover a
large area outside a thin polygon.

Each entry gives the mean per-polygon error followed by the worst error on the same selection. In the zoom 13,
zoom 9 and world map tiles, whose rings were repaired, the selection is only the polygons with more than 128 rings.

| Dataset | Polygons | earstrip lists | earcut.hpp lists | earstrip strips |
| --- | ---: | ---: | ---: | ---: |
| Zoom 13 tiles | 11 | 0.01% / 0.06% | 0.01% / 0.06% | 0.01% / 0.06% |
| Zoom 9 tiles | 267 | <0.01% / 0.03% | <0.01% / 0.03% | <0.01% / 0.03% |
| Masovia, unrepaired rings | 1,468 | 0.83% / 99.64% | 4.70% / 848.04% | 0.11% / 10.87% |
| World map tiles | 134 | <0.01% / 0.09% | <0.01% / 0.09% | <0.01% / 0.09% |

The grid can miss narrow features. On self-intersecting rings, an even-odd fill can also differ from the
non-zero winding rule used by the constrained triangulation. For example, a ring traced twice in the same
direction is empty under even-odd fill and filled under non-zero winding.
