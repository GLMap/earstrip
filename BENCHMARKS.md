# earstrip 0.4.0 benchmarks

The [four datasets](DATA.md) contain 5,692,669 OpenStreetMap polygons in tile coordinates. The times below
are the best of seven runs on one thread of an Apple M4 Pro, with input preparation outside the timed loop.
The comparison uses earcut.hpp and earcut.js 3.2.4. [Checking the numbers](README.md#checking-the-numbers)
has the build and run commands.

## Native C++

Both libraries reuse their buffers and write 32-bit indices. For the two list columns every index refers to an
input vertex. In earstrip this means calling `setTriangleList(true)` and `setExtraPoints(false)`. The default
strip mode can add vertices where edges cross.

| Dataset | Polygons | earstrip lists | earcut.hpp lists | earstrip strips | Indices per triangle in strips |
| --- | ---: | ---: | ---: | ---: | ---: |
| Masovia, zoom 13 | 3,740,425 | 411 ms | 546 ms | 362 ms | 1.66 |
| Masovia, zoom 9 | 683,742 | 58 ms | 85 ms | 52 ms | 1.95 |
| Masovia, unrepaired rings | 1,212,030 | 349 ms | 462 ms | 299 ms | 1.62 |
| World map tiles | 56,472 | 316 ms | 2,966 ms | 308 ms | 1.67 |

A triangle list takes three indices per triangle. The strip column counts the vertex indices alone.
The largest world polygon has 54,193 vertices and 11,674 holes. The native benchmark uses 32-bit indices
because earcut.hpp reserves one bit for its Steiner flag. With 16-bit indices, vertex numbers above 32,767
would wrap. For polygons with more than 128 rings, earstrip tries constrained triangulation first.

## JavaScript and WebAssembly

Times below are in milliseconds for the whole dataset. The first six rows use zoom 13. The JavaScript packages
receive the same `Float64Array` per polygon and return a new array of triangle indices. The direct calls let the
caller write into WebAssembly memory and read the output in place.

| Package call | earstrip, Node 26.13.1 | earcut.js, Node | earstrip, Bun 1.3.10 | earcut.js, Bun |
| --- | ---: | ---: | ---: | ---: |
| One call per polygon | 677 | 1,125 | 769 | 1,386 |
| One `batch()` call, triangle lists | 583 | | 610 | |
| `direct.run()`, triangle lists | 644 | | 687 | |
| `direct.run()`, strips | 573 | | 616 | |
| `direct.run()`, restart buffer | 642 | | 672 | |
| One `direct.batch()` call, restart buffer | 549 | | 566 | |
| Zoom 9, one call per polygon | 102 | 176 | 108 | 171 |
| World, one call per polygon | 494 | 5,286 | 543 | 4,842 |

The [WebAssembly benchmark](bench/wasm/module.cpp) compiles both C++ libraries into a single module. It uses
16-bit coordinates and indices for the zoom 13 dataset, where the largest polygon has 2,569 vertices. Output
stays in module memory as strips for earstrip and triangle lists for earcut.hpp. In the first row the whole input
is already in memory. In the second row JavaScript copies each polygon into the module.

| Zoom 13, ms | earstrip, V8 | earcut.hpp, V8 | earstrip, JavaScriptCore | earcut.hpp, JavaScriptCore |
| --- | ---: | ---: | ---: | ---: |
| Loop inside WebAssembly | 532 | 1,013 | 504 | 918 |
| One call per polygon | 624 | 1,097 | 623 | 1,033 |

The package's SIMD module is 84,220 bytes, or 31,480 bytes with gzip at level 9. The scalar module is
81,737 bytes, or 30,998 bytes compressed. These are the WASM binaries before embedding in JavaScript.

## Coverage on difficult polygons

The [native benchmark](bench/bench.cpp) selects polygons where earstrip's default strip mode returned
`Constrained` or `Approximate`. For each polygon it compares the union of the triangles with an even-odd
fill of the rings at the centers of a 128 × 128 grid over its bounding box. The error is the number of missing
or extra pixels divided by the number of filled reference pixels. It can exceed 100% when triangles cover a
large area outside a thin polygon.

Each entry gives the mean per-polygon error followed by the worst error on the same selection.

| Dataset | Polygons | earstrip lists | earcut.hpp lists | earstrip strips |
| --- | ---: | ---: | ---: | ---: |
| Zoom 13 | 82 | 2.76% / 50.37% | 30.73% / 483.19% | 0.15% / 2.57% |
| Zoom 9 | 183 | 2.19% / 66.67% | 11.99% / 236.07% | 0.70% / 24.11% |
| Unrepaired rings | 1,468 | 0.83% / 99.64% | 4.70% / 848.04% | 0.11% / 10.87% |

The grid can miss narrow features. On self-intersecting rings, an even-odd fill can also differ from the
non-zero winding rule used by the constrained triangulation. For example, a ring traced twice in the same
direction is empty under even-odd fill and filled under non-zero winding.
