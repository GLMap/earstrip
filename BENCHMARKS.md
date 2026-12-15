# earstrip 0.5.0 benchmarks

The [four datasets](DATA.md) contain 5,692,669 OpenStreetMap polygons in tile coordinates. The times below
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
| Masovia, zoom 13 | 3,740,425 | 399 ms | 575 ms | 359 ms | 1.66 |
| Masovia, zoom 9 | 683,742 | 55 ms | 86 ms | 51 ms | 1.95 |
| Masovia, unrepaired rings | 1,212,030 | 336 ms | 468 ms | 300 ms | 1.62 |
| World map tiles | 56,472 | 309 ms | 3,018 ms | 301 ms | 1.67 |

A triangle list takes three indices per triangle. The strip column counts the vertex indices alone.
The largest world polygon has 54,193 vertices and 11,674 holes. The native benchmark uses 32-bit indices
because earcut.hpp reserves one bit for its Steiner flag. With 16-bit indices, vertex numbers above 32,767
would wrap. For polygons with more than 128 rings, earstrip tries constrained triangulation first.

## JavaScript and WebAssembly

Times below are in milliseconds for the whole dataset. The first seven rows use zoom 13. The JavaScript packages
receive the same `Float64Array` per polygon and return a new array of triangle indices. The direct calls let the
caller write into WebAssembly memory and read the output in place.

| Package call | earstrip, Node 26.13.1 | earcut.js, Node | earstrip, Bun 1.3.10 | earcut.js, Bun |
| --- | ---: | ---: | ---: | ---: |
| One call per polygon | 655 | 1,135 | 712 | 1,405 |
| One `batch()` call, triangle lists | 534 | | 546 | |
| `direct.run()`, triangle lists | 622 | | 623 | |
| `direct.run()`, strips | 577 | | 584 | |
| `direct.run()`, restart buffer | 639 | | 638 | |
| One `direct.batch()` call, triangle lists | 525 | | 528 | |
| One `direct.batch()` call, restart buffer | 541 | | 551 | |
| Zoom 9, one call per polygon | 89 | 166 | 97 | 171 |
| World, one call per polygon | 457 | 5,141 | 433 | 4,321 |

The [WebAssembly benchmark](bench/wasm/module.cpp) compiles both C++ libraries into a single module. It uses
16-bit coordinates and indices for the zoom 13 dataset, where the largest polygon has 2,569 vertices. Output
stays in module memory as strips for earstrip and triangle lists for earcut.hpp. In the first row the whole input
is already in memory. In the second row JavaScript copies each polygon into the module.

| Zoom 13, ms | earstrip, V8 | earcut.hpp, V8 | earstrip, JavaScriptCore | earcut.hpp, JavaScriptCore |
| --- | ---: | ---: | ---: | ---: |
| Loop inside WebAssembly | 501 | 990 | 476 | 874 |
| One call per polygon | 588 | 1,087 | 584 | 978 |

The package's SIMD module is 87,976 bytes, or 33,017 bytes with `gzip -9n`. The scalar module is
86,192 bytes, or 32,691 bytes compressed. These are the WASM binaries before embedding in JavaScript.

## Memory

We rebuilt earstrip 0.4.0 and 0.5.0 with the same tools and measured memory separately from the timings.
Both versions produced identical index and offset arrays for `direct.batch()` on all four datasets in both
`'triangles'` and `'restart'` modes.

| Dataset | C++ peak, 0.4.0 | C++ peak, 0.5.0 | WASM batch, 0.4.0 | WASM batch, 0.5.0 |
| --- | ---: | ---: | ---: | ---: |
| Masovia, zoom 13 | 925,024 B | 566,688 B | 1,389 MB | 767 MB |
| Masovia, zoom 9 | 609,440 B | 454,368 B | 127 MB | 88 MB |
| Masovia, unrepaired rings | 1,374,944 B | 861,280 B | 749 MB | 413 MB |
| World map tiles | 14,371,088 B | 8,620,304 B | 190 MB | 107 MB |

**C++** measurements use one `Triangulator<uint32_t>` per dataset in triangle list mode with extra points disabled.
We tracked allocations and frees through `new` and `delete`, including their array forms. The peak is the
largest sum of live block sizes from macOS `malloc_size`. It includes the output for the current polygon
and excludes input data and the stack. On zoom 13 the number of allocations fell from 343 to 202 with
reuse, and from 39,435,716 to 11,702,525 when constructing a new triangulator for each polygon.

**WebAssembly** measurements cover the entire dataset in one batch. In a fresh SIMD module in Node, we filled
`direct.batchInput()` and read `direct.batch(polygons, 2, 'triangles').indices.buffer.byteLength`.
This measures all linear memory, including the input, output and unused capacity, in decimal MB.
Repeating the zoom 13 test with `'restart'` in a fresh module gave 995 MB in 0.4.0 and 741 MB in 0.5.0.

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
| World map tiles | 134 | <0.01% / 0.09% | <0.01% / 0.09% | <0.01% / 0.09% |

The grid can miss narrow features. On self-intersecting rings, an even-odd fill can also differ from the
non-zero winding rule used by the constrained triangulation. For example, a ring traced twice in the same
direction is empty under even-odd fill and filled under non-zero winding.
