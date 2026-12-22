# earstrip 0.6.0 benchmarks

The [four datasets](DATA.md) contain 3,844,439 OpenStreetMap polygons in tile coordinates. The times below
are the best of seven runs on one thread of an Apple M4 Pro, with input preparation outside the timed loop.
The comparison uses earcut.hpp and earcut.js 3.2.4, the one with [other libraries](#other-libraries) earcut.hpp
3.2.5. We built the native benchmarks with Apple Clang 21 and the WebAssembly modules with Emscripten 7.0.1-git.
[Checking the numbers](README.md#checking-the-numbers) has the build and run commands for the timings.

The times and the memory use are those of 0.6.0. 0.6.1 changes how crossing rings are covered when no points may be
added, and its times are the same within the noise. The module sizes and the errors on
[converted](#coordinates-beyond-16-bits) and [difficult](#coverage-on-difficult-polygons) polygons were measured again
with it.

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

## Other libraries

The [README](README.md#c-and-rust) has the times of nine other open source libraries. These are their versions and
the fastest settings we found:

| Library | Version | License | Method | Settings |
| --- | --- | --- | --- | --- |
| [earcut.hpp](https://github.com/mapbox/earcut.hpp) | 3.2.5 | ISC | ear clipping | 16-bit coordinates, one `Earcut` for all polygons |
| [earcut](https://github.com/georust/earcut), Rust | 0.4.12 | MIT or Apache 2.0 | ear clipping | `f64`, one `Earcut` for all polygons |
| [iTriangle](https://github.com/iShape-Rust/iTriangle), Rust | 0.53.0 | MIT or Apache 2.0 | sweep line | `i32`, one `IntTriangulator` for all polygons |
| [lyon](https://github.com/nical/lyon), Rust | 1.0.23 | MIT or Apache 2.0 | sweep line | `f32`, `with_intersections(false)` |
| [libtess2](https://github.com/memononen/libtess2) | October 2025 | SGI Free Software License B 2.0 | sweep line | a memory pool, emptied for each polygon |
| [GEOS](https://github.com/libgeos/geos) | 3.15.1 | LGPL 2.1 | ear clipping | without the Delaunay pass that improves the triangles |
| [Manifold](https://github.com/elalish/manifold) | 4.0.0 | Apache 2.0 | ear clipping | `TriangulateIdx`, one thread |
| [poly2tri](https://github.com/jhasse/poly2tri) | October 2026 | BSD 3-Clause | constrained Delaunay | |
| [CDT](https://github.com/artem-ogre/CDT) | 2.1.0 | MPL 2.0 | constrained Delaunay | `double` |

GEOS is Homebrew's build. We built the other C and C++ libraries with Apple Clang 21 and `-O3`, the Rust ones with
rustc 1.100, `opt-level = 3` and fat LTO. iTriangle without checks is timed with and without its ear clipper for up to
64 vertices, and the README has the better time of the two. A library gets its own input types: converting the polygons
to them is not timed. The program for this comparison is not in this repository. It leaves out the polygons whose rings
cross and works in batches of 4,096 points, so its times for earstrip differ a little from those above.

We checked every result in integers: the triangles have to cover the polygon exactly and nothing twice. The first three
columns count the polygons where they do not or the library reports an error, as GEOS does for all of its polygons but
one. The heap is the largest sum of live blocks, as in [Memory](#memory), but counted in `malloc` and `free`, so that
the libraries in C and Rust count as well. It includes the output for the current polygon and not its input.

| | Not exact, zoom 13 | Zoom 9 | World | Peak heap in bytes, zoom 13 | Zoom 9 |
| --- | ---: | ---: | ---: | ---: | ---: |
| earstrip | 0 | 0 | 0 | 1,340,576 | 4,414,352 |
| earcut.hpp | 0 | 2 | 6 | 1,155,008 | 4,577,920 |
| earcut, Rust | 0 | 2 | 6 | 1,361,072 | 6,524,832 |
| iTriangle | 0 | 0 | 0 | 3,052,224 | 11,340,640 |
| lyon | 197 | 800 | 356 | 1,879,216 | 5,674,896 |
| libtess2 | 0 | 1 | 0 | 22,487,136 | 34,594,912 |
| GEOS | 472 | 375 | 76 | 2,595,776 | 9,633,664 |
| Manifold | 0 | 1 | 0 | 3,196,688 | 12,348,304 |
| CDT | 0 | 0 | 0 | 2,144,064 | 7,768,416 |
| iTriangle without checks, simple polygons only | 0 | 0 | 0 | 1,149,280 | 1,984,864 |
| poly2tri, simple polygons only | 0 | 0 | 0 | 3,561,808 | 6,252,080 |

Which library is the fastest depends on the size of the polygon. These are nanoseconds per vertex for some of them on
the 554,408 polygons of zoom 9 whose rings do not touch:

| Vertices | Polygons | earstrip | earcut.hpp | iTriangle without checks | iTriangle | lyon |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 to 4 | 28,373 | **2.2** | 8.3 | 3.9 | 17 | 53 |
| 5 to 8 | 65,061 | **7.7** | 11 | 9.1 | 27 | 51 |
| 9 to 16 | 136,138 | **8.7** | 14 | 17 | 43 | 57 |
| 17 to 32 | 152,746 | **12** | 22 | 28 | 65 | 62 |
| 33 to 64 | 97,335 | **16** | 38 | 47 | 97 | 68 |
| 65 to 128 | 44,616 | **22** | 69 | 41 | 109 | 74 |
| 129 to 256 | 18,258 | **32** | 87 | 43 | 123 | 78 |
| 257 to 512 | 7,342 | **43** | 101 | 44 | 139 | 82 |
| 513 to 1,024 | 3,192 | 55 | 122 | **47** | 157 | 85 |
| 1,025 to 2,048 | 1,072 | 74 | 154 | **53** | 183 | 92 |
| 2,049 to 4,096 | 242 | 107 | 241 | **57** | 219 | 99 |
| more than 4,096 | 33 | 153 | 302 | **62** | 237 | 108 |

## Coordinates beyond 16 bits

Tile coordinates fit 16 bits. To see what happens to others, we converted the polygons of the three tile sets, again
without those whose rings cross, in three ways. Multiplied by 1,000 they stay whole but reach too far. Divided by ten
they get fractions. As longitude and latitude, rounded to seven decimals, they look like GeoJSON. The files do not say
where a tile lies, so all of them were put in the same place near Warsaw, the world map tiles at zoom 5.

| Zoom 13 tiles, triangle lists | earstrip | earcut.hpp 3.2.5 |
| --- | ---: | ---: |
| Tile coordinates | 823 ms | 2,095 ms |
| Multiplied by 1,000 | 1,244 ms | |
| Divided by ten | 1,240 ms | |
| Degrees | 1,255 ms | 2,082 ms |

The peak heap on these tiles stays at 1.34 MB. The 11 polygons with more than 128 rings set it, and the constrained
triangulation takes them in any case. All others need at most 387 KB in 16 bits and 667 KB in degrees.

Multiplied by 1,000, each of the 2,631,870 polygons gets the strips it has in tile coordinates. Fractions are rounded,
and rings that only touch can then count as crossing, or really cross: seven decimals move a vertex by up to 3% of a
step of the zoom 13 grid. Such polygons go to the constrained triangulation. Without extra points it bends crossing
edges through a vertex nearby:

| All three tile sets | Constrained because of the conversion | Area off with extra points, the default | Not exact with `setExtraPoints(false)` |
| --- | ---: | ---: | ---: |
| Multiplied by 1,000 | 0 | 0 | 0 |
| Divided by ten | 149 | 0 | 0 |
| Degrees | 151 | 12, by at most 0.0014% | 116, by at most 0.022% |

In degrees earcut.hpp 3.2.5 is off by more than 1% on 64 polygons, at worst by 948%.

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

The package's SIMD module is 117,410 bytes, or 46,984 bytes with `gzip -9n`. The scalar module is
106,072 bytes, or 44,287 bytes compressed. These are the WASM binaries before embedding in JavaScript.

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
| Masovia, unrepaired rings | 1,468 | 0.12% / 10.87% | 4.70% / 848.04% | 0.11% / 10.87% |
| World map tiles | 134 | <0.01% / 0.09% | <0.01% / 0.09% | <0.01% / 0.09% |

The grid can miss narrow features. On self-intersecting rings, an even-odd fill can also differ from the
non-zero winding rule used by the constrained triangulation. For example, a ring traced twice in the same
direction is empty under even-odd fill and filled under non-zero winding.
