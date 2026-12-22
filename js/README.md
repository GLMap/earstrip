# earstrip

earstrip triangulates polygons in WebAssembly. It clips ears into triangle strips and can switch to a
constrained Delaunay triangulation when clipping stalls. On 2 million OpenStreetMap polygons, earstrip
processed 3.49 times as many polygons per second as earcut.js in Node and 3.34 times as many in Bun.
Both libraries received one call per polygon.

- **In place of earcut.** `earstrip(data, holes, dim)` takes earcut's arguments and returns an array of triangle indices.
- **Direct calls.** Write the polygon into the module's memory and read the result in place. The result can be
  an index buffer ready for WebGL 2 or WebGPU.

The package embeds the SIMD module and compiles it synchronously where possible. Use `await ready` before the
first call to support asynchronous compilation and engines that load the fallback without SIMD. The raw WASM
modules are 117 KB and 106 KB respectively, 47 KB and 44 KB with gzip. Code splitting lets the bundler keep the
fallback in a separate chunk. The fallback's JavaScript wrapper with embedded WASM is 60 KB with gzip.

## In place of earcut

```js
import earstrip, { ready } from 'earstrip';

await ready;
// a square with a square hole: flat coordinates, then the vertex index where each hole starts
const triangles = earstrip([0, 0, 10, 0, 10, 10, 0, 10, 2, 2, 8, 2, 8, 8, 2, 8], [4]);
// [i0, i1, i2, ...], three indices per counter-clockwise triangle
```

Use `strips()` for triangle strips. These averaged 1.57 indices per triangle on the zoom 13 tiles.

```js
import { strips } from 'earstrip';

const { indices, ends, clockwise } = strips(vertices, holes);
// strip k is indices[ends[k - 1] ?? 0 .. ends[k]); clockwise[k] tells the winding of its first triangle
```

Use `batch()` to send many polygons to WebAssembly in one call. The module writes the triangles of all polygons
into one index buffer, over its copy of the coordinates.

```js
import { batch } from 'earstrip';

const { indices, offsets } = batch(vertices, polygonStarts, holeIndices, holeStarts);
// indices count from the first vertex of `vertices`; polygon k owns indices[offsets[k] .. offsets[k + 1])
```

## Direct calls

```js
import { direct } from 'earstrip';

const { coords, holes } = direct.input(vertexCount, holeCount);
coords.set(vertices);  // x, y of each vertex
holes.set(holeStarts); // the vertex index where each hole starts
const r = direct.run(vertexCount, holeCount); // 'restart' by default, or 'strips', 'triangles'
// indices from vertexCount on are points added where rings cross: r.points, x, y pairs after the vertices
gl.bufferData(gl.ELEMENT_ARRAY_BUFFER, r.u32, gl.STATIC_DRAW, r.indexStart, r.indexCount);
gl.drawElements(gl.TRIANGLE_STRIP, r.indexCount, gl.UNSIGNED_INT, 0);
```

`direct.input()` returns views of the module's input buffers; write the polygon at their start. `direct.run()`
returns the same object every time, with offsets into `r.u32`, `r.u8` and `r.f64`, views of the whole module memory:

- `'restart'`: one index buffer for `TRIANGLE_STRIP`, `0xFFFFFFFF` between strips. WebGL 2 always restarts the strip
  there; in WebGPU set `stripIndexFormat: 'uint32'` (`device.queue.writeBuffer(buffer, 0, r.u32, r.indexStart,
  r.indexCount)`). Every triangle is counter-clockwise: a strip that would start clockwise begins with its first
  index twice.
- `'strips'`: the strips themselves, `r.indices`, `r.ends`, `r.clockwise`, as `strips()` returns them.
- `'triangles'`: the list `earstrip()` returns, every index an input vertex.

`r.indices`, `r.ends`, `r.clockwise` and `r.points` make views on demand. The input views and the result stay valid
until the next earstrip call: upload or copy what you need before the next polygon.

A whole tile in one call: `direct.batchInput(polygons, vertexCount, holeCount)` gives views to write
`{ coords, polygonStarts, holes, holeStarts }` into, as `batch()` takes them, and `direct.batch(polygons, 2,
'restart')` returns `{ indices, offsets }` as views: one restart index buffer for the whole tile, indices counting from
its first vertex, polygon k from `offsets[k]` on. Here every index is an input vertex.

`direct.batch(polygons, 2, 'restart', true)` writes the indices over the coordinates it has already read, which are
lost: the module then needs memory for little more than the input. `batch()` always does this with its own copy.

## Polygons that are not simple

If clipping stalls or a hole cannot be joined, earstrip tries a constrained Delaunay triangulation. For polygons
with more than 128 rings it tries this first. It fills the region inside the outer ring by non-zero winding and
outside every hole.

`strips()` and the direct `'restart'` and `'strips'` modes can add points where edges cross. They return these as
x, y pairs in `points`. If the input has `n` vertices, index `n + k` refers to added point `k`. Use these modes when
you need the closest coverage of crossing rings.

`earstrip()`, `batch()`, `direct.batch()` and the direct `'triangles'` mode use only input vertices. Where two edges
cross, both are bent through the nearest of their four ends, which covers slightly too much or too little there. Of a
bow tie with only four vertices one half is lost.

`lastStatus()` reports the last single-polygon call. It returns `exact`, `constrained`, `holes-left-out` for an
unjoined hole, `approximate` when edges were bent or corners cut by force, or `refused` when clipping stalled and
`setForcedCuts(false)` rules both out. Batches do not update this status.
`setConstrained(false)` disables the constrained triangulation. Polygons that would need it are then split into loops at
their crossings, and the last corners are cut by force.

## Speed

These times compare earstrip 0.6.0 and earcut.js 3.2.4 on OpenStreetMap polygons in tile coordinates.
Each entry is the best of seven runs on one thread of an Apple M4 Pro.

| | V8 (Node 26.13.1) | JavaScriptCore (Bun 1.3.10) |
|---|---:|---:|
| 2,018,586 polygons of zoom 13 tiles, `earstrip()`, one call per polygon | 1,158 ms | 1,252 ms |
| the same, all in one `batch()` call | 1,037 ms | 1,085 ms |
| the same, `direct.run()` per polygon, `'strips'` | 1,110 ms | 1,108 ms |
| the same, `direct.run()` per polygon, `'restart'` | 1,208 ms | 1,199 ms |
| the same, all in one `direct.batch()` call, `'triangles'` | 1,022 ms | 1,043 ms |
| the same, all in one `direct.batch()` call, `'restart'` | 1,135 ms | 1,137 ms |
| the same, earcut.js | 4,036 ms | 4,182 ms |
| 56,472 polygons of world map tiles, up to 11,674 holes, `earstrip()` | 365 ms | 336 ms |
| the same, earcut.js | 5,249 ms | 4,175 ms |

`earstrip()` copies the triangle list into a JavaScript array. The direct `'strips'` mode returns the strips as
they are. A batch also saves crossing into WebAssembly for every polygon. In Node, one `batch()` call on the
zoom 13 dataset used 780 MB of WebAssembly linear memory, down from 1,293 MB in 0.5.0. Both measurements
started with a fresh module and include the input and output buffers.

On 1,468 difficult polygons of an older map with unrepaired rings, the [native coverage check](https://github.com/GLMap/earstrip/blob/v0.6.1/BENCHMARKS.md#coverage-on-difficult-polygons)
measured average pixel errors of 0.12% for lists restricted to input vertices, 0.11% for strips that can add
crossing points and 4.70% for earcut.hpp. The reference was the even-odd fill of the rings.

## Other helpers

- `flatten(rings)` turns GeoJSON-style rings into `{ vertices, holes, dimensions }`.
- `shrink()` frees the buffers for reuse inside the module. The WebAssembly memory itself keeps its size.
- `earstrip.d.ts` has the types.

The C++ header the module is built from works natively as well: [GLMap/earstrip](https://github.com/GLMap/earstrip)
on GitHub. How the ears are cut and what each idea saves, step by step:
[Cutting map polygons into triangles](https://globus.software/blog/2026/10/16/cutting-map-polygons/). ISC licence.
