# Lane REVIEW-OCTAHEDRON: a fresh review of a cartoon target's far octahedron

**Model**: strong. **Base**: the checkout, uncommitted on `6bb577a4f` (`git diff HEAD -- <file>`; new files read whole).
Other threads' changes are in the same tree, some in the same files (both merged cullers): only the octahedron's are
judged. Read only. Bugs and blocking risks first; nits in one closing line.

**Files**: in `packages/graphics/src/`: `geo/geometry/tubes/{tube-octahedron,tubes}.ts`, `gl/quad-indices.ts`,
`gl/webgpu/render-item.ts`, `gl/webgpu/shader/tubes.wgsl.ts`, `gl/renderable/{merged-culler,merged-paged-culler}.ts`,
`repr/structure/visual/polymer-trace-tube.ts`, `repr/particles/representation/target/{cartoon,params}.ts`; the tests
`geo/geometry/_test/tube-octahedron.test.ts`, `repr/particles/representation/_test/target-structure.test.ts`,
headless `webgpu-tube-levels.test.ts`.

**Read**: `packages/graphics/_spec/levels-of-detail.md` (its tubes' part), as claims to test.

**Items**:

1. **No copy missing, not for a frame, nor drawn twice outside a fade**: a target with one point, few points, collinear
   or coincident ones, no trace; a start below or above the strips'; the option or the tolerance changed, tolerance 0.
2. **The extra first point**: everything that counts, indexes or bounds a tube's points (groups, picking, marking,
   colors, sizes, transparency, clipping, bounding spheres, size classes, exports, other users of the same builder):
   off by one, or the hidden point read. Structures' own cartoons unchanged, WebGL's path too.
3. **The index pattern and records**: first index, base vertex and count for every level, at merged objects of several
   targets, on the page store and off it, single and batched; other geometries sharing the pattern buffer unchanged; 16-
   or 32-bit ids; the levels' limit.
4. **The shader**: the octahedron's frame decoded from its data (a degenerate axis, a left-handed transform, a scaled
   one), its winding, normals, depth, shadow, pick and outline passes; the size's floor of a pixel.
5. **The option**: each place that must rebuild or update when it changes.
6. **The tests**: each proves its name; coverage missing for what is found.

**Where**: read and `git grep` only; no edit, no tests, no network, no whole-tree grep of `node_modules`.

**Report** (under 600 words): findings most severe first (severity, file:line, inputs → wrong output, a fix), each
confirmed by its whole path or only suspected; then what is sound.
