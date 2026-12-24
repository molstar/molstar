# Lane OFFSTORE-FADES: one object's level bands off the store as in it, on WebGPU and WebGL

**Model**: strong. **Base**: `claude/great-swartz-0a87de` at `3e8e44790` or later (`git checkout -B
lane/slice-9-offstore-fades claude/great-swartz-0a87de`, then `git log --oneline -1`; stop otherwise). The lighter loop
applies ([loop.md](../loop.md)). Beside you: the FADES thread in the main worktree, on an image test of the page
store's `fadeBy` (`packages/plugin/headless/src/_test/webgpu-particle-target-levels.test.ts`); do not touch that file.

**Why**: the FADES thread's band between an object's levels has its fade modes (`dither`, `none`, `size`) and its
`fadeBy` (`instance`, `group`, `fragment`) in the page store only. Off the store a level draw's band always dithers by
the instance, ignoring `LodLevelsValue.fadeMode` and `fadeBy`; on WebGL there is no band between levels at all (an
instance switches at the boundary: `webgl/shader/chunks/assign-lod-factor.glsl.ts`, `cull_level_instance`). WebGL has
no page store (no compute), so a particle target's levels on WebGL are this path. The author: "Yes, hand to a lane".

**Read first**: [threads/fades.md](../threads/fades.md) steps 3, 5–7 and its Decisions; `packages/graphics/_spec/
levels-of-detail.md`'s band bullets; the store's side as the precedent (`gl/webgpu/shader/chunks/level-dither.wgsl.ts`:
`levelFadeCode`, `isOtherLevel`, `levelSizeFactor`, `level_band_wgsl`; `paged-cull.wgsl.ts`' `pickStage`,
`levelSideFade`); off the store: `gl/renderable.ts` (a level draw's `uLod` = level min, max, band share, scale; the CPU
cull's level picks), `gl/webgpu/shader/chunks/varyings.wgsl.ts` (`cull_level_instance_wgsl`, `assign_lod_factor_wgsl`),
`material.wgsl.ts`, the GLSL twins under `gl/webgl/shader/chunks/`.

**Items**, a commit each, each test failing without its item:

1. **The band between levels on WebGL**: a level draw keeps the band before its boundary and the previous level keeps
   it too, dithered as complements by the same threshold matrix and the same `t` as WebGPU's (a GLSL twin of the
   dither chunk, `isOtherLevel`'s rule). Proof: a native-`gl` test where a mesh's (or surface's) instance in a band is
   drawn by two levels' draws, each pixel by one (the drawn count as one level's, both levels' parts above 10 %).
2. **Fade modes off the store, both backends**: a level draw's side of a band follows its levels' `fadeMode`: `dither`
   as now, `none` drawn whole, `size` spheres scaled by `t` (in, `t`; out, `1 − t`), meshes and tubes as `none` (as in
   the store). Carried as the store does it where you can (one rule, `levelFadeCode`'s codes); where only a define fits,
   a define. Proof: per mode a Dawn and a native-`gl` case (`none`: the whole object's pixels; `size`: a sphere's
   covered pixels shrinking across the band).
3. **`fadeBy` off the store, both backends**: `group` takes `t` at each sphere's centre (spheres) or the group's (a mesh:
   per fragment, as in the store), `fragment` at the fragment's distance; `instance` (the default) as now. Only
   programs whose levels ask for it carry the code (a define), so `instance` pays nothing. Proof: a large instance
   across the band whose near and far parts show different levels by part and one level by instance, on both backends.
4. **The spec**: the levels spec's band bullets say off the store and WebGL, one line each.

**How**: reuse the WGSL chunk's functions and constants by name in GLSL; no second encoding of the codes. Keep the
per-instance distance as it is (the shared distance between one object's levels is a separate item). No change to the
page store's cull.

**Where**: a worktree on `lane/slice-9-offstore-fades`. Headers: `@author Alexander Rose <alexander.rose@weirdbyte.de>`
if missing, year range to 2026. Never stage `pnpm-lock.yaml`, `packages/*/package.json`, `.v6/`,
`packages/graphics/TODO.md`, `.scaffolds/`. No network. Format and lint only the files you change.

**Checks**: only the test files your change reaches, by path, one Dawn file at a time with a 150 s timeout
(`pnpm test:native -- webgpu <file>`, `pnpm test:native -- medium <file>` for native `gl`); the quick lane for
`packages/graphics/src/gl`. Never the whole suite.

**Stop only** for a public API change, a loosened check, a refused step, or a choice between two designs: report it.

**Report** (under 500 words): commits; each proof and that it fails without; test files run with exit codes; what is
not shown; trade-offs with a recommendation.
