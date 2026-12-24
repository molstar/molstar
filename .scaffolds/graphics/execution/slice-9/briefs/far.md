# Lane FAR: spheres as the far stage of tubes and meshes

**Model**: strong. **Base**: the slice's branch at its last commit. Worked as a thread with the author; mechanical
parts handed to a lane by a brief of their own.

**Why**: a far copy of a cartoon or a surface still draws its triangles or its tube's segments, a few pixels each; as
spheres it draws a fraction of them, through the raster, in the cull that already places it (design 4).

**Read**: design [levels-of-detail.md](../../../design/levels-of-detail.md) 4 and 5; `_spec/levels-of-detail.md` (the
band bullets), `_spec/particle-store.md` (a member's stages in several objects), `_spec/sphere-raster.md`; the
[FADES thread](../threads/fades.md) (bands across objects: modes, `fadeBy`).

**Rescoped on the chain as it is now** (SPHERE-STEP, LADDER-RETIRE, FADES):

- Each stage starts at its own error's distance (a level's spheres the pixel size across), not a ladder's boundary: a
  far sphere stage starts where its spheres' error, the tube's or mesh's sampling against them, is the pixel size.
- A member's stages across objects exist (EXTRAS): a far sphere stage is one more stage, drawn by the store's sphere
  object, picked once a copy.
- The hand-off is a band like any other across objects: the near side's mode its own (a surface dithers, a tube or
  mesh may), the spheres' `none` or `size`; no new fade mechanism.

**Items**, in order:

0. **Spheres the anchor, surfaces by wants** (the author: "when a model has only far instances its normal geo should
   not yet be created"): a member's anchor, its always-made stage, is a sphere stage of the target's sites (or a
   tube's points), never its coarsest surface; every surface level made by wants, the coarsest too, the spheres
   standing in until it is. Why: an anchor surface a target is made at load for every target, too much for a whole
   cell's (yeast's) targets: blob surfaces made on the CPU (no GPU path) never finish; Gaussian ones on the GPU take 45 s
   and 4 GB more than spacefill. First: reproduce it, the anchor's cost measured.
1. **The raster's buffers released**: they only grow today (`sphere-raster-pass.ts`); shrunk where their need stayed
   below a share for a while, never every frame. First: far spheres of every kind raise the raster's peak.
2. **Tubes' far stage**: spheres at the tube's control points, its width their radius, at a stride by the chain's step
   (7); in the target's frame, instanced per copy as a sphere target's stride, a record in the store's sphere object.
3. **Meshes of particles**: the target's own sphere stages past the mesh's last level (the sites it was made of).
4. **Meshes without particles** (shapes): a sphere tree made once a target, cut at 1, 4, 16 spheres, matched by mean
   projected area, never by the reach.
5. **The one sphere a copy**: the coarsest stage of every kind, by projected area.
6. **Markers, picks and colour**: a far copy marked and picked as the store's now (its own group and slot); a copy's
   own colour from the store's layers, never baked; a coarse stage's colour as a stride's (the open rule stays open).

**Proof**:

- Dawn: a member drawn as a tube near and spheres far (and a surface, and a shape) puts each copy in one region but
  in a band, markers and picks reach it at the far stage; the raster draws the far stage.
- The representative: a scene of thousands of copies of tens of targets (a pack as the store's surfaces and cartoons,
  Mycoplasma's), frame time and primitives by kind, not above the meshes' and tubes' alone; the popping metric along a
  path not above without; images at the default pixel size, by eye with the author.
- Quick tests where a rule is pure (the tree's cut, a stage's start by its error, the buffer's release).

**Not**: fitted clusters (design 3, an option never built here); WebGL (no page store); spheres off the store for
tubes and meshes (the store's path alone).

**Where**: `packages/graphics` (store, stage rows, the raster, targets), `packages/plugin/headless` (tests). Tests the
change reaches, by search, one file at a time with a timeout of 60–150 s; the full suite at the close.

**Report**: what was built by item, what each proof shows and whether it fails without its change, figures, images
sent, what is not tested.
