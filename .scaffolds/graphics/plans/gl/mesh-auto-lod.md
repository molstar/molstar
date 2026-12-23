# Plan: automatic levels of detail for mesh geometry

## Status

- Built on WebGPU: steps 0 to 5 and 9 (a mesh's levels, one an instance, the cartoon trace's, the fade, levels by
  wants and let go, the trace drawn from control points with a chain's level by its distance), the surfaces' levels
  (Gaussian, molecular, blob: step 7), the particle targets' (blob and Gaussian surfaces, the cartoon, a pack's
  traces), and the trace from control points as the cartoon's trace visual behind `tryUseGpu`, a long chain in
  pieces. What they leave is under Todo. The decisions under Open are the maintainers'.
- Stands on its own: a mesh has no levels today, and this plan builds them from the sphere levels' machinery
  ([screen-space-lod.md](screen-space-lod.md)). It is [mesoscale-lod.md](mesoscale-lod.md)'s Design 9 (mesh levels
  by index ranges) and its Design 1 (one metric) for every mesh, a structure's first; that plan's bands, proxies and
  population lists are not needed for it.
- The mesoscale work that is not merged has its own versions of several pieces here (index-range levels, a
  simplifier, a fade by instance, geometry by wants). Whichever lands second takes the other's (Open).

## Question

A mesh is drawn with the triangles it was built with, whatever its size on screen. What stands in for levels is
`quality: 'auto'`: one segment count or grid for a whole structure by its atom count (`getQualityProps`,
`repr/util.ts`), so 3j3q's cartoon is flat ribbons next to the camera and a small protein's is 256 triangles a
residue a pixel across. Spheres and points have levels by size on screen; meshes, the surfaces made on the GPU among
them, have none.

What gives every mesh geometry levels chosen an instance by its error on screen: CPU meshes, meshes made on the GPU,
and geometry that knows how to build itself coarser (a cartoon, a tube, a sphere, a surface), down to an impostor,
made as wanted and within a budget?

## What exists

| What                            | Where                                                                                | Here                            |
| ------------------------------- | ------------------------------------------------------------------------------------ | ------------------------------- |
| levels of spheres and points    | `geo/geometry/lod-levels.ts`, `LodLevelsValue` (`gl/renderable.ts`)                  | the value extended (Design 2)   |
| a level a draw list or record   | `createSegmentedMdbList` (`gl/renderable.ts`), `merged-culler.ts`, `merged-paged-culler.ts` | reused, a first index added |
| sizes on screen                 | `LodView` (`gl/renderable.ts`)                                                       | reused                          |
| the object's range and its fade | `BaseGeometry.Params.lod`, `dLodFade`, `fadeLod` (`chunks/material.wgsl.ts`, `chunks/fade-lod.glsl.ts`) | reused for the last level (Design 7) |
| sphere and cylinder impostors   | the spheres and cylinders programs (`tryUseImpostor`)                                | left                            |
| GPU surfaces                    | `geo/geometry/arena-surface.ts`, `texture-mesh/`, `gl/compute/marching-cubes/`       | gain levels (Design 5)          |
| `quality: 'auto'`               | `repr/util.ts`                                                                       | replaced where a kind has levels (Open) |
| mesh levels, a simplifier       | nothing                                                                              | new (Design 2, 4)               |
| a fade by instance              | nothing (the object's fade is by fragment)                                           | new (Design 3)                  |
| a structure's geometry by wants | nothing (`units-merged-visual.ts` makes every group's at each update)                | new (Design 8)                  |

- **Levels are the spheres' and the points'**: nested strides of one item array (`LodLevelsValue`: min, max, count,
  scale, stride), by size on screen (`lodPixelSize`, the ranges in Å a pixel). A level draws its first `count`
  vertices; every level starts at the geometry's first vertex. `Mesh` and `TextureMesh` have no `lodLevels`.
- **The choice of a level** is by a sphere's overlap with a level's distance range, not by one distance:
  - CPU (`createSegmentedMdbList`): a cell or a batch of cells is emitted at every level its sphere overlaps; a
    batch within one level at that level.
  - GPU, a merged object from 50,000 instances (`AutoGpuCullingMinInstances`, `base.ts`): `sphereLevels`
    (`gl/webgpu/shader/cell-cull.wgsl.ts`) sets a bit a level the cell's, then the instance's, sphere overlaps; an
    instance is copied into each such level's region; a record a level and segment holds the level's count
    (`merged-culler.ts`). At most 8 levels (`MaxCullLevels`, `cell-cull.ts`), one range list an object.
  - The page store's cull (`merged-paged-culler.ts`): the same records by member and level.
  - Spheres and points drop an item outside the draw's level in the vertex stage (`assign_lod_factor`,
    `chunks/varyings.wgsl.ts`, `chunks/assign-lod-factor.glsl.ts`). The mesh program has no such test: with levels
    as they are chosen, a mesh instance whose sphere straddles a boundary would be drawn at both.
- **`LodView`**: the Å a CSS pixel covers a unit of depth; `getRange` turns a level's range in Å a pixel into
  distances. Orthographic: the one level of the view's pixel size has every distance, the others none.
- **No fade between levels** ([screen-space-lod.md](screen-space-lod.md)). The one fade is the object's range's, a
  4×4 ordered dither by fragment (`fadeLod`), not complementary between two objects. The automatic detail preset
  (`plugin/core`, `representation-presets/auto-lod.ts`) is three representations on such ranges in Å.
- **Structure representations** (`units-merged-visual.ts`): a segment a unit group, an instance a unit, every
  group's geometry made at each update. Merged members share their level ranges (`getMergeLodKey`, `merged.ts`).
- **GPU surfaces**: the Gaussian, molecular and blob surfaces and a volume's isosurface extracted by compute marching
  cubes into pages of a vertex arena (`ArenaSurface`: a page table, a vertex capacity, a drawn count read back),
  drawn by the mesh program through the table (`dIsoArena`), merged by segment with its table's base
  (`uIsoTableBase`, `merged.ts`). One resolution a surface. WebGL2 extracts into textures.
- **No impostor of a mesh**: none baked, no ellipsoid impostor (ellipsoids are meshes, `builder/ellipsoid.ts`).

## Design

1. **One metric: a level's error on screen.** A level has a geometric error `e` in Å: the farthest its surface is from
   the finest's (or the analytic one's). Where a CSS pixel covers `p` Å at an instance (`LodView`), the instance is
   drawn by the coarsest level with `e ≤ τ p`. `τ` in pixels is the one knob (2 proposed). A level's range is
   `e / τ` Å a pixel, a `LodLevelsValue` range as a sphere level's, so the three culls and `getRange` are as they
   are and a change of `τ` rewrites ranges and builds nothing. Why error and not a triangle's size: it is what is
   seen, it is mesoscale-lod.md's Design 1, and a thin cartoon and a round surface then switch where each needs to.
   - **A ladder a geometry kind, not a mesh**: a kind (a visual and its props) declares its errors once, every
     member built to them. Why: members of one merged object share their ranges (`getMergeLodKey`); errors a mesh
     would split a structure's chains into an object each. Kinds differ (below), which costs nothing: they are
     different objects already.
   - **Four levels made** (`DefaultMeshLodLevels`; the culls take eight, `MaxCullLevels`), the finest included. The
     step after the last is another kind (7).
   - What the ladders are (the cartoon's measured, Steps 3; the others estimates from the builders' counts):

     | Kind              | Level 0     | 1           | 2               | 3                 |
     | ----------------- | ----------- | ----------- | --------------- | ----------------- |
     | cartoon           | 8/16, 0     | 4/8, 0.5 Å  | 2/4, 0.8 Å      | 1/2, 2.1 Å        |
     | Gaussian surface  | its grid, 0 | twice, 1 Å  | four times, 2 Å | eight times, 4 Å  |
     | a simplified mesh | as built, 0 | 0.5 Å       | 2 Å             | 8 Å               |

     A cartoon's error is its profile's corners (by the profile's half width: 0.3 Å at 8 radial segments, 0.7 Å at
     2, a ribbon) and its curve cut to chords (1 Å at one segment a residue, under 0.2 Å from two). At 720p and
     45° and 2 pixels its finest is drawn to about 215 Å, its 4/8 to 345 Å and its 2/4 to 920 Å.

2. **A level a range of the mesh's indices.** A level's vertices and indices are appended after the finest's in the
   mesh's own buffers, a level a first index and a count (`LodLevelsValue` gains `first`; `Mesh.lodLevels`, the
   mesh schema's `lodLevels`). The CPU lists and the two cullers' records take a level's first index beside its
   count. A level that would keep most of the one before's triangles is that one's range: a level may alias
   another, which is also what a level not made yet is (8). Why in one mesh: a level then costs no object, no
   instance data and no cull of its own (mesoscale-lod.md Design 9).

3. **One level an instance, by one distance, faded.**
   - **By one distance, its bounds' nearest point's** (the centre's less the radius, at least 0), not by a sphere's
     overlap with the ranges. Why the nearest and not the centre: the error bound (1) has to hold for the part next
     to the camera; by the centre a chain 250 Å across is a level too coarse where it is looked at. So a large
     instance near the camera is at its finest whole, which is what pieces (4a) are for. The vertex stage is the
     rule: a mesh or cylinder instance whose distance is outside the draw's level range is dropped (`uLod` holds
     the level's range for a level's draw). The culls stay conservative, on the CPU by cell and on
     the GPU by an instance's sphere (it is in two levels' lists across a boundary: a kernel that wrote one would
     have to round as the vertex stage does, or the instance is in neither). Why in the shader: one rule for the
     CPU and the GPU cull.
   - **The fade, by instance**: over a band before a boundary an instance is in both levels and a fragment is kept
     by one threshold of the 4×4 order against the instance's `t`: the finer side below it, the coarser from it on,
     so every pixel is drawn once, in every pass, the pick's too (mesoscale-lod.md Design 3). `t` from the instance's
     distance in the vertex stage, each instance its own part of the band by a hash of its centre, no timer. Only
     instances inside a band draw twice. The band's width a share of the boundary's distance, by eye.
   - **Orthographic**: every instance has the view's pixel size, so one level for all and the whole object switches
     at a zoom. The fade then runs on the view's pixel size in the distance's place, an instance's own part of the
     band kept: instances switch one after another over a zoom band, not in a frame.

4. **Where levels come from: a provider a geometry kind.**

   ```ts
   interface GeometryLevels<G extends Geometry, S, P> {
     /** the errors (Å) of levels 1.., ascending, at most three: one list a kind and props */
     errors(props: P): readonly number[];
     /** level `j` of `source`, within `errors[j - 1]`; undefined: the level before stands in */
     create(ctx: VisualContext, source: S, level: number, props: P, existing?: G): G | Promise<G> | undefined;
     /** about its bytes, before it is made: the budget's (8) */
     estimate?(source: S, level: number, props: P): number;
   }
   ```

   A builder offers one (a units mesh builder's `levels` is the first, synchronous and made with the finest: Steps
   3; the shape and volume visuals likewise). Three makers:
   - **Rebuild** (a): the kind built again from its source at coarser parameters. Cartoon and tube: fewer linear
     and radial segments (`createPolymerTraceMesh`'s own props). Sphere and ellipsoid meshes: a lower `detail`. A
     CPU surface: a coarser grid. Why first: measured (Steps 0) 1 to 2.4 ms a chain a level against 91 to 142 ms
     simplified, a ribbon keeps its width, and every vertex has its true group.
   - **Simplify** (b): any closed CPU mesh without a provider of its own (shapes, an imported mesh): edge collapses
     by quadric error, stopped by the error and returning the one reached. New; in slices or a worker: 140 ms a
     47 k triangle surface (Steps 0).
   - **GPU** (c): a surface extracted again at a coarser grid (5).
   - **Who owns the error**: the provider. It declares the ladder and must meet it; the mechanism owns `τ`, the
     ranges, the cull and the fade, and never looks inside a level.
   - **Groups, picks, marks, colours**: a level's vertices carry groups of the finest's group space (rebuilt:
     their own; simplified: the vertex they came from; GPU: the field's id at the vertex). A pick is object,
     instance and group, so a loci is the same at every level, and colours, markers and layers by group or by
     instance hold for all of them. Two limits:
     - data by vertex (colours smoothed by the segment, `processValues`; layers of vertex granularity) is by vertex
       index: a level's appended vertices need theirs. Kinds with such data take levels only once their data is
       written for the appended vertices too, or is by grid (`tColorGrid`);
     - a group with no vertex at a level shows no mark there (a surface at 8 Å has a triangle to five atoms:
       Steps 0). A cartoon keeps a ring a residue at every level.

   **4a. Levels within a unit: pieces.** A chain can be large against its distance (a ribosome's 23S: about 3,000
   residues, some 250 Å across; from its edge at 720p and 45° a pixel covers 0 to 0.3 Å over it, the whole of a
   cartoon's ladder: estimates). What takes a level is then a piece, not the unit.
   - **A piece is a segment**: a unit group's geometry in several segments of its merged object, each its own
     bounds, level ranges and draw records, chosen and faded as an instance is (3). A cartoon's pieces are runs of
     residues (a few tens: Open), a GPU surface's its bricks (5). Groups, picks and marks are the unit's as before:
     a piece only says which indices are drawn. Why segments: the culls, the records and the wants (8) are by
     segment already; nothing new but more of them (3j3q at 32 residues a piece: about 10,000 for 1,356).
   - **Only where it pays**: a unit under a size stays one piece (most chains; 3j3q's are 231 residues).
   - **By wants too** (8): the near pieces of a large chain are made fine, not the chain.
   - **Where two pieces of different levels join**: a cartoon's rings are at the same places along the trace at
     every level, so two pieces meet on a ring, one with twice the other's sides. With radial counts that nest (16,
     8, 4, 2: every coarser vertex one of the finer's) what is left open is slivers between the two polygons, as
     wide as the coarser level's error, so under `τ` pixels. A stored piece cannot close them: it does not know
     its neighbour's level. Left as they are and judged by eye, or closed exactly by the refinement at draw time
     (6), where a span reads its neighbour's level and ends on the coarser ring.
   - **Not for a simplified mesh**: pieces of an arbitrary surface with joins that hold are clusters with locked
     borders, another project. A large unit's surface goes by bricks (5).

5. **Meshes made on the GPU: a coarser grid a level.** A level is its own arena surface: the field at twice, four
   and eight times the spacing, marching cubes on it, no readback but the count's.
   - **Why not a GPU simplification**: every arena surface comes from a field (Gaussian, molecular, blob, a volume);
     extracting at a coarser grid is the code that exists, and vertex clustering in a kernel would give no better.
     Why not the volume's own levels: the same thing for a volume's isosurface (a pyramid of the grid, an eighth
     each), and the atoms' fields are cheaper made coarse than filtered down.
   - **Drawing**: a segment's table base becomes one a level (`uIsoTableBase` a level in the segment data), the
     record's count the level's. `TextureMesh` gains `lodLevels`.
   - **Cost** (CPU builder, Steps 0; the GPU's to measure): triangles fall 4.4 to 5.7 times a doubling, so the three
     coarser levels are 28 % of the finest's triangles. In the arena a surface takes at least a page of vertices and
     one of triangles (512 or 4 K vertices: [merged-arena-surfaces.md](merged-arena-surfaces.md)), so a small unit's
     far levels are a page each whatever they hold: to measure at 1,356 units. Build: a level's field has an eighth
     of the cells.
   - **Levels inside one surface, by brick** (a structure's surface made whole, a large unit, a volume's
     isosurface: one instance, so a level for it whole helps only where all of it is small). The fields are in
     bricks already ([sparse-band-grid.md](sparse-band-grid.md)): a brick takes its grid by its own distance (the
     metric of 1, the brick's nearest point), full near the camera and twice, four, eight times the spacing further off,
     and is extracted again where its level changes (an extraction is a compute pass, not a build on the CPU).
     - **Not in the vertex stage**: marching cubes there is every active cell drawn as 15 vertices that read the
       cell's eight corners each frame and each pass, with the field and a list of active cells kept resident.
       Extracting a brick again as its level changes costs once.
     - **Neighbours differ by one level at most** (a brick's level raised to its finer neighbour's less one), and a
       coarse grid's points are points of the fine one with the same values: the field evaluated at them, not a
       filtered pyramid. Else the two surfaces do not meet on the shared face at all.
     - **Watertight: transition cells on the coarser brick's faces** (Transvoxel: a second case table for a face
       with nine samples on one side and four on the other). Exact, no T-junctions, holds for transparent, clipped
       and exported surfaces; it costs a second table and kernel path and a brick's extraction again where a
       neighbour's level changes.
     - **Cheaper first: no stitching, the dither** (3). Bricks overlap by a coarse cell and each fragment in the
       overlap is one brick's by the order's threshold against its distance. No hole is seen and nothing new but the
       overlap; not watertight (a transparent or exported surface shows the seam), and the two surfaces are apart
       by the coarser's error there. Skirts hide cracks the same way and are worse lit.
     - **Where it pays**: a camera inside or next to one large surface. 3j3q's Gaussian surface as one at 1 Å is
       64 M triangles (Steps 0); a volume's finest grid is its data's, so it gains only past what draws today.
       A large chain's own surface (a ribosome's RNA) the same. Small units apart need none of it: they do not
       join, and take a level whole.

6. **Refining at draw time: worth a prototype for swept shapes, not for the rest.**
   - **What it is**: a tube or a cartoon drawn from its control points (a position, a frame and a size a residue),
     not from stored vertices. An item is a residue's span, its vertices a grid of `L × R` quads by the vertex
     index (as a sphere is a quad by its index: `getLodItem`), the vertex stage evaluating the spline and the
     profile at the grid's point. A level is a segment count: a draw's count and one uniform. No hardware
     tessellation: neither WebGPU nor WebGL2 has tessellation or geometry stages.
   - **Why it could be high quality**: geometry is a few tens of bytes a residue whatever the segment count (3j3q's
     313 k residues about 15 MB, an estimate, against 46 M vertices at 8/16: Steps 0), so near chains can be drawn
     at 18/36 and far ones at 1/2 from the same data, nothing built or uploaded as the camera moves, no budget, no
     wants.
   - **Normals** from the frame and the profile's derivative: exact, no faceted shading at any level.
     **Silhouettes** are still polygons: the error ladder (1) bounds them as for a rebuilt level. **Cracks**: a ring
     shared by two spans has the same `R` where both are one level. Where a chain has pieces (4a) a span finds its
     neighbour's level as its own (the same distance rule, two more fetches) and ends on the coarser ring: its
     vertices between the coarser's are moved onto them (nested counts), so the join is closed with no table and
     no second strip. Between chains there is nothing to join. **No fade needed** between its levels: every level's vertices
     are on the true surface. **Picking**: the group is the residue, from the item's index.
   - **Cost**: the spline and the frame a vertex (four fetches and the profile) in place of a fetch: more a vertex,
     far fewer vertices far away. To measure against the stored mesh at equal counts.
   - **The other routes**: instanced patches (an instance a span) are the same picture with a second level of
     instancing, which the merged objects do not have. A compute kernel tessellating into the arena saves the
     upload and nothing else: the CPU rebuilds a chain's level in 1 to 2.4 ms. Curved triangles over any coarse mesh
     (PN, Phong tessellation) round what is not round: not for surfaces of atoms.
   - **For which shapes**: tubes, the cartoon's coils and helices, ribbons; sheets with their arrows and the
     profiles after. Not spheres and cylinders: their impostors are the analytic surface already. Not surfaces.
     Ellipsoids want an impostor variant of the spheres program, not this.
   - **Recommended**: a prototype for the tube (one profile, no caps) after step 4, judged by eye and by frame time
     next to the rebuilt levels. It would replace the cartoon's stored levels; the level model (1, 3) is the same.

7. **The coarsest level an impostor: a proxy, for being there more than for speed.**
   - **Ball and stick**: its spheres and cylinders are impostors at every distance and its far levels the sphere
     strides. Nothing to add.
   - **Any mesh: a sphere a unit** (its boundary; an ellipsoid of its gyration axes once the spheres program has the
     variant), the unit's colour, made with the representation: a few floats a unit, no build. Another kind, so
     another object, on the object's range (`lod`) meeting the mesh's last level, faded by instance as levels are
     (3). It is mesoscale-lod.md's proxy (Design 5) for a structure's units. What it looks like: a blob of the
     unit's colour, right where a unit is a few pixels and a cartoon thinner than a pixel aliases. When it pays: not
     in triangles (a mesh's last level is tens of them); it pays as the level every unit has from the start, so that
     every finer level can be made by wants (8), and as a far look that does not shimmer.
   - **Baked views** (an octahedron's directions in an atlas): feasible for any render object and the truest far
     look, but an atlas a shape: it pays where one shape has many instances (an assembly's operators), not for
     3j3q's 1,356 different chains. Not planned here (Open).

8. **Levels made as wanted, within a budget.**
   - **What is made at load**: the proxy (7), or without it the coarsest level of every unit (a cartoon's is 3 % of
     its finest's triangles, about a millisecond a chain: Steps 0). Everything finer by wants.
   - **Wants**: a merged object's cull tells its owner the members a view reaches (in the frustum, by their bounding
     spheres) and their distances, where the view changed. The owner takes the level wanted from the distance and
     the ladder, makes the missing levels nearest first in turns of a few milliseconds between frames, and sets the
     member's mesh from the levels it has (a missing level aliases the next coarser made: 2). Let go by level after
     a cooldown and over a budget in bytes, the finest first, what a view reaches kept whatever it takes.
   - **One policy, in a neutral place** (`repr/`, not `repr/particles`): the queue by distance, the turn's time, the
     cooldown and the budget, for any owner of members made late. Why: mesoscale-lod.md's Design 11 wants the same
     for a band's geometry; particle code imports it, never the reverse.
   - **To check before building on it**: that a member's geometry arriving does not lay its merged object out again
     whole.

9. **Backends.** WebGPU first: the level by the distance and the fade in WGSL, the GPU cull's instance kernel, arena
   levels. WebGL2 gets the levels as index ranges on the CPU cull (its lists draw a range already), the level by the
   distance in the GLSL vertex stage, and a hard switch until the fade by instance has its GLSL twin. GPU surfaces on
   WebGL2 stay one level (no arena); their kinds fall back to the CPU mesh's levels where levels are asked for. The
   vertex-stage refinement (6) needs only the vertex index and a texture read: both backends, the control points a
   texture on WebGL2 inside `webgl/`.

## Steps

0. **Is it worth it: measured, on one fast GPU.** A probe (Node, the CPU builders, one run, 3j3q: 1,356 chains, 313,236
   residues, 2.44 M atoms; whole-structure figures scaled from 40 chains for the cartoon and 8 for the surface; the
   simplifier the unmerged mesoscale work's):

   | Cartoon, linear/radial     | Triangles a residue | 3j3q whole | Vertices |
   | -------------------------- | ------------------- | ---------- | -------- |
   | 1/2 (`lowest`: its `auto`) | 4                   | 1.25 M     | 2.5 M    |
   | 2/4                        | 16                  | 5.1 M      | 7.8 M    |
   | 3/8                        | 49                  | 15.4 M     | 10.6 M   |
   | 8/12 (`medium`)            | 192                 | 60 M       | 34 M     |
   | 8/16 (the default)         | 255                 | 80 M       | 46 M     |
   | 10/20 (`high`)             | 397                 | 124 M      | 69 M     |

   | Gaussian surface, grid | Triangles an atom | 3j3q whole | CPU build, a chain of 1,800 atoms |
   | ---------------------- | ----------------- | ---------- | --------------------------------- |
   | 1 Å                    | 26                | 64 M       | 22 ms                             |
   | 2 Å                    | 6.0               | 14.5 M     | 5.8 ms                            |
   | 4 Å                    | 1.2               | 2.9 M      | 1.5 ms                            |
   | 8 Å                    | 0.21              | 0.5 M      | under 1 ms                        |

   | One chain (231 residues, 1,800 atoms)    | Rebuilt          | Simplified to as many |
   | ---------------------------------------- | ---------------- | --------------------- |
   | cartoon 8/16, 59.6 k triangles           | 2 ms             |                       |
   | its 4/8, 2/6, 1/4 (15.1 k, 5.8 k, 1.9 k) | 1.1, 2.4, 1.0 ms | 91 to 142 ms each     |
   | surface at 1 Å, 47.4 k triangles         | 22 ms            |                       |
   | its 2 Å, 4 Å (10.6 k, 2.1 k)             | 5.8, 1.5 ms      | 146 to 166 ms each    |

   The benchmark's cases (`mesh-lod/*`, `MeshLodBaselineCases`: 3j3q, WebGPU, one run a case, a discrete NVIDIA GPU
   of the 40 series; a frame is every pass of the default settings; whole or turning inside the capsid at 0.1 of the
   distance; 1280x720 and 3840x2160):

   | Cartoon            | Frame, whole | at 4K   | inside | inside, 4K | GPU bytes | CPU bytes | Setup  |
   | ------------------ | ------------ | ------- | ------ | ---------- | --------- | --------- | ------ |
   | `lowest` (`auto`)  | 0.41 ms      | 1.18 ms | 0.48   | 1.33       | 62 MB     | 81 MB     | 0.5 s  |
   | `low`              | 1.28 ms      |         | 0.63   |            | 363 MB    | 440 MB    | 1.3 s  |
   | `medium`           | 5.99 ms      | 6.60 ms | 1.09   |            | 1,329 MB  | 1,706 MB  | 3.1 s  |
   | 8/16 (the default) | 5.67 ms      | 6.14 ms | 1.15   | 2.48       | 1,772 MB  | 2,269 MB  | 4.0 s  |

   | Gaussian surface, GPU | Frame, whole | at 4K   | inside | inside, 4K | Arena and fields | Setup  |
   | --------------------- | ------------ | ------- | ------ | ---------- | ---------------- | ------ |
   | 8 Å (`auto`)          | 0.40 ms      | 1.24 ms | 0.71   | 2.25       | 216 MB           | 0.39 s |
   | 4 Å                   | 0.45 ms      |         |        |            | 270 MB           | 0.38 s |
   | 2 Å                   | 1.25 ms      | 2.45 ms | 0.77   |            | 552 MB           | 0.39 s |
   | 1 Å                   | 4.37 ms      | 5.73 ms | 1.96   | 4.29       | 1,724 MB         | 0.52 s |

   GPU bytes are the vertex and index buffers, CPU bytes the geometry kept beside them; setup is the
   representation, its upload and the first frame. `medium` and the default are within one run's noise of each
   other.

   What it says:
   - **Memory and load are the limit on this GPU, not the frame.** The default cartoon whole is 80 M triangles in
     1.8 GB of buffers and 2.3 GB beside them, 4 s to set up; the surface at 1 Å is 1.7 GB. Its frame is under 7 ms
     at 4K. With levels the near chains get 60 k triangles each and the rest stay at 1.25 M and 62 MB in all.
   - **The frame is the limit on a weaker GPU and at 4K.** Whole, the frame is the vertices' (the default's 5.7 ms
     is 5.3 ms of GPU time; 4K adds 0.5 ms to it), so it goes with the triangles: 14 times `lowest`'s here, and as
     many times on a GPU where `lowest` is already a few milliseconds. Not measured there: the
     maintainers' word that frames are the issue on weaker GPUs and at 4K. Inside, the cull leaves a fraction and
     the pixels count (the default's 1.15 ms is 2.48 at 4K, the surface's 1.96 is 4.29): levels take triangles from
     the far side of that view, not pixels.
   - A kind's three coarser levels add 38 % (cartoon) and 28 % (surface) to its finest. Rebuilding is 60 to 100
     times faster than simplifying. A surface's build on the GPU is not what a level costs: 1,356 at 1 Å in half a
     second.

   So go on: the default cartoon whole is over many GPUs' memory, and its frame over a budget on the weaker ones (not
   measured, see above).
1. **A level a range of a mesh's indices** (2): done. `first` in `LodLevelsValue` (in indices, as its count) and
   `ranges` (each level indices of its own: drawn by its range without an instance grid too, a part of the merge
   key); `Mesh.lodLevels` and `setMeshLodLevels` (`mesh-levels.ts`: coarser
   meshes with their errors appended, the ranges the errors over the tolerance, a level of no fewer triangles the
   one before's range); the mesh schema; the CPU lists (`createSegmentedMdbList`) and the two cullers' records.
   Tested: the lists' ranges, and a two-level mesh drawn near and far on WebGPU as its finest and its coarse level
   alone, unmerged, merged on the CPU cull and on the flat GPU cull (`webgpu-mesh-levels.test.ts`). Left for the
   steps after: the paged cull's
   records are written, not drawn in a test (no mesh is paged); what reads a mesh's triangles whole (an export,
   `Mesh.uniformTriangleGroup`) reads every level's (to check where step 3 sets levels on a visual's mesh); WebGL2
   not run (step 10).
2. **One level an instance** (3, without the fade): done for meshes. The mesh vertex stage (WGSL and GLSL) drops an
   instance of a level's draw whose bounds' nearest point is outside the level's range (`uLod`); the lists stay by a
   sphere's overlap, so an instance across a boundary is in two and drawn by one. Where no view chooses, every
   level's draw of every instance. Tested on WebGPU: the boundary across the instances draws the finest alone,
   unmerged, merged on the CPU cull and on the GPU cull (it fails without the test in the vertex stage). The GPU
   cull's instance kernel writes such an instance into the list of its nearest point's level alone
   (`nearestLevels`, where the levels are index ranges: `uLevelRanges`), with a hair either side of a boundary
   (a thousandth of the distance: the kernel's distance does not round as the vertex stage's, and an instance in
   neither list would not be drawn), where it is in both as before. No test reads the lists' counts: the images'
   alone. Not done: cylinders (no levels yet); the GLSL not run (no WebGL context here: step 10).
3. **The provider and the cartoon's** (4): done for the cartoon's trace. A mesh builder's `levels`
   (`UnitsMeshLevels`: `errors(props)` and `create(…, level)`, synchronous; made with the finest by
   `UnitsMeshVisual`, every level at load) and the trace's (`PolymerTraceLevels`: the segments halved a level, the
   radial ones even; `getPolymerTraceError`, fitted to the largest distances measured both ways between builds, a
   quarter over them). The parameter is the trace's own (`lodTolerance`, pixels, 0 off, the default): the other
   meshes have no levels to turn on. Tested: four levels, every residue in each, each within its error of the
   finest (1crn); on WebGPU each level's image, and the coarsest's picks and selected image, are those of a cartoon
   built at the level's segments. Measured (3j3q, default segments, WebGPU, one run a case, the fast GPU):

   | View                   | No levels | Levels, 2 px | `lowest` |
   | ---------------------- | --------- | ------------ | -------- |
   | whole, turning         | 5.48 ms   | 0.70–0.74 ms | 0.64 ms  |
   | whole, still           | 5.43 ms   | 0.64–2.33 ms | 0.41 ms  |
   | whole, still, 4K       | 6.14 ms   | 1.78 ms      | 1.18 ms  |
   | from inside, turning   | 1.15 ms   | 1.02 ms      | 0.48 ms  |
   | from inside, 4K        | 2.48 ms   | 3.58 ms      | 1.33 ms  |
   | GPU buffers            | 1,772 MB  | 2,502 MB     | 62 MB    |
   | CPU geometry           | 2,269 MB  | 3,017 MB     | 81 MB    |
   | setup, representations | 4.0 s     | 4.4 s        | 0.5 s    |

   The whole of it turning is at the `lowest` cartoon's frame, near chains at the default segments: the step's aim.
   Open from it:
   - **A still view is 0.64 or 2.3 ms, run by run** (five runs: two slow). Not understood; turning (a cull a
     frame) it was fast four times of four. Guessed, not shown: a still frame replays the draw of before the GPU
     cull is ready, every level of every instance, the vertex stage dropping all but one.
   - **From inside at 4K it is slower with levels** (one run each; not repeated).
   - **Memory and setup are up by a third**: every level is made at load (step 5 makes them by wants).
   - The cartoon's other visuals (gaps, nucleotide blocks and rings, direction wedges) and the tube have no levels.
   - A size theme other than 1 scales the profile's error and is not in `errors` (the props alone).
   - A change of the tolerance builds the meshes again (it need only write the ranges).
   - A unit left out by `unitKinds` has an empty mesh without levels: not merged with the others'.
4. **The fade between levels**: done on WebGPU for a perspective view. Over the last tenth of a boundary's distance
   (`MeshLodFade`, `LodLevelsValue.fade`) an instance is drawn at both levels: a level's range, for the culls and its
   draw, begins that band early (`LodView.getRange`), the draw's `uLod.z` holds the band's share, the mesh vertex
   stage gives the instance's place in the band flat to its fragments (`vLevelFade`) and a fragment is kept by one
   threshold of the 4×4 order (`fadeLevel`), in every pass. The band is before the boundary, so the coarser level is
   drawn up to a tenth early: over the tolerance by that share at most. A test: in the band, of two pixels of the
   same threshold where one level alone covers each, one is drawn (unmerged, the CPU cull, the GPU cull). 3j3q at
   the default segments with levels, turning: 0.5-0.9 ms a frame over four runs (one at 2.2 ms), as before the fade.
   Left:
   - **Revisit whether the fade is worth it**: it may go again (a switch moves a surface by the tolerance at
     most); decide by eye in motion before building on it.
   - **The width by eye in motion**: a tenth is picked, not judged; a still from inside 3j3q shows no pattern.
   - **Orthographic**: every instance switches at one zoom, without a fade (the range there is all or nothing).
   - **No part of the band an instance by a hash**: the distance alone places it.
   - **WebGL2**: a switch at the boundary (the GLSL vertex stage reads the band from `uLod.z`), not run.
   - **A solid interior's mark pass** returns before the fade: a faded fragment still marks the stencil.
5. **Levels by wants** (8): the first part done, behind the cartoon trace's `lodOnDemand` (off by default). A merged
   units visual makes a group's mesh from its coarsest level on (`UnitsVisualGeometryBuilder.levelsOnDemand`,
   `createGeometry`'s `finest`; `setMeshLodLevels`' `standsFor`: the made level in the missing ones' ranges, the
   ranges and so the merge key as with every level); the merged object's cull tells the members a view wants finer
   and the level (`MergedWants`, by a member's nearest point, in the frustum and the object's range); the visual makes
   them nearest first in turns of 6 ms between frames and tells what draws it (`Representation.setObjectsChanged`,
   the canvas adds it again). 3j3q at the default segments, WebGPU, one run:

   |                                     | every level at load | by wants   |
   | ----------------------------------- | ------------------- | ---------- |
   | representations (benchmark setup)   | 4.0-5.0 s           | 0.4 s      |
   | GPU attributes and elements at load | 2,502 MB            | 62 MB      |
   | vertices at load                    | 69.2 M              | 2.5 M      |
   | vertices after a look around inside | 69.2 M              | 19.5 M     |
   | the view from inside settled after  | none                | 2.0 s      |
   | a turn making levels, with its frame | none               | 15 ms      |

   A turn was 175-480 ms at first, growing with what was made (the view from inside settled after 18 s): a member's
   mesh of another size laid its merged object out whole, and the object's normals were encoded again whole. Now:
   - **Appended** (`appendGeometry`): a member whose vertices and indices alone are of other counts by a level its
     owner made (`MergedWants.made`) goes at the ends of the vertex attributes and the elements, its part before
     unused; laid out whole where the appended draw over half of all or the unused over half the used. Not for an
     owner's other updates (a quality set chain by chain would hold up to half again: 3j3q at `high` over a buffer's
     2 GB), a layer by vertex, an arena surface.
   - **The encoded normals extended** as their source (`octNormalsCell`), the added parts alone encoded.
   - **An array out of its range copied on the GPU** into a larger one (`updateGPUData`), not uploaded again (a spike
     of 75-145 ms each time the room ran out); the room at most 4 M elements more.
   - What is left of a turn: the 6 ms of making (the mesh builder, 422 chains in 125 turns) and about 4 ms of its
     frame (the parts' uploads, the cull's lists again). The median is the timer's 15 ms tick in Node; no turn over
     32 ms but a view's first (58 ms).

   - **An update that makes a group's geometry again** (a quality set) makes its coarsest level alone, the finer ones
     as wanted after: at the level a group held, the update's time grew with what the views before had made (6 s in
     the viewer for 3j3q set to `high`, then a frame of 2 s laying out and encoding all of it). 3j3q from inside set to
     `high`, headless: 1.7 s and a frame of 183 ms, now 1.2 s and 50 ms. What is left is every chain's trace walked
     again on the CPU (1,356 chains, 0.9 s), whatever the level: not less without the levels made on the GPU.

   - **A level of ribbons draws no back faces** (`MeshLodLevel.flat`, a cartoon's levels of two radial segments): a
     ribbon is two strips back to back, each side a front face, and a double sided mesh (the qualities from `medium`
     on) culls nothing, so a strip's back showed in the interior color where it was drawn first. The level's scale
     below 0 tells its draw (a merged member's by its segment row), the fragment stage discards. WebGPU alone: on
     WebGL2 such a level still shows the interior color.

   - **Levels let go** (`lodMemory`, MiB of a visual's geometry to keep with a finer level than the coarsest, 128 by default, 0 for all): the cull tells
     the level a view draws of every member in it that wants a finer one or holds one (`MergedWants.want`), the visual
     notes the finest told lately. Over the memory, a turn first makes the segments again without the levels no view
     drew since a second before the last needs told, the longest unused first; what a view draws is kept whatever it
     takes. In the merged object a member placed again takes the smallest part left free that it fits and uses half
     of at least, before the ends (`freeParts`); laid out whole only where more would be unused than used. 3j3q from
     inside, turned around twice by 45° steps, measured with 256 MiB of all its geometry (the coarsest levels 94 of them, counted then; about 160 by the count now; headless WebGPU, one run): 6.8 M vertices held where all
     kept is 16.3 M and growing, the arrays 10.4 M and no longer after the first turn around, no frame over 27 ms.

   Left:
   - **Per level, the finest first**: a segment let go goes to the level a view drew lately, or the coarsest, at once.
   - **Let go is a rebuild** of the coarser levels on the CPU (about a millisecond a chain), 2 ms a turn: a view
     settles in 0.9 to 1.5 s where it took 0.5 to 0.9 s. Cutting the finest level off the mesh's arrays would cost
     less.
   - **A still view is asked again** by a value of its object advanced a second after it drew a segment coarser than
     held (a recorded frame culls nothing, so tells no needs): one frame more, only where over the memory to keep.
   - **The policy in a neutral helper** (the queue, the turn, the budget): in the merged units visual for now.
   - **A still image** (an export) primes its view, waits for what it wants, then renders once
     (`levels-of-detail.md §5`).
   - **Per-group visuals** (not merged) and builders that smooth or batch on the GPU make every level.
   - **Made on the GPU**: a kind whose levels a compute pass makes (the GPU surfaces: all 1,356 of 3j3q at 1 Å in half
     a second, step 0) needs no CPU turn; the cartoon's 6 ms a turn is the CPU builder's. Whether levels by wants are
     for those kinds alone is open.
   - WebGL2 not run: an extended array past its buffer there uploads whole.
   - Whole, 3j3q wants nothing finer than the coarsest: 0.42 ms a frame, 62 MB.
6. **The simplifier**, by error, and shapes with levels. Done: a level's reported error under its ladder's on the
   test meshes.
7. **GPU surfaces** (5): done for the Gaussian and the molecular surface a unit (`lodTolerance`, 0 and off by
   default; `lodMemory`).
   A level is a surface of its own at twice, four and eight times the grid's spacing (up to 8 Å), and a units
   representation of its own (`UnitsLevelsRepresentation`, `getSurfaceLevels`). Not the table base a level of 5:
   nothing in the merged arena path changed. A level's error is taken as half its grid's spacing (picked, not
   measured).
   - **By wants**: the coarsest level is made of every unit, a finer one of the units a view draws within its
     distances (`UnitsRepresentation.setUnits`: a filter on the same structure, the kept units' segments untouched).
     The coarsest level's cull tells each drawn unit's level (`MergedWants.levels`, `UnitsView`); a turn between
     frames gives the levels their units, nearest first, a few a turn (the finest level's 4, a coarser one's 8 times
     as many each: picked).
   - **No hole**: a level's geometry carries its range and the one before it, their counts a unit's switches
     (`applySurfaceLevel`, `setSurfaceLevelDrawn`). A unit is drawn at the level of its distance once that and every
     coarser level of it are extracted (`ArenaSurface.extracted`), till then the finest of the coarser ones in its
     place. So a unit a level holds is held by every coarser one.
   - **Let go**: over `lodMemory` (MiB of the finer levels, 256 by default, by the arenas' bytes) the levels no view
     drew for a second are dropped, the longest unused first, a unit's finest first; a still view is told again
     after the second.
   - **Marks** set before a level is given a unit are applied to it then (a log of the marks, cleared by a mark of
     all).
   - **No frame held**: a commit of what a representation changed alone holds no frame for pending work
     (`Canvas3DRepresentationsHost.objectsChanged`); before, a fifth of the frames of a turn of the view were held
     for the extractions.
   - **A member change costs the members changed**: the bounding sphere of a merged object unites its members'
     cached extents (`BoundaryHelper.getSphereExtents`, `includeExtents`: 19 ms a union of 300 members before).

   Headless tests: each level seen from its distance is the surface made at that grid alone, from far to near and
   back (1crn); near chains finer than far ones (1tup); the finer levels let go over the memory and made again,
   marked as marked before.

   3j3q at 1 Å, tolerance 2, WebGPU, one fast GPU (by wants: the median of 3 runs after 2, the view turning, so
   levels made while measured; the others one run):

   | View               | By wants | Every level made | 1 Å for all | 8 Å for all |
   | ------------------ | -------- | ---------------- | ----------- | ----------- |
   | whole              | 0.47 ms  | 0.45 ms          | 4.37 ms     | 0.40 ms     |
   | from inside        | 1.37 ms  | 2.59 ms          | 2.04 ms     | 0.71 ms     |
   | from inside, 4K    | 3.70 ms  | 4.96 ms          | 4.30 ms     | 2.25 ms     |
   | the representation | 0.34 s   | 1.25 s           | 0.4–0.5 s   | 0.39 s      |

   Storage buffers, headless (another harness than the table's, once the extractions' own buffers are freed): 27 MB
   at 8 Å for all, 1,955 MB at 1 Å for all; by wants 424 MB after four views from inside 45° apart (242 MB of
   finer levels by the arenas' bytes, under the 256 to keep, so nothing let go), about 390 MB with 64 MiB to keep.
   A view from inside turned by 45° settles in 1.1 to 1.3 s, its longest frame 12 to 16 ms on the CPU, none held.

   The molecular surface by the same (`SurfaceLevels`), 3j3q at 1 Å, tolerance 2 (the median of 3 runs after 2): the
   whole of it 0.42 ms by wants, 3.64 ms at 1 Å for all; from inside 1.80 ms and 1.71 ms (bound by pixels: no gain);
   storage buffers, headless, once settled 386 MB after four views from inside and 1,859 MB at 1 Å for all (at most
   1.6 GB and 3.3 GB while the fields' own buffers live). Its first frame is not later by wants: the benchmark's first-frame time (0.8 s, 0.5 s at 1 Å
   for all) waits for the work pending, the first levels made with it; 0.47 s at a tolerance no unit is refined at.
   No draw is skipped for a level's first object (the levels' pipelines the coarsest's).

   - **The grids from the quality, the finest by what a unit near a view affords.** The levels' grids are those of
     the quality's grid (`getSurfaceLevelResolutions`; before, of the `resolution` given whatever the quality: with
     any quality but `custom` every level came out at the quality's one grid), each level's representation given its
     grid as it is (`custom`, the quality's other props with it). With a quality given: from its grid to 8 Å. With
     `auto` (the quality by the structure's size): from `AutoFinestResolution` (0.5 Å) to that quality's grid, what
     the whole structure affords; that grid alone where it is not twice the finest's. A grid at least twice the
     spacing of the one before, four at most (0.5 Å: 0.5, 1.26, 3.2, 8; the steps wider than twice past a ratio of
     eight). A turn makes by the grids' cells (`UnitsLevels.getCost`: a unit at 0.5 Å a turn, four at 1 Å). 3j3q
     with `auto` and a tolerance of 2 (headless WebGPU, a fast GPU, `lodMemory` 256): the whole of it as before (the
     coarsest 8 Å); close to a chain 59 units at 0.5 Å, 104 at 1.26 Å, settled in 0.75 s, the worst frame 9 ms on
     the CPU, 560–720 MB of storage buffers (440 MB with the finest at 1 Å: 107 units at it). By eye close up: the
     molecular surface plainly finer at 0.5 Å than at 1 Å, the Gaussian surface a little.
   - **The blob surface: in**, by the same representation (`BlobSurfaceLevels`): its levels' grids are the
     quality's ladder coarsened to the blobs' size (`getBlobSurfaceLevelResolutions`; `adjustResolution`), a level
     made at its grid as it is. With a quality given: to the lowest quality's grid so coarsened (20 Å at a
     `blobSize` of 30, 14 Å at 8: smaller blobs are lost past it). With `auto` the finest is of 1 Å
     (`BlobAutoFinestResolution`), not the 0.5 Å of a surface of atoms: a blob holds no detail that fine. 3j3q with
     `auto`, the defaults and a tolerance of 2 (headless WebGPU, a fast GPU): grids of 5.2 and 20 Å where it was
     20 Å for all; the frame as before (0.8–0.9 ms); 159 MB of storage buffers settled where it was 27 MB, 0.95 GB
     while the batches' own buffers live (180 MB before); the whole of it in view at 512 px wants every unit at
     5.2 Å (1.9 s till all are made). By eye: the blobs round close up and from inside, where at 20 Å they are
     faceted and break apart; at 2.6 Å (the finest of 0.5 Å) a little rounder still, 146 MB with a level between.
   - **A particle target's blob surface: in**, as levels of its one mesh (`setBlobSurfaceTargetLevels`,
     `lodTolerance` in the targets' structure params, 0 and off by default): a target is one geometry placed at its
     particles, so its levels are ranges of that mesh's indices (step 1), every one made with it, an instance drawn
     at the one of its distance by the culls as they are. The grids are the same for every target
     (`BlobSurfaceTargetLevelGrids`: 5, 10 and 20 Å), a target's surface made at those of at least twice its own
     spacing, the others' ranges the level before's: a merged object is of one set of ranges, and the quality by a
     target's size (`auto`) gave each target a ladder of its own (a mesoscale model's targets then in objects of
     differing levels: a throw in the GPU cull's layout). A grid too coarse for a target (nothing left of it, or not
     reaching as far: its box off by more than two cells) is the level before's too. 300 copies of crambin at a
     `blobSize` of 8 (headless WebGPU): levels of 6,480, 372 and 96 indices (5 and 10 Å; 20 Å too coarse); a far view
     pixel for pixel the 10 Å grid's for all. Not measured on a mesoscale model.
   - **Members of differing levels in one merged object**: while a list's targets are made over frames their
     levels change one by one, the members grouped again only after. The CPU cull draws a member by the object's
     ranges (`conformLodLevels`: its own level where a range starts, all of its draw without one), the GPU culls
     read the levels as packed (`Merged.lodLevels`) and draw all of a member at a level it lacks. A leveled member
     in an object without levels is drawn whole till grouped again (its coarser levels over its finest).
   - **A solid-interior cap by the instances its surface cuts** (`Renderable.renderSegments` with `cut`: the near
     plane, or a clip object): the cap's passes drew every instance of each member whose sphere the surface cuts,
     unculled and at every level, and a list's target has a sphere over all of its copies. Now a loop over the
     members' instance spheres (kept by the cull version), the lists of a frame kept for its passes. PetWorld's
     targets as blob surfaces from 0.3 of the distance, rotating (WebGPU, a fast GPU; `mesh-lod/postsyn-blob-*`), a
     frame:

     | quality | levels (tolerance 4) | caps as before | caps by instance | no solid interior |
     | ------- | -------------------- | -------------- | ---------------- | ----------------- |
     | medium  | no                   | 158 ms         | 18.7 ms          | 19.3 ms           |
     | medium  | yes                  | 252 ms         | 2.9 ms           | 2.5 ms            |
     | auto    | no                   | 476 ms         | 30.0 ms          | 31.4 ms           |
     | auto    | yes                  | 522 ms         | 3.0 ms           | 2.0 ms            |

     Whole (nothing cut): medium 27.9 ms without levels, 2.4 ms with; auto 41.1 and 2.0 ms. A clip object's cap was
     not measured. A recording of a pass's draws (draw lists) is keyed by the instances a cap cuts too
     (`Renderable.getSegmentsVersion`): the members cut stay while the view moves, the instances do not, and a replay
     drew the caps of an earlier view's. So a moving view with a cap records its pass anew each frame (about 1 ms of
     the frame above); recording the caps apart from the pass would spare that. Of an object of few instances (to 1024) all the
     surface cuts are drawn, not those in view alone: its recording stays as the view turns.
   - **A particle target as a Gaussian surface** (`type: 'gaussian-surface'`, of a structure or of sites; in
     `target/gaussian-surface.ts`): the Gaussian surface of all a target's elements as one CPU mesh, its levels the
     surface at 2, 4 and 8 Å by `setTargetSurfaceLevels` (the blob target's level building, shared). The surfaces'
     params (`resolution`, `radiusOffset`, `smoothness`, `lodTolerance`) are one set for both types, their defaults
     the same. PetWorld (sites targets, WebGPU, a fast GPU, one run a case, rotating; `mesh-lod/postsyn-gaussian-*`):

     | quality | levels (tolerance 4) | frame, whole | frame, from 0.3 | representations | triangles | GPU geometry |
     | ------- | -------------------- | ------------ | --------------- | --------------- | --------- | ------------ |
     | auto    | no                   | 2237 ms      | 1613 ms         | 58 s            | 108 M     | 2.3 GB       |
     | auto    | yes                  | 7.1 ms       | 6.0 ms          | 65–85 s         | 120 M     | 2.5 GB       |
     | medium  | yes                  | 8.9 ms       | 7.2 ms          | 42 s            | 100 M     | 2.1 GB       |

     Usable in a frame with levels alone. The build and the memory are what is left: every target at its quality's
     grid (a small target's 1 Å or finer) on the CPU. A coarser finest grid for targets (2 Å: about a quarter of
     the triangles), the levels built as copies come near, or the GPU extraction for targets would each cut them.
   **Left**
   - An arena's triangle buffer is made smaller once no range of it was freed for 3 s and its ranges in use end
     before half of it (`trimTriangleBuffer`, to that end and a growth's headroom; the ranges stay in place). 3j3q
     as Gaussian surfaces, every finer level let go after four views from inside: 109 MB of storage buffers, 180 MB
     before (27 MB with the coarsest alone from the start). Left: the ranges are not moved (a range in use at the
     end keeps the buffer: 60 MB of the 109), and the vertex pages are not given back (48 MB, 82% of them free)
     but with an arena no surface uses.
   - A unit that does not merge (a visual of its own) is told no level: the coarsest at any distance. The small
     units made on the CPU merge (an object of their own) and are told.
   - `AutoFinestResolution` and `lodMemory`'s default by eye and on a slow GPU (0.5 Å fills the memory to keep in
     one close view of 3j3q); a benchmark case with `auto`.
   - What a turn makes (units a turn, the cooldown) by measurement on a slow GPU; the extraction's cost is the
     GPU's, not timed apart.
   - An image or export primes its view and waits for its levels (`levels-of-detail.md §5`).
   - A particle target's other meshes (a volume's isosurface, the sphere mesh) have no levels.
   - The wireframes, the surface of a whole structure (one instance: by brick,
     step 12).
   - The error of a level by measurement; whether colors smoothed at a coarse grid match the finest's.
   - A small unit's coarse levels take a page of the arena each, whatever they hold: not measured apart.
   - WebGL2 and the CPU mesh path: the range is set on a `Mesh` too, not run there. An orthographic camera: all at
     one level by the zoom.

8. **The proxy** as a unit's last level (7: a sphere; the ellipsoid when the variant exists), the object's range
   faded by instance. Done: step 5 without the coarsest level at load, the far look by eye.
9. **The prototype of refinement at draw time** (6): a tube from control points, levels by segment count, next to
   step 3's on 3j3q by eye and by frame time. Decides whether the cartoon moves to it.

   **Done as a prototype (WebGPU):** the cartoon's visual `polymer-trace-tube` (not a default), a level its
   `tubeLevel` (0 to 4).
   - **Frames by unit** (`util/polymer/frames.ts`, kept for the unit and its secondary structure): per polymer element
     the control point, the frame's normal where its span starts (the direction across the trace halfway from the
     point before, made orthogonal to the curve there, then of one sign along a chain: the sign taken before that
     was the wrong one for a tenth of the spans of 1tup and 2ocj, half a turn of twist each), what
     it is of (coil, helix, sheet, nucleic, coarse) and its chain neighbors. One walk of the trace; everything else is
     made where it is drawn.
   - **A control point is three texels** of the cylinders' (`Cylinders.tube`): position and group; direction and half
     the width; half the height, the profile (`TubeProfile`: elliptical, rounded, square; turned a quarter for
     nucleic), the chain neighbors, the curve's tension. Width and height are the built trace's by kind (the size
     theme, `sizeFactor`, `aspectRatio`, `helixProfile`, `nucleicProfile`).
   - **The vertex stage sweeps the profile**: a span runs from halfway to the point before to halfway to the next, a
     grid of 17 rings of 32 vertex ids; the curve is the built trace's spline through the points, the frame the
     directions mixed along the span and made orthogonal to the curve, the profile and sizes the two points' mixed
     along their segment. A ring two spans of a kind share is the same from either.
   - **Caps and arrows** (the frames' `caps`: where the kind changes, a chain's ends, a sheet's last): a ring either
     side of the span's is a cap's, its vertices the middle of the end ring where the span is closed there
     (flat, by the face's normal) and the end ring's again where not (no area). Up to a cap a span keeps its own
     profile and sizes. An arrow is a span closed at both ends, its width by `arrowFactor` at its start to nothing at
     its end. 3j3q whole at 16/32 21.3 ms (the level added for close views: four times the triangles of 8/16; not a
     level for all of 3j3q, so it waits on the level by the distance), at 8/16 5.75 ms (5.29 without the cap rings), 4/8 1.80 (1.53), 2/4 0.68 (0.50),
     1/2 0.37 (0.35); the built trace 5.46.
   - **A level is a shared index pattern** over the same ids (`TubeLevelSegments`: 16/32, 8/16, 4/8, 2/4, 1/2;
     `getTubeItems`; only the vertices a level's indices name are made; four around are a
     rectangle's corners, two a strip across the width), so a level costs no vertices, no build and no upload, and
     its rings are the finest's: spans at different levels meet on a ring (the join 4a needs). Items are drawn in
     runs of 2048, each from its first vertex, so the shared indices are a run's (6 MB at 8/16).

   3j3q, whole and still, WebGPU, one fast GPU, one run a case; the built trace at the same segments beside it (the
   same triangle counts; measured before the cap rings, the same with a round tube alone and with the profiles):

   | Segments | Tube, frame | Built, frame | Tube, GPU geometry | Built, GPU geometry |
   | -------- | ----------- | ------------ | ------------------ | ------------------- |
   | 8/16     | 5.25 ms     | 5.45 ms      | 14 MB + 6 MB       | 1,772 MB            |
   | 4/8      | 1.55 ms     | 1.57 ms      | 14 MB + 1.6 MB     | 468 MB              |
   | 2/4      | 0.55 ms     | 0.84 ms      | 14 MB + 0.5 MB     | 201 MB              |
   | 1/2      | 0.35 ms     | 0.40 ms      | 14 MB + 0.2 MB     | 62 MB               |

   The representation is made in 0.1 s (the built 8/16: 4 s), 14 MB on the CPU (2,269 MB). At 3840x2160 the 8/16
   tube takes 5.9 ms. So the vertex stage's spline costs nothing measurable against fetching stored vertices, and the
   memory and the build are gone: the cartoon's coils can move to it.

   **What the prototype leaves out** (each needed before it replaces the built trace):
   - **The level by the distance, by chain: in.** The trace is a visual by unit, so a chain is a member of the merged
    object, culled as any; its levels are ranges by the distance as a mesh's (`Cylinders.setTubeLevels`: the built
    trace's errors of the grids over `lodTolerance`, every level all of its items), an instance drawn at one of
    them by the nearest point of its bounds, with the fade. A level's list of draws is drawn by its grid's pattern.
    The finest grid drawn is the quality's (`getTubeFinestLevel`): a grid finer than a built trace's
    segments, a level costing no vertices or build (medium and up 16/32, low 8/16, lower 4/8, the lowest 2/4), or
    with a custom quality `tubeLevel`; the levels by the distance are it and the coarser grids
    (`getTubeListLevels`), four at most (the culls' levels): from 16/32 on without 2/4. Without a tolerance the
    finest is drawn for all. A tube item is counted as a box in the merged
    object's counts and bases (12 indices), drawn from its first vertex of the finest grid. 3j3q at tolerance 2:
    whole 0.42 ms (16/32 for all: 21.3, 1/2 for all: 0.37), from inside turning 0.60 ms (8/16 for all, now culled
    by chain: 1.12; the built trace with levels: 0.98), from inside at 3840x2160 5.05 ms (the built with levels:
    3.58; more of the chains are within the finest level's range there, at four times the built finest's
    triangles). At 3j3q's auto quality (the lowest: from 2/4 on) whole 0.40 ms, from inside 0.53 ms: the finest
    grid there costs little over it (0.60), so auto could ask for more. Made in 0.1 s, 14 MB of control points, nothing made or let go as the view moves. Left out:
    - culled on the CPU alone (the GPU cull's records hold one pattern; off for tubes);
    - drawn unmerged (a single object with levels): not tried;
    - a chain is at one level, by its nearest point: a long chain near the camera is fine all over (4a).
  - **Tubular helices** want the helix orientation's control points in the frames; nucleic spans start 0.3 before
     the point in the built trace, 0.5 here.
   - **The frame between two points** is their normals turned by the angle between them and made orthogonal to the
     curve again, as the built trace does (once a linear mix, uneven where the normals are far apart). Rotation
     minimizing frames in the frames by unit were measured and are not needed (the Todo).
   - **Flat sides at coarse levels** are shaded by the face's normal from derivatives where the vertices' are far
     off it (a rectangle without its corners twice, the strip).
   - **Chain ends** stop at the last control point (the built trace overhangs it), open.
   - **WebGL2**: the visual is empty there (the vertex stage is WGSL only).
   - No clip of the tube as a cylinder (pixel clipping as a mesh's). Wiggled by its control points (the layer's
     value a point's group's); dual color is the cylinders' alone, a trace has none.
10. **WebGL2**: the level by the distance in GLSL, the CPU mesh's levels where a kind's GPU path has none.
11. **Pieces of a large chain** (4a), after step 5: a cartoon in runs of residues, a segment each, nested radial
    counts. First measured on 4v6x (`.benchmark`): its largest chains' triangles and the frame at the default
    quality, whole against pieces, next to the RNA. Done: the near part of a large chain fine and the far part
    coarse in one view, picks and marks by residue across pieces, the joins judged by eye at the default settings.
12. **Levels by brick inside one surface** (5), after step 7. First measured: the triangles and the frame of 3j3q's
    Gaussian surface made whole, bricks at their levels against one grid, inside the capsid. Then bricks by their
    distance with the overlap and the dither, by eye; then transition cells if the seams show or a watertight
    surface is wanted. Done: no hole at any brick boundary turning inside the capsid; with transition cells, a
    test that every edge on a shared face has two triangles.

## Particle targets: surfaces extracted on the GPU, finer levels as copies come near

Not started. A target's Gaussian surface is a CPU mesh today, every level built with it: on PetWorld 40 to 85 s and 2.1
to 2.5 GB (step 7's table). The aim is what a structure's units have: the coarsest level of every target at load, a
finer one extracted on the GPU for the targets with a copy near a view, let go over a memory to keep.

### How a target differs from a structure's unit

| | a structure's unit | a particle target |
| --- | --- | --- |
| instances | a few (symmetry operators) | to hundreds of thousands, over the whole model |
| bounds of a member | about the surface's own | over all its copies: a view is inside most targets' spheres |
| geometry | a surface in the vertex arena, extracted on the GPU (`ArenaSurface`), or a CPU mesh | a CPU mesh or sphere impostors alone (`createTargetGeometry`) |
| levels | a representation a level, each of the units a view wants (`UnitsLevelsRepresentation`), an object drawn over its range | ranges of indices in the one mesh (`setMeshLodLevels`), an instance at one in the vertex stage |
| what a member wants | by its sphere's nearest point (`tellWants`) | needs the nearest copy in view |
| instances kept | with the unit's object | with the target's object, or in a page store all targets share (`MergedInstanceSource`: tiles, templates) |
| atoms | a structure's units | sites (positions and radii, quantized in a pack), rarely a structure |

### Blockers

1. **A member's wanted level is by its sphere.** `tellWants` takes the nearest point of a member's bounding sphere:
   a target's spans its copies, so from inside a model every target wants its finest level and nothing is saved. It
   has to be by the nearest copy in view: the instance spheres the caps keep (`getCutSpheres`) or the instance grid's
   cells, on the CPU, once a view.
2. **A target's geometry is a mesh or spheres.** The target visual, the members of a page store
   (`createTargetMember`), the precompile signatures (`getTargetGeometryUtils`) and the expansion of templates take
   `Mesh` or `Spheres`. A surface in the arena is a `TextureMesh`; merged objects of them exist (`MergedTypes`), but
   only with a unit's few instances. Not known: whether a merged object of arena surfaces draws with an instance grid,
   GPU culling by cells, a page store's instances and a template's expansion. The first thing to try.
3. **Levels of arena surfaces are objects, not ranges.** An arena surface has no ranges of indices to switch in the
   vertex stage: a structure draws a level as an object of its own over a distance range. For targets that is an
   object a level over the same instances. With a page store the instances are the store's and a level is another set
   of members on it; a target visual of its own holds its instances and would hold them once a level, or share the
   cells.
4. **The policy is in the structure's representation.** What is held, seen, ready, drawn in a finer one's place, made
   a turn and let go (`UnitsLevelsRepresentation`) is written against units and `setUnits`. Targets need the same by
   member: to be lifted out, not copied.
5. **The density of sites on the GPU.** The compute path takes a structure's or a unit's positions; a sites target has
   arrays of them (decoded from a pack's quantized ones). Small: the density closure of
   `computeArenaGaussianSurface` from a `PositionData`.
6. **Without compute** (WebGL2, a device without it): no extraction. The CPU mesh of today stays as the fallback, its
   finest grid capped (2 Å), every level built with it.

### Steps

1. **A target as an arena surface, no levels**: one Gaussian surface target extracted on the GPU, drawn at its copies
   through a target visual and through a page store, culled on the GPU. Settles blocker 2; measured against the CPU
   mesh on PetWorld (build, memory, frame). Stop here if a merged object of arena surfaces cannot take the instances.
2. **Wants by the nearest copy** (blocker 1; done), behind `MergedWants` as it is: a test with a target whose copies are far
   apart, a view near one.
3. **The level policy lifted out** of `UnitsLevelsRepresentation` (blocker 4; done), the structure's representation on it,
   its tests unchanged.
4. **Levels on demand for targets** (done for a target visual's own instances): the coarsest grid of every target at load (GPU), the finer ones of the targets a
   view wants by step 2, drawn over their ranges, the coarser in a finer one's place till that draws; `lodMemory`.
   First for a target visual's own instances.
5. **Through the page store and templates**, in parts (reviewed by reading; nothing of it run). What is there: a
   store's member is made as any target's geometry (`createTargetMember`: a mesh or spheres), the store's culler
   reads a member's levels as ranges of its indices (a draw count and a first index a level and member), the poses
   by store index are read in the vertex stage's shared chunk (`dCulledPaged`), not the spheres' own. What stops
   it: the one geometry the store takes (`SlotsGeometry`), one type an object, and the rows below. On the store all
   levels draw the same instances: no level of the copies near a view (step 4's) is needed there.
   1. **A store of meshes, no levels**: a list whose targets are all of one mesh kind (a blob surface, a CPU
      Gaussian or molecular surface) drawn by the store, tiles as pages. Settles what works of culling, picks,
      marks, colors by member, the solid interior's caps (cut by instance today: not known on a store). Measured
      against the targets' visuals on a tile-ordered PetWorld. Stop here if a merged object of meshes cannot take a
      store's instances. Replaces the way round for a tile-ordered pack (its targets' visuals where any is not a
      sphere).
   2. **An object a kind over the same pages**: a list of spheres and others (one store object is one type). Either
      a store a kind (each its pages' runs of its targets) or one store's pages with an object a kind; chosen by
      what part 1 shows of the store's state a kind.
   3. **Levels as ranges of indices on the store**: what the culler reads already, for the meshes of part 1. The
      level by a member's range, not by copy alone.
   4. **Tubes on the store**: a trace's levels are grid patterns, and with a paged source that path turns the GPU's
      cull off (`itemLevelsCulled`), which a store cannot draw without. The patterns' levels in the store's
      records, or a draw a pattern.
   5. **Arena surfaces with finer levels as wanted** (designed by reading; nothing of it built or measured). Today a
      store's surface is a mesh made on the CPU with every level in it for every target (`getStoreKind` asks
      without `tryUseGpu`): the levels' ranges of indices, a member each target.
      - **A level an object of the store.** A level is a surface of its own in the arena, so a target's surface at
        level L is a member of the store's object of L, over the target's runs as any member. The store's cull has
        a region a target and level already: an object draws its own level's regions of its own members. The
        coarsest level's object has every surface target; a finer one those made.
      - **Never a level without its surface** (levels-of-detail.md §1): a member's row of level ranges in the kernel
        (`setLevelRows`) ends at the finest level it has, so the cull gives a copy the finest made, coarser than
        wanted. A level made: its member added, then the row; let go: the row first, the member after a frame
        culled by it.
      - **No near copies.** A flat list's finer level holds the copies near a view alone, because a member holds
        its instances; a store's member is a record over the pages' runs, so a level is of all its target's copies
        for a record and the surface.
      - **Wants by what the cull counted**, not by page boxes: the records read back count the instances of a
        target and level (`counts`, what the records are predicted by), so a level is wanted where the cull drew
        copies in it, by copy and without an instance on the CPU. A read late by frames, as the making is. To be
        checked: that a level without a member still has a region counted (the row clamps it to the coarser one, so
        the count must be taken before the clamp, or the row kept and the object of the coarser level draw it).
      - **Memory** by the type's own (`gaussianLodMemory`, `molecularLodMemory`), let go as a flat list's; a host's
        hold as there.
      - **Steps**: (a) the coarsest level alone, made on the GPU, a store's object of arena surfaces (against the
        flat view; what a store's draw of an arena's member takes is not read yet: its page table's word a record,
        `merge-key.ts`); (b) finer levels as objects, the rows' ends, wants by the counts; (c) memory and the hold.
      - **(a) done, without levels alone**: a target's Gaussian or molecular surface made on the GPU is a store's
        member where its levels are off (`isStoreMemberGpu`: with a tolerance the CPU's mesh of every level still,
        until (b)), an object an arena. Drawn as the flat view pixel for pixel (two tests). What it took: a member
        waited for until its surface is final (`ArenaSurface.extracted`); a record's own cells of what a surface
        writes later and of its arena read again (`refreshArena`: after an update, and where an arena grew); a
        record known as an arena's (`dIsoArena`, `meta`); a draw record's count the one read back. Not tested: an
        arena grown by another representation's surface, members in two arenas, marks and picks on such an object.
      - **(b) done, not as designed: a level a table of the member, not an object of the store.** A member's record
        has per level the page table of the surface drawn there (`LodLevelsValue.isoBases`, in its segment's data;
        the shader reads the one of the list's level) and that surface's range of the arena's triangles (the
        level's count and first index, as a mesh's). So one object draws every level, the cull's regions by target
        and level as they are, and `MaxStoreTypeObjects` is not touched. A level's row draws the finest surface made
        at it or coarser (`paged-surface-levels.ts`), so nothing is dropped and the kernel's rows need no end. Wants:
        the draw records' instance counts read back (`paged.wants`: where the owner's version is another, and a
        moving view's every 200 ms), the finest level counted a target's; made by `createLevelsOnDemand` as a flat
        list's (its memory by the type's, its turns between the owner's updates). A target too small for a coarse
        grid: those levels its coarsest surface (no surface made twice). Tested: far and near as the flat view, a
        finer surface made near (Gaussian). Not tested or done: a level let go over the memory on a store, a host's
        hold (`setHeld`), a finer surface in another arena than the object's (the coarser drawn), the second
        phase's records (an occlusion cull's: not counted), molecular surfaces with levels, the viewer, a measure.
      - **A level's surface in another arena: by that arena's object.** Arenas are by page size (a small surface's of
        512-vertex pages) and of 256 MiB each, so a target's finer surface is rarely in its coarsest's: first built
        it was not drawn then (PetWorld's near copies stayed coarse). Now the object of that arena has a record of
        the member too (`StoreObject.extras`), of the levels whose surface is its arena's, the member's own object's
        record nothing there; the cull's regions are by target and level whatever the object, so a copy is drawn
        once. Such an object is made where there is none, outside an update too (the representation told:
        `TargetPagedHost.objectsChanged`); none to be had (a type's objects at most): the coarser surface. Tested: a
        structure whose finest surface is in the other arena, as the flat view from far and near; molecular
        surfaces; a level let go over the memory and made again.
      - **PetWorld, Gaussian surfaces at the defaults, all tiles of a 4×4×4 set** (WebGPU, one run; the views from
        within the model): a store 2.7 s to load, 296 MB of GPU memory, a frame 15.5 / 18.6 / 12.6 ms from 3,000 /
        600 / 150 Å (4.2 / 3.8 / 4.1 ms of it CPU); the same drawn flat 3.1 s, 287 MB, 32.7 / 30.9 / 22.6 ms (13.7 /
        5.8 / 5.0 ms). The images within 1 % of pixels from 600 and 150 Å. The store's CPU meshes of every level
        (what it drew before): 87 s to load, 3.8 GB and a buffer past the device's limit (not drawn right).
      - **A host's hold** (`setLevelsHeld`) reaches a store's surface levels too: nothing made or let go while held,
        a view told again on release (tested: near while held the coarsest, finer once released).
      - **Settled by reading**: the particle budget (`maxParticles`) acts on a template's copies' levels alone, and a
        list with templates is one object, so it is never an object's of several; the occluder grid is set on each
        of a store's objects (the first visible one's is read), not its first's alone; without compute (WebGL2)
        there is no store, a tile view's targets drawn flat.
      - **Open: a store with `tryUseGpu` off and a tolerance** makes every target's CPU mesh of every level (PetWorld:
        87 s, 3.8 GB, a buffer past the device's limit). An opt-out of the default; not capped.
      - **Open: no cap of what a near or clip plane cuts on a store's meshes and surfaces** (`solidInterior`): the flat
        view fills a cut target's inside, the store shows it (PetWorld from 3,000 Å, a view from inside a target; the
        two-arena test has it off). Read, not built: a cap is drawn for the members whose sphere a plane cuts, of the
        instances it cuts (lists made on the CPU from a member's instance spheres); a store's member has no sphere
        (its copies are in pages, `NoBounds`) and no instance on the CPU, so no member is ever cut. So of every mesh
        kind on a store, CPU meshes too (by the code; not rendered to check); sphere impostors shade their inside in
        the fragment stage and are not concerned. Ways:
        - **a cut region in the cull kernel**, as the ghost's: a copy whose sphere a cap's plane cuts written to a
          region of its member and level too, the cap's mark and fill drawn by those records. Exact and cheap a frame
          (a few copies); the kernel, the regions' layout, the culler's lists and the renderer's cap walk change. The
          near plane first, clip objects after (a region a cap).
        - **the main lists drawn for the cap**, the vertex stage dropping the instances a plane does not cut: no
          kernel change, but every visible triangle's vertex stage twice more a frame.
      - **Open**: a deferred pack's coarsest surfaces as targets arrive (a surface a target each, paced); WebGL2 (no
        compute: the CPU's mesh as now); (c) the host's hold.
   6. **Templates**: the store's levels are a template's coarse samples already (`PagedCullView.coarse`); whether
      they and a geometry's levels go together is not known. Without the GPU's cull, the expansion by copies' poses.
   Read again against Meso\*'s needs (its upstream list U18 to U32 and its adapter's spec; by reading):
   - **Meso\* is the case the way round does not cover**: its lists are slot lists whose pages come and go, never
     a pack read whole. It draws a population as Cartoon or Surface by flat objects beside its pages today, three
     meshes by a copy's size on screen that it makes itself (shape targets of Mol\*'s representations), capped by
     copies, because the store draws spheres alone (U28). Part 1 is that need; its targets there are shape
     targets, so part 1 is a store of any mesh target, not a structure's surface alone.
   - **Part 2 is not Meso\*'s**: it gives a geometry kind a group and a store of its own. A list of spheres and
     others in one store is a pack's case alone; after the others, or not at all.
   - **Part 3 is wrong as written**: the store's culler takes the levels' distance ranges from its first member for
     all (`setLevelRanges`: `levelsOf(0)`). Meshes of different targets have ranges of their own (by their error),
     so the ranges go by member in the cull's kernel: U18 and U32 (a level range a member, levels by a member's
     size on screen), the same change. Their measurements (a sheet's seam, a second store's 40 ms) are its cases.
   - **The far level is another store's**: under 12 px a copy Meso\* draws the node's sphere, from the spheres'
     store. A mesh store then draws its members from a least distance alone (a target type's `lod` entry on a
     store: not found in the store's code, not known), the two stores' ranges meeting without a gap or both.
   - **A fade across a level's boundary** is asked for the spheres' strides (U31: a line that sweeps over a
     membrane). The mesh fade here is the same thing in the vertex stage; on a store a boundary instance is then
     in both levels' lists. Speaks for keeping the fade, as one mechanism for both.
   - **Who decides what is made**: Meso\* loads a part's structure by its own residency and bounds (no task over
     100 ms in a move, p95 33 ms). Part 5's levels made as a view wants them must be a host's to drive or to turn
     off, and their extraction paced, not the store's own policy alone.
   - **Not looked at**: picks by residue on a target's cartoon or surface (Meso\* names a copy and its residue; a
     cartoon target here is one color a copy); a level's distances under a store's transform (its scene in nm, a
     store placed by a scale of 10); templates in Meso\* (none found in its adapter's spec).
   - **Meso\* on these levels in its next iteration**: it draws a kind by instance through a flat target
     representation beside its pages already, so it can take the levels here before any store draws a mesh: a
     structure or sites target of the type (`cartoon`, `gaussian-surface`, `molecular-surface`) with
     `lodTolerance`, in place of its three meshes a population and its cap by copies. What that needs first,
     **part 0**, none of it the store's:
     - picks by residue on a target's cartoon and surface (a group a residue, as its meshes' groups are the
       model's atoms; a cartoon target is one color a copy today);
     - the levels' distances right under an object's transform (its scene in nm, placed by a scale of 10: a level
       chosen by a depth in the world against ranges in the geometry's units; not looked at);
     - the far band handed to its spheres: a least distance (a target type's `lod` entry) at its 12 px a copy;
     - what is made as a view wants it (a target's finer surfaces, the copies near a view) a host's to pace or
       turn off, within its bounds (no task over 100 ms in a move);
     - a backend without the trace's vertex stage or compute (WebGL2) drawing the meshes' levels, not nothing.
     Part 1, done: a store is of one kind (`getTargetsStoreKind`: spheres where any target is, else meshes), a
     structure's or sites' target a mesh member where its choice without the GPU is one (blob, Gaussian, molecular
     surface, the spacefill's mesh, a cartoon's mesh where no tubes are drawn), at its one level. Nothing of the
     store, the pool or the culler needed changing: they were of a merged type already, the targets' choice alone
     kept meshes out. Tested: a slot view's store of each surface draws as the flat view of the same tiles, pixel
     for pixel, of type mesh, a pick its slot, and nothing of it nearer than the object's least distance (`lod`).
     A shape target of a mesh too (Meso\*'s own meshes, U28), one with levels of its own at its finest (its
     draw count the first level's): tested against the flat view of the same tiles, a pixel's shade off at an edge
     (2 values of 4096; with or without levels, cause not looked for).
     Left: a cartoon
     on WebGPU (a tube: part 4; left out of a store's runs, not drawn), a whole tile-ordered list and a nested one
     (still by their targets' visuals or spheres alone: flat they have levels, in a store not till part 3), marks
     and colors by member on a mesh store untested, nothing measured.

     Part 3, done as one set of ranges a store, not ranges a member: a store's mesh members keep their levels
     (`setStoreMemberLevels`), the store's ranges its first member's; a member of other ranges or of none is drawn
     at its finest in each of them. Nothing of the kernel or the culler changed: a merged object is of one set of
     ranges everywhere (the culls and every draw list read a member's as all members'), and the targets of a kind
     are made on one ladder of errors for that reason, so their ranges are the same already. Tested: a slot view's
     store of two shape meshes with a larger ball as their coarser level, and of blob surfaces with levels, as the
     flat view near, far and over the boundary (coverage alike, nothing dropped), the coarser level drawn from afar
     (more of the image than without levels), nothing nearer than the object's least distance; the rule's cases by
     a unit test. Not done: ranges a member (Meso\*'s U18 and U32 as written: a table of level starts by member for
     the kernel, the lists' and the CPU prediction's ranges by member; needed where a host's meshes are not on one
     ladder of errors), the fade between levels (the kernel puts an instance in one level's region), an image of two levels at once (the
     test's particles are at one depth), nothing measured.

     A store's ranges are those of its first member that has levels, whenever it is made: members of none made
     before it are set to them and the pool made again (tested: a level-less shape, then one of two levels).

     Part 4, done for traces of one piece: the paged culler lays out its records by the levels' patterns
     (`itemLevels`, as the merged culler's: a level's list drawn by its own grid), so a merged object of tubes over a
     paged source is culled on the GPU and a store can be of tubes (`getStoreKind`: a cartoon where tubes are drawn,
     where no target of the list is a sphere's or a mesh's). Tested: a slot view's store of crambin's cartoon as the
     flat view of the same tiles, without levels and with them (four), the same pixels covered from nine distances
     (512 down to 28), a pick its slot, nothing nearer than the object's least distance. Left: the finest
     grid the object's one (its first member's: targets of other qualities at it), a list of tubes and other kinds
     (part 2), nothing measured, not tried on PetWorld.

     A target's tube of any count of points, no pieces: a grid's shared indices are of the largest geometry's points
     (an object's, a merged one's largest member's; up to a multiple of 256), on every path: a draw made on the CPU
     and a record of a cull are each one geometry's, so the runs of 2,048 points a draw are gone (known when the
     object is laid out; made for a level when it is first drawn, made again only for a larger geometry). A member whose indices no buffer of the device holds is drawn at the next coarser grid, chosen where
     the records are laid out and where the indices are bound by one function (`getItemListPattern`), nothing
     refused at submission. A particle target's trace is one geometry again (was a visual a piece, the target's
     instances in each; left out of a store). A structure's chains stay in pieces (levels and culls within a chain).
     Tested: crambin's trace 50 times (2,300 points) in a store as the flat view, without levels and with; a
     hand-made tube of 2,500 points culled on the GPU whole as its pieces; the coarser grid past a buffer's size by
     a unit test of the function alone (no device asked for a buffer that large). Index memory: 13 KB a point at the
     finest grid, 3.5 KB at the next (computed, not measured on a model).

     Measured on PetWorld (188,004 trace points, 2,026 chains; cartoon targets at the defaults, WebGPU, a turn a
     frame, median of 9; from 3,000, 600 and 150 Å), one tube a target against pieces and runs: a frame 10.9, 8.1,
     6.1 ms (was 10.0, 7.6, 6.2 ms: the same within the runs' noise, 12.3 ms once), load 3.4 s (3.2 s), GPU memory
     226 MB (120 MB). The 106 MB more are the grids' shared indices, of the largest target's points at every level
     drawn, whether that target is near a view or not (the largest target's points not read here: about 8,000 by the
     bytes). A limit, done: a cartoon target's finest grid is the first from its
     quality's on whose indices of its points are within `lodMemory` MiB (`getCartoonTargetFinest`: decided with the
     geometry, its levels' ranges from that grid on; a merged object is of one finest grid, in the merge key, so
     targets over the limit are an object of their own and the others' indices are of their own largest). PetWorld
     (its largest target 17,544 points, 28 over 2,048; the auto quality already draws 7 of the largest from the
     second grid): at the default 256 MiB nothing changes (226 MB, 150 MB of them indices: no target's grid is over
     it); at 32 MiB 161 MB (82 MB of indices; three objects of tubes for two; a frame 12.5, 9.1, 7.5 ms against
     10.6, 7.9, 6.7 ms, one run each). A target type its own param (`cartoonLodMemory` 32 MiB, `gaussianLodMemory` and `molecularLodMemory` 256;
     a target's props name its type's `lodMemory`, `getTargetLodMemory`). Open: a page store's tubes (one finest
     grid an object, its first member's: no limit there). 3j3q (a structure: its chains 231 points, none in
     pieces; the benchmark's `tube-levels` cases, WebGPU): the same frames (whole 0.41 ms, from inside 0.58 ms at
     the auto quality and 0.87 ms from the finest grid; were 0.41, 0.57, 0.88 ms), its index bytes less: 0.2, 0.2
     and 4.2 MB (were 0.9, 0.7 and 32.9 MB: a run's 2,048 points a grid, whatever the chains).

     Part 2, the design (by reading; nothing built): **a store's cull is one, its objects several**.

     - **Why it moved up**: a store is one merged object, so of one kind, one finest grid and one set of level
       ranges, each its first member's. What follows: a list of spheres and tubes or meshes draws one kind; a
       cartoon's quality goes by the targets' order (the auto quality's coarser grid of a large target is not
       the first member's); `cartoonLodMemory` does nothing there; members of other ranges are drawn at their
       finest. Flat lists have none of this: their members are grouped by merge key
       (`mergeRenderObjectsByType`), an object a key.
     - **The seam is there**: `PagedCuller` (`compute/paged-cull.ts`) is the store's, not an object's: it takes
       the source's changes, composes a page's poses once and writes a view's visible instances into regions, a
       region a member and level. `merged-paged-culler.ts` is the one object's part on top: the draw records a
       list and member, the poses' front (the header and a segment a member), the raster rows, the bounds.
     - **Members**: the store's members stay one index space (a run names a member; a page's poses are composed
       whatever its targets). A member is of one object, the one of its merge key (the kind's shader and defines,
       the finest grid, the ranges: `getMergeKey`). An object's pool is of all members, the ones not its own the
       empty record (no draws): no map from a store's member to an object's, a record of no indices drawn by
       nothing (`compactRecords`).
     - **The cull shared**: the source holds the one culler (made by the first object's renderable, the others
       attach); a frame's cull of a view runs once, whichever object is prepared first (by the frame's version).
       The poses, the regions' indices, counts and bases are every object's `CulledData`; the front is one (a
       member's segment row its own object's, since a member is in one). An object writes the records of its own
       members alone.
     - **Ranges by member**: the kernel picks a level by one `uLevels` today. With objects of other ranges it
       reads a table of range sets (a set an object, at most the culls' four levels each) and a member's set
       from its row. That is the level range a member Meso\* asks for (U18, U32) at the grain of objects: its
       own stores of one kind need no object more, a member of other ranges than its store's joins an object of
       those.
     - **In the representation** (`paged.ts`): `renderObject` becomes `renderObjects`; state, transform, clip,
       layers, marks and bounds go to each; a pick is an object's (its instance id the store index, as now). The
       colors and markers by store index are one cell each, a texture an object (N times their bytes: 5 B a
       particle and object). Members grouped again where a member's key changes (a quality, a type), as a
       store's kind changing makes it again today.
     - **Steps**:
       1. The representation's part with a culler an object (each its own `PagedCuller`, the source's changes
          told to each): correct by what exists, its cost known and too high to keep (the poses again an
          object, 32 B a particle; a cull an object; Meso\* measured a second store at 40 ms). What it buys: the
          grouping, the lists of objects, picks and marks across them, tested against the flat view before the
          kernel is touched.
       2. The cull shared: one culler a source, an object attached, the front one.
       3. Ranges by member in the kernel (a table of sets), so objects of other ranges share the cull. Between 2
          and 3 objects of other ranges keep a culler of their own.
     - **Step 1, done** (a culler an object): `paged.ts` holds a `StoreObject` a merge (`getStoreObjectKey`: the
       kind, a mesh's ranges, a tube's finest grid), a pool of the store's members each, the empty record and a
       reach below 0 where a member is another's; the kernel and the prediction skip those. At most four objects
       a type, a further merge in the type's first. Tested against the flat view of the same tiles: a mesh with
       spheres, a mesh with tubes, tubes of two grids (`cartoonLodMemory`), with and without levels, from near
       too; a member moved to another object in place; the cap.
       - **Found by PetWorld, fixed**: a copy near the view was drawn by no level. The kernel picked a level by
         a copy's center, the vertex stage tested it by its nearest point, of another sphere: now the kernel
         picks by the nearest point and the vertex stage does not test again on a store (the first of the open
         items below, settled).
       - **PetWorld** (cartoon targets at the defaults, all tiles of a 4x4x4 set, WebGPU, 640 px, one run; from
         3,000 / 600 / 150 Å): four objects (tubes of three grids: 124, 23 and 1 targets; spheres: 2), as the
         flat view's. Store: frame 10.8 / 7.5 / 7.0 ms (CPU 6.4 / 6.0 / 5.7), GPU 277 MB, load 2.5 s. The same
         view flat: 13.5 / 8.8 / 8.2 ms (CPU 4.1 / 3.2 / 3.3), 161 MB, 2.9 s. Images alike by eye (2 to 3 % of
         the pixels off: copies a level apart at a boundary). Before: the store drew the two sphere targets
         alone (64 MB, 2.8 ms). So step 1's cost is as expected: 116 MB over flat and twice its CPU a frame,
         the poses and a cull an object; step 2 is to take both back.
       - **Not tested**: marks, layers and colors by member across objects (picks are); a deferred list with
         two cullers (its page values asked for again); `maxParticles` is a culler's, so an object's; the
         occluder grid is the first object's alone; WebGL2 (no store of tubes there); the viewer.
     - **Steps 2 and 3, done together** (one cull a store): step 2 alone would have shared nothing on PetWorld,
       its four objects each of other ranges, so the ranges went into the kernel with it. `PagedShare`
       (`merged-paged-culler.ts`): one culler a store's `paged.shared`, an object a part of it; the regions of
       one shape, a member's ranges a row of the tables (`setLevelRows`), the front and the raster rows a
       member's object's; a view culled once, the other objects' records written of it; a cull that replaces one
       writes the others' records again, one of another view marks them (`viewLost`). The renderer's raster
       split and ghost are passed whatever the object (`dispatch`'s `shared`), so the first object's cull is
       the view's. A store of one object goes the path it went.
       - **PetWorld**, as above: frame 10.0 / 7.3 / 7.0 ms (CPU 4.7 / 4.2 / 4.2), GPU 180 MB, load 2.6 s; a
         culler an object was 277 MB and CPU 6.4 / 6.0 / 5.7, the same view flat 161 MB and CPU 4.1 / 3.2 /
         3.3. The images are the same as a culler an object's to the pixel (Hi-Z's two phases on).
       - **A defect its tests found, fixed**: a store of a mesh and spheres with the sphere raster on drew no
         rastered sphere. The spheres' object asked for the raster's regions after the mesh's had culled, so the
         one culler culled two shapes in one submission, and the regions' firsts and rooms were left the first
         shape's for good. Now the shape is the view's at a frame's first dispatch (the renderer's raster and
         ghost, whatever the object).
       - **Tested** (a mesh and spheres in a store against the flat view): the raster's split, the ghost of what
         a clip plane removes, a ray's pick between two frames (its hit, and the frame after as the one before).
       - **A ray's pick on a store hits** (asserted: a store of a mesh and spheres, the raster on). A ray's
         camera has the frame's near and far from the ray's origin, so a ray begun beyond the frame's far hits
         nothing (what a first try here ran into); a store's first ray pick is none while its resolve kernel
         compiles.
       - **Marks, layers and colors across objects, tested** (the same store): a particle's highlight and its
         overpaint change the pixels of that particle alone and go back, no two particles' marks overlap, a
         uniform color reaches every object.
       - **After the fix, measured again** (PetWorld, cartoon targets, three runs): GPU 180 MB as before, the
         images the same pixel for pixel; a frame's CPU 5.3 to 6.6 / 4.7 to 5.5 / 4.4 to 6.3 ms over the runs
         (one run before: 4.7 / 4.2 / 4.2), too noisy to say whether the raster's regions cost.
       - **In the viewer**: PetWorld with traces as a tile set, a tile view with slots, a target representation as
         cartoon: drawn whole and from near, no errors.
       - **Not tested**: nothing asserts that the culler is one (the memory and the images say so); WebGL2.
       - **The workspace check**: its manifests, exports, imports and graphs pass; its comparison with the
         registry stops at a built image of the backgrounds extension that a worktree without that build lacks.
       - **Left**: the kept count's and the prediction's CPU an object (a list of the store's members each).
     - **Templates, later and to be done over** (the maintainer's): a store's templates are a special case
       built into the cull (a template's pages without pose slots, its copies' poses composed by the cull, coarse
       samples in the level dimension, marks and layers by copy), and it is in the way here: such a store stays
       one object and draws spheres alone. What is wanted is the general thing they stand for, the composition of
       instances reused (a pose of a copy times a pose in it) without holding the composed poses again, so that
       any member of any object can be drawn through it. Not designed.
     - **Not in it**: templates (a nested list's copies are spheres' alone: such a store stays one object), a
       surface made on the GPU as a member (part 5), a target's chains in pieces (the Todo's).
     - **Open**: whether the vertex stage's test of an instance against its list's range (`uLod`) is needed
       where the kernel picked the level (it would be by member too); the sphere raster's rows and the ghost's
       region with members of several objects; a store's occluder; what an object of few members costs a frame
       (its bind groups, its lists). To measure first: step 1's frame and memory on PetWorld with cartoons and
       spheres mixed, against the shared cull after step 2.

     Where part 0 stands:
     - **Picks, done**: a target's spheres and surfaces (on the CPU and the GPU) name the atom already, its group
       the element's index in the structure (its units' elements one after the other); a cartoon's tube was one
       group for all, now a point's group its trace atom's index (a sites target's trace: the point's index in the
       trace, no atom to name). Tested: picks over a copy of each type, a cartoon's every pick a CA.
     - **Distances under a transform, no change needed for Meso\***: a level is chosen by an instance's nearest
       distance against ranges in the geometry's units, the instance's and the object's scale used for its sphere
       alone. Meso\* builds a part's model in Å and scales the pose back, so the scales cancel. An instance scaled
       otherwise (a list's `scale`) changes level too near by its scale: open, in the vertex stage and the two
       culls alike.
     - **The far band, holds**: an object's least and largest distance (`lod`, in Å) and a geometry's levels
       together draw each copy in its band at its level: the culls test the object's range, a level's draw its own.
       Tested on a list seen whole, cut in two bands at its center's distance: the two bands cover what the whole
       does, nothing beyond it, for blob, Gaussian and molecular surfaces (GPU) and the cartoon. With levels a copy
       at the boundary is drawn by both bands (the cull's cell, not the copy, is tested); without, it is cut at
       its center. The object's overlap fade (`lod`'s third value) with levels: not tried.
     - **A host's hand, a hold**: `ParticleTargetRepresentation.setLevelsHeld` (the levels' `setHeld`): while held
       no level is made, made again about a view or let go, what is made draws on; released, the view is told again
       (`levels-of-detail.md §3`). Not a prop: a props change makes the levels again. Tested: held near the copies
       the coarsest's object alone is drawn, as at the coarsest grid; released the finer ones are made. Not there: a
       bound on a turn's time (a turn makes by a cost, `TurnCost`, never timed against a host's 100 ms), and the
       hold for a structure's own levels (the built trace's, the surfaces').
     - **WebGL2, a cartoon as a mesh**: where a backend draws no tubes a cartoon target is the tube's surface in a
       mesh (`createPolymerTraceTubeMesh`: the vertex stage's maths on the CPU, from one grid coarser than the
       tube's finest, three coarser grids as the mesh's levels with `lodTolerance`; no far level), not spacefill; a
       pick names the residue as the tube's. The surfaces fall back to the CPU's with their levels. Tested on the
       native GL backend (`gl@next`, 10.0.0-rc.2: the pinned 8.1.6 has no binary for Node 24 on Windows). Not
       looked at: its cost for a model's many targets (a mesh a target, hundreds of vertices a residue at the
       finest grid), nor its looks by eye.
     Then the store's parts move its populations from flat objects into pages, the same props.
   - **Where the levels come**: on flat targets they are there (part 0 makes them Meso\*'s to use); on the store
     in part 3 (a mesh's ranges of indices, by member), part 4 (a trace's patterns) and part 5 (a surface a level,
     made as wanted). Part 1 alone draws a mesh target at its one level.
   - **The order by that**: 0, 1 (any mesh target, a least distance), 3 with ranges by member, 4, 5 driven by a
     host, then 2 and 6.
6. **The fallback** (blocker 6), and the molecular surface as a target type on the same path.

Each step is its own commit, measured on PetWorld from the whole, from 0.3 of the distance and from inside a target.

### Step 1, done: a target as an arena surface

`tryUseGpu` of a Gaussian surface target (off by default, experimental): the surface of its elements (a structure's
or sites') extracted into the vertex arena (`createPositionGaussianSurfaceTextureMesh`), a `TextureMesh` the target
visual draws at its copies as any geometry. Blocker 2 is no blocker for a target visual: such targets merge, are culled
on the CPU and on the GPU and draw as the CPU mesh does (300 copies of crambin; five targets of 200 copies).

- **Merging by arena**: a list's surfaces are in more than one arena (PetWorld: two), and the particle
  representation merged a type whole or not at all (150 objects unmerged, a frame of 175 to 389 ms). Its groups are now
  a type and an arena (`mergeRenderObjectsByType`, `getMergeArena`).
- **PetWorld, every target at 4 Å** (a temporary clamp, the grid on-demand levels would load first; WebGPU, a fast
  GPU, one run a case):

  | | representations | frame, whole | frame, from 0.3 | GPU geometry |
  | --- | --- | --- | --- | --- |
  | CPU mesh | 1330 ms | 34.4 ms | 22.7 ms | 50 MB and 260 MB of storage |
  | GPU | 284 ms | 39.1 ms | 24.7 ms | 220 MB of storage |

- **At a target's own quality** (Auto: 1 Å or finer for small targets) the extraction asks for about 24 GB and draws
  nothing: an arena surface's vertices are not shared, several times a mesh's bytes. The finer grids are for the
  levels made as copies come near alone (step 4); till then `tryUseGpu` is for coarse grids.

**Left of this step**
- Poses: a texture mesh's instances are matrices (33.5 MB on PetWorld, a mesh's poses 2 MB); as poses they do not
  draw (tried).
- A page store's members and a template's expansion: not tried, kept on the CPU mesh (`createTargetMember`).
- No test keeps the merge by arena (two arenas need a large list); the multi-target case was a throwaway.

### Steps 2 to 4, done: finer levels as a copy comes near

A Gaussian surface target made on the GPU (`tryUseGpu`) with a tolerance (`lodTolerance`) is in levels that are
surfaces of their own, as a structure's units are: the coarsest grid of every target when the list is made, a finer
one of the targets a view has a copy near, made as it draws them and let go over `lodMemory`.

- **Wants by the nearest copy** (`MergedWants.byInstance`, `tellWants`): a member of many instances is told by the
  nearest of its instances the frustum holds (the instances' spheres the caps' cut keeps), not by the bounds of them
  all. Every instance of every member is read, so a moving view is looked at once in 100 ms at most
  (`WantsByInstanceMs`, 2 to 3 ms a frame on PetWorld otherwise) and a view that stopped between is told again
  (`MergedWants.late`).
- **The policy lifted out** (`repr/levels-on-demand.ts`, `createLevelsOnDemand`): what a level holds, what a view
  wants, a turn's makes, which of an item's levels is drawn where and what is let go, by item ids and a host that
  makes and drops the geometries. `UnitsLevelsRepresentation` is on it (its tests as they were), and the particle
  target representation.
- **The targets' levels** (`ParticleTargetRepresentation`, a flat list's target visuals): a visual a level and
  target, the coarsest by the target's id and the finer ones past the ids, each merged with its level's alone
  (`MergeableEntry.group`; a level's group merged at any count, its cull telling the wants). The ladder is the same
  for every target (`GaussianSurfaceTargetGpuLevelGrids`: 1, 2, 4 and 8 Å; a level's range as a unit surface's); a
  target is made no finer than its quality's grid, and with the quality by its size (`auto`) no finer than 2 Å
  (`GaussianSurfaceTargetGpuAutoGrid`).
- **Why 2 Å with `auto`**: the 1 Å level is four times the triangles and the bytes for a difference seen only with
  a copy filling the view (by eye: rounder creases). PetWorld from 0.05 of the distance with the 1 Å level: a frame
  of 54.6 ms and 1.5 GB of storage, against 23.4 ms and 377 MB without.
- **A cap's cut** skips a member drawn at none of its levels (a level that is a geometry of its own, another drawn in
  its place): no instance of it read.

**PetWorld, quality by size, tolerance 4** (WebGPU, a fast GPU, median of 3 runs after a warmup; the CPU mesh's and
the blob's one run):

| | representations | whole | from 0.3 | from 0.05 | from 0.05, no solid interior | GPU geometry from 0.05 |
| --- | --- | --- | --- | --- | --- | --- |
| Gaussian, GPU, levels as wanted | 0.26 s | 8.3 ms | 5.3 ms | 23.4 ms | 5.0 ms | 377 MB of storage |
| Gaussian, CPU mesh in levels | 65 to 85 s | 7.1 ms | 6.0 ms | 135 ms | | 2.5 GB |
| Blob, CPU mesh in levels | 2.4 s | 2.0 ms | 2.4 ms | 4.0 ms | | 41 MB |

The whole and the view from 0.3 want no finer level (every copy past the coarsest grid's start at a tolerance of 4):
84 MB of storage. From 0.05, 28 of 111 targets in view have a copy within a finer level's range.

**Left of these steps**
- The solid interior's cap from inside: 10 ms of the 15 ms from 0.05, all on the GPU (see below).
- A level's visual makes its instances again: their bytes once a level (33.5 MB a level for all of PetWorld's), and
  about 30 ms of a turn for a target of 242 k copies. The instances shared by a target's levels is what the page
  store's members would give (step 5).
- A turn waits on the extraction (most under 40 ms, one of 0.8 s seen); how much of it blocks a frame is not
  measured.
- The memory to keep counts the levels' surfaces, not their density textures (181 MB from 0.05) nor the instances.
- A target alone in its level's group and not culled on the GPU is merged for its wants; a level's group that cannot
  merge (the members' values apart) stays at the coarsest grid.
- Marks and layers on a level made later: applied as the visuals' are, not tested.
- A page store's members, a template's expansion, WebGL2, the viewer: not tried.

### The cap's cost from inside

PetWorld from 0.05, quality by size, tolerance 4: 23.4 ms with the solid interior, 5.0 ms without. Where it went:

- **A copy cut was drawn at every level its sphere reaches** (`cutSegment`, as the culls' lists are): the vertex
  stage drops it at all but one, after running the vertices, and the copies cut are the nearest and finest (40% of
  the caps' vertices). A cut's draw is now of the one level of the copy's nearest point (levels of ranges; within a
  margin, `CutLevelMargin`): 23.4 to 16.3 ms.
- **The cut looked at every instance** of every member the plane's sphere test passes, a level's object each: 6 ms a
  frame on the CPU. It now walks the instance grid's batches and cells (above `CutInViewInstances`, the near plane's
  cut): 6.7 to 3.1 ms of a frame's CPU. The frame stays at 15 to 16 ms: it is bound by the GPU.
- **What is left is the copies' triangles, twice** (the mark and the fill): about 470 copies a frame, nine tenths of
  their vertices those of copies with a sphere of 200 Å or more (round ones: a box about the vertices rejects 7% of
  them, tried and dropped). A structure's surfaces pay it too: `solidInterior` is on by default for the Gaussian, molecular and blob surface representations (off in the geometries' own params, and for the cartoon); the cost there is not measured apart.
- **Tried, not kept: the cap at the coarsest level** (6.7 ms): its outline is not the surface's, holes and rims at a
  copy filling the view (by eye). One level coarser is the same in kind.

Ways on, none taken: the fill as one triangle over the view where the interior color is uniform (half the caps'
vertices; a cap then has no marking, picking or color of its copy); the cap by the back faces in the main pass (no
pass of its own; another copy inside a cut one shows through); the cap a level coarser (by eye).

**Caps in the long run** (a review, nothing built). A cap answers one question a pixel: is the cut's point inside
the solid. Impostors answer it in the fragment stage (no pass). A mesh answers it by counting its faces behind the cut
(the mark), then draws its back faces again for the color (the fill): two passes of the triangles of what is cut, an
object at a time. That cost is by triangles, and levels make the cut copies the ones with the most.

- **By the field** (proposed for the surfaces made of one: Gaussian, molecular, blob): the cut's point looked up in
  the density the surface was extracted from, a quad a cut instance at the cut, no triangle drawn; by pixels at the
  cut, whatever the grid. Needs a field kept a surface and level (today one density texture is shared and
  overwritten by each extraction), its bytes within the memory to keep, and the group by the field for the cap's
  color and picking. The mesh path stays for meshes without a field.
- **The fill without the triangles** (a small step on the mesh path): where the interior color covers the surface's
  (its alpha 1) the fill is one triangle over the view by the stencil. Half the caps' triangles; a cap then is not
  marked nor picked by its instance.
- **Not proposed**: the nearest face in the main pass (a back face seen is a cap: no pass; what is inside a cut solid
  shows, and a culled or faded face miscounts); a coarser level for the cap (its outline is not the surface's).
- **A page store has no cap at all** (step 5, part 5: its copies are not on the CPU to cut by). Whatever draws the
  cap, a store needs the copies a plane cuts from its cull: a cut region in the kernel, as the ghost's. That part is
  common to the mesh path and to the cap by the field (a quad a cut instance is drawn from the same records); the
  mark and fill by triangles on top of it is what the field would replace. So: the cut region with either, the
  triangles' passes on a store only if the field is not taken up first.

### Not solved by this

- From inside a dense model many targets have a copy near: their finer levels are wanted, and the memory is that of
  the levels in view (`lodMemory` lets go only what no view drew lately). What saves is that a level is made only
  down to what its nearest copy needs, and that the extraction costs milliseconds.
- A picture or an export draws the levels there are.

## The cartoon on the GPU: one visual, and a particle target's

The trace drawn from control points (step 9, `polymer-trace-tube`) becomes the cartoon's trace where it can be drawn:
the same visual as the built mesh, behind `tryUseGpu`, and what a particle target's structure is drawn as. It has no
vertices of its own (48 B a residue, once a unit or target), and its levels cost no build: what makes it fit a list of
many copies.

### What the built trace does that it does not

| The built trace (`polymer-trace-mesh.ts`) | The trace from control points |
| --- | --- |
| Coil, helix, sheet, nucleic and coarse spans, their profiles and sizes | done |
| Caps where the kind changes, a sheet's arrow (`arrowFactor`) | done |
| Tubular helices (`tubularHelices`: the helix axis' points, a round tube of 1.5 the width), `roundCap` | done |
| A nucleic span from 0.3 of the way (`NucleicShift`), others from 0.5 | done |
| A chain's ends out by the overhang (`OverhangFactor`) | not done |
| A chain of one residue a sphere | not drawn |
| `linearSegments`, `radialSegments` any number; 2 around a ribbon, 4 a plank | five grids (16/32 to 1/2), the finest by the quality |
| The frame turned by angle between points | done |
| A mesh: every pass, clip variant, export, WebGL2 | cylinders' tube items: WebGPU; clipped by pixel and by instance, capped where solid, culled on the GPU, drawn unmerged with levels (step 3) |

Parity within reason: the first six rows and the frame, and every pass and clip variant a mesh has. Not sought:
segment counts off the grids (the nearest grid at least as fine), a level's exact triangles.

Either side may change to meet the other: where the built trace's way is an accident of its builder and the control
points' way is simpler or better, the mesh is changed. Candidates, each judged by the parity images: the mesh built
from the frames by unit (`getPolymerTraceFrames`: one walk of the trace for both, rotation minimizing frames in one
place, the mesh's own interpolation of normals gone); its segments the grids' (16/32 to 1/2, its levels the same
ladder); a span's start at one fraction for all kinds, or the nucleic 0.3 in the frames; the overhang and the caps'
shape as the vertex stage makes them. A change to the built trace's default look is user-facing: shown by image, then
a changelog entry.

### One visual

- `PolymerTraceVisual` picks its geometry as the element spheres pick an impostor: `tryUseGpu` and a backend that
  draws tube items (WebGPU) the control points, else the mesh. `polymer-trace-tube` leaves the cartoon's visuals;
  `tubeLevel` stays the finest grid of a custom quality.
- Where a mesh is asked for (an export, a geometry read by its vertices), the mesh is built: the builder stays.
- `lodTolerance` is the one parameter for both; `lodOnDemand` and `lodMemory` are the mesh's alone.
- Off by default until the parity images are signed off by eye; then on.

### A particle target's cartoon

- **A structure target** (`kind: 'structure'`): a target type `cartoon` beside spacefill and the surfaces. Its
  geometry is one tube of its units' frames (`getPolymerTraceFrames`, the chains' ends by the points before and
  after), the secondary structure attached when the target is made. A copy's level by its distance through the
  merged culls, as the structure's units are. The target visual and the merge take cylinders' tube items.
- **A sites target** has positions, radii, elements and chain runs: no residues, no trace atoms, no secondary
  structure. It needs its trace: the frames as they are drawn, made where the sites are (a pack's writer, from the
  structure it has; settled), not the atoms to make them from (a coarsened target, `ParticleSites.coarsen`, has lost them).
  A residue: position (int16 x, y, z by the sites' origin and scale), normal (2 B octahedral), kind, and a byte of
  cap bits and the points before and after: 10 B. With them a residue's first site, for a color by site or a
  marking (4 B; left out where a target is colored whole). `ParticleSites.trace`, a block of the pack format
  (unreleased: changed freely).
- `computePolymerTraceFrames` splits into the walk of a unit (what it reads of a structure) and the frames from
  plain arrays, so a writer and a reader share it.
- Colors: a target whole, by chain (the trace's chain runs), by secondary structure (the kinds). Sizes uniform.
- Farther than the coarsest grid (1/2: four triangles a residue) a target is its blob or a proxy: another kind's
  geometry as a level (step 8), not part of this.

### Steps

1. **The parity images** (done, below): a headless test drawing the mesh and the control points at the same segments, a feature a
   case (the table's rows, the passes, clipping, transparency, marking), their difference the measure. Shows what is
   off before anything is changed.
2. **Geometry**: the nucleic span's start, the overhang, the sphere of a single residue, tubular helices (flat caps
   first, round ones if a ring pattern gives them), rotation minimizing frames by unit; a difference closed from the
   side that is simpler to change, the mesh built from the frames by unit where that removes it.
3. **Drawing** (done, below): the cylinder clip, the GPU cull's records of a pattern a level, an unmerged draw with
   levels, the solid interior's cap.
4. **One visual** (done) behind `tryUseGpu`, the fallback to the mesh; 3j3q and 4v5a against the mesh, by the
   benchmark and by eye.
   - `visual/polymer-trace.ts`: `PolymerTraceVisual` chooses (`chooseVisual`, as the element spheres) the control
     points with `tryUseGpu` and a context that has the tubes' program, else the built mesh
     (`PolymerTraceMeshVisual`); no context: the mesh. One set of params (`PolymerTraceParams`: the mesh's, and
     `tubeLevel`, `tryUseGpu`). `polymer-trace-tube` is no visual of the cartoon's.
   - Off by default. Switched on a live cartoon the visual is made again (a test: tubes for the trace's mesh, the
     other visuals' meshes kept, about the same image, the mesh's image again once off).
   - WebGPU, a fast GPU, median of 3:

     | cartoon                                | frame, whole | frame, inside turning | representations | GPU geometry |
     | -------------------------------------- | ------------ | --------------------- | --------------- | ------------ |
     | 3j3q mesh, 8/16                        | 5.36 ms      | 1.08 ms               | 1.96 s          | 1.77 GB      |
     | 3j3q mesh, 8/16, levels (tolerance 2)  | 0.41 ms      | 0.87 ms               | 4.56 s          | 2.50 GB      |
     | 3j3q control points, 8/16              | 6.04 ms      | 1.27 ms               | 0.12 s          | 7 MB         |
     | 3j3q control points, auto, levels      | 0.40 ms      | 0.52 ms               | 0.12 s          | 1 MB         |
     | 4v5a mesh, 8/16                        | 0.56 ms      | 0.51 ms               | 0.19 s          | 117 MB       |
     | 4v5a control points, 8/16              | 0.62 ms      | 0.53 ms               | 0.02 s          | 7 MB         |

     At the same grid the control points' frame is about a tenth over the mesh's (the vertex stage's work); the
     row with levels is at the auto quality's grid, not the rows' above. Both hold about 65–80 MB of textures beside.
   - A geometry export builds a tube's surface on the CPU (`createTubeMesh`: the vertex stage's code again, at a
     grid by the export's quality; drawn against the tube in a test). Open: `lodOnDemand` and `lodMemory` are read by the mesh alone and still shown; WebGL2 not run (the mesh
     by the choice); on by default once the images are signed off.
5. **The structure target's `cartoon` type**, with levels by a copy's distance. Done but for the frames from plain
   arrays (with the sites' trace, step 6: nothing reads them before).
   - `type: 'cartoon'` of the targets' structure params: a target's geometry one `Tubes` of all its units' frames
     (`createStructurePolymerTraceTube`; the point writer shared with a unit's trace), one group (a target is colored
     and marked by its particle), a uniform size and the cartoon's default sizes and profiles (the targets' flat
     params have no room for the trace's: `sizeFactor` is the spacefill's). The secondary structure is attached where
     the geometry is made, not where the target is.
   - The finest grid by the target's quality (`linearSegments`), `lodTolerance` its levels from there: a copy at the
     grid of its distance by the merged culls, the CPU's and the GPU's.
   - Where the backend draws no tubes (WebGL2), and for a sites target (no trace yet): spacefill.
   - Tests: the tube of 1cbs (a point a residue, one chain end, wide points where helices and sheets are, levels
     with a tolerance, made again by the finest grid only with levels); headless WebGPU, 300 copies of crambin: tubes
     drawn, the grids 16/32 and 2/4 told apart from inside a copy, with levels the copy a view is in as the finest
     and far copies coarser, the same culled on the GPU.
   - Open: not measured on a mesoscale model (PetWorld's targets are sites; none with structure targets at hand); a
     target of a chain over 2,048 residues is not cut into pieces (the GPU cull falls back to the CPU's for its
     object); the page store and templates not tried (a flat list only); the trace's sizes, profiles and tubular
     helices are not params of a target.
6. **The sites' trace**: the model's type, the pack's block and writer, the reader; a sites target's cartoon. Done.
   - `ParticleSites.trace` (`ParticleSiteTrace`: positions, directions, kinds, caps, neighbors a point: a unit's
     frames as they are, so a trace is drawn by `createFramesPolymerTraceTube` with nothing of a structure), kept
     where sites are coarsened; the pack's block `site.trace` (10 B a point), read whole and by range (a tile
     provider's targets).
   - A sites target with a trace is drawn as a structure target is (`type: 'cartoon'`); without one as spacefill.
   - A trace is made in the model package: the trace iterator and the frames are there
     (`props/computed/polymer-trace/`; graphics' `visual/util/polymer` re-exports the iterator),
     `createStructureSiteTrace` (`formats/particles/site-trace`) makes a structure's, and the mmCIF particle reader
     makes its targets' where asked (`traces`: a model built of the file for it, loaded only then; a target a model,
     PetWorld's, or a chain's units of the first model), the secondary structure the file's or computed. The pack
     CLI: `--traces`.
   - Tests: a pack's round trip of a trace (kept coarsened); a trace's tube the structure's, through `pack` and
     `unpack` within the sites' grid; headless WebGPU, 300 copies of crambin as sites of a pack read back: the
     structure target's images.
   - PetWorld by the pack CLI with `--traces`: 2.7 s for the pack (39.9 MB), 148 of 150 targets, 188 k points in
     2,026 chains (1,120 of one point), steps of 3.8 Å, helices and sheets by DSSP. Drawn whole without a range it
     is seconds a frame: the coarsest grid is still 8 triangles a residue, 2.5 G triangles over the 517 k copies; a
     grid coarsens around and along a residue, never skips one, and sub-pixel copies are not dropped.
   - **A cartoon target is a near entry** (decided): drawn within a distance by the representation's `lod` (min,
     max, overlap), another representation of the targets (spacefill, a blob surface) beyond it. So no far levels of
     fewer points now; kept in mind for later: a far level built into the tube (every k-th point, a pattern over a
     stride of items, chain ends lost), so a cartoon target needs no second representation. Tubes keep to the range, on the CPU's cull and the GPU's (300 copies of crambin: nothing drawn
     beyond it, as spacefill).
   - **A cell across the distance range culled by its instances** (done). The cause of PetWorld's frames of
     seconds: the CPU's cull drew a cell's instances whole where the cell reached the range (a target's cells 200 to
     3,400 Å, the range 100 to 400 Å), 5 G triangles a frame run to be dropped by the vertex stage. Now a cell not
     within the range, or within more than one level of ranges, has its instances looked at one by one (their
     spheres, the frustum, the one level of each; cells of up to 4,096). PetWorld, the cartoon within 400 Å with
     levels: 5 G triangles a frame submitted before, the copies in range after.
   - PetWorld's cartoon draws as it should (helices, sheets with arrows, coils, caps; by eye, from 150 and 40 Å
     off a copy). An image (640 px, read back, this GPU, one run, a turn a frame; from 3,000, 150, 40 Å off a copy):
     spacefill 52, 46, 56 ms; the cartoon within 400 Å with levels 216, 138, 153 ms, without solid interior 87, 56,
     56 ms; without levels 611, 927, 917 ms; with levels and no range 6.5, 3.0, 1.7 s. Earlier figures and the
     'fragments' here were a test camera's (a clip radius of 0.01 Å: a slab drawn), not the drawing's.
   - The span before a sheet's arrow is closed at its end (its ring is not the arrow's wider first): an open end
     is no solid's, and its inside was capped as cut where a copy is at the near plane (`solidInterior`).
   - **A cartoon target has no solid-interior cap** (decided: a cartoon needs none): its tubes are drawn without,
     whatever the targets' `solidInterior`. PetWorld, the cartoon within 400 Å with levels: 71, 47, 55 ms an image
     (was 216, 138, 153 ms), spacefill's 52, 46, 56 ms.
   - **A target's traces of more points than a run's (2,048) in pieces**: a visual a piece (the target's instances in
     each), a piece a run's points with the two beyond each cut hidden, so one record of a GPU cull draws it. PetWorld:
     49 of its 148 traced targets, 199 tube objects for 149. Superseded: a target's tube is one geometry of any count,
     its grids' shared indices of the largest member's points (see the store's part 4).
   - **Targets of two finest grids were not merged at all** (found here): an object is of one set of level ranges, and
     the whole group of a kind failed the check. A group is now a set of ranges (`mergeRenderObjectsByType`): PetWorld's
     tubes three merged objects for 199. No test of its own yet.
   - **The GPU cull against the CPU's on PetWorld's tubes, a frame of the canvas** (a turn a frame, CPU and GPU, median
     of 9; from 3,000 and 150 Å off a copy). Within 400 Å: 9.1 and 5.7 ms on the GPU cull, 5.9 and 4.4 ms on the CPU's.
     Without a range: 14.5 and 8.7 ms against 32.2 and 9.5 ms. The GPU cull's cost is fixed (its kernels over every
     instance, a record a member and level a pass: 688), the CPU's by the cells in range: with a near range the CPU's
     is the cheaper by 1.3 to 3 ms, `gpuCulling: 'auto'` picks by the instance count alone. Not changed.
   - **The image times above are not frame times**: an image (`getImageRaw`, its pass and read-back) is 45 to 85 ms
     where the canvas's frame is 4 to 9 ms. They compare cases, no more.
   - **Open: without levels** the near view is 0.6 to 0.9 s an image: every copy in range at the finest grid.
   - A range's far end is a distance: `lod` of (400, 0) draws nothing, the representation beyond needs a large max.

7. **A page store's members and a template's expansion** with tube items (with the surfaces' step 5); pieces of a
   long chain.

### The parity images (step 1, done)

`webgpu-polymer-trace-parity.test.ts`: the mesh and the control points' trace at the same segments, 512 pixels, the
share of the mesh's pixels where one covers and the other does not, and the mean difference of the shades where both
do. Its bounds are today's differences, lowered as they are closed.

| Case | Coverage apart | Shade | What is off |
| --- | --- | --- | --- |
| 1crn whole, close, a chain's end | 3.0–3.3% | 5–8 | a chain's ends (the overhang: a bar at a sheet's and a coil's end), a helix's edges by a pixel |
| rounded, square helices; sizes; 16/32 | 2.5–3.8% | 6–7 | the same |
| transparent, marked, a clip plane | 2.8–4.8% | 5–13 | the same: the three are drawn |
| 1tup whole, a nucleic strand, elliptical | 1.1–1.4% | 4–5 | a strand's ends |
| coarse (8zzh) | 0.4% | 1.4 | nothing seen |
| 2 along, 4 around | 12% | 29 | a sheet's quads cut the other way (its facets seen), a helix a plank on the mesh |
| 1 along, 2 around | 3.3% | 15 | the facets of a sheet |
| tubular helices (not in the test) | 39–45% | 18–29 | not done |

So the default look is near: the overhang and the frames are what is left of it, then tubular helices. No GPU error in
any case. Not drawn here: a chain of one residue, the cylinder clip, the solid interior, an unmerged draw with levels.

### The geometry (step 2, in part)

Done in the vertex stage and the frames, the mesh unchanged:

- **A chain's ends** out by twice the height along the curve (the mesh's overhang): the rings a chain's end folds.
- **The tension** the mesh's: a span's own, eased to the standard one towards a cap.
- **The frame's turn** by the angle between two points' directions, evenly along a span (eased as a smoothstep was
  farther from the mesh: 3.2% against 2.5%).
- **Tubular helices**: the frames with a helix's points on its axis (`PolymerFrameKind.HelixTube`, kept apart from the
  ribbon's by the flag), a round tube of 1.5 the width. Flat caps.
- **A chain of one point** a sphere of twice the height, the rings its circles. Not drawn in a test: no structure
  with one at hand.

| Case | Coverage apart, before | now |
| --- | --- | --- |
| 1crn whole / close | 3.3% / 3.3% | 2.5% / 2.4% |
| sizes | 2.5% | 1.3% |
| a clip plane / marked | 4.8% / 2.8% | 3.9% / 2.1% |
| 1tup whole / a nucleic strand | 1.1% / 1.3% | 0.9% / 1.0% |
| tubular helices, whole / close | 39% / 45% | 5.1% / 3.8% |
| 2 along, 4 around | 12% | 11% |

Left of it:

- A tubular helix's ends: the trace continued straight beyond a helix's first and last point, by points 1.5 Å apart
  away from its neighbor in the helix (`TubeStraightStart`, `TubeStraightEnd` in a point's code; the built trace's
  iterator does the same for a helix's first and last residues), whatever the chain goes on with: the coil next to it
  still goes to the helix's point. So also at a chain's end (no overhang of the helix's height). A helix of one point
  as before. Tubular helices 5.1% / 3.8% apart before, 1.8% / 1.4% now.
- Four around are the mesh's plank: four vertex ids a ring more than the finest grid's (`TubeCorners`), the corners
  of the rectangle of a profile's whole width and height, the grid's alone, its sides shaded by their faces (a
  corner is one vertex of two sides). 2 along, 4 around: 11% apart before, 4.1% now. Two around (a flat strip) as
  before.
- Round caps (`roundCap`, of tubular helices; `TubeRoundCaps` in a point's code): the half span next to a cap in
  half its rings, back by the cap's radius towards its end, the other half the quarter circle to the pole at the
  span's end (the mesh's); flat at four around. 7.9% apart from the mesh close up before, 2.3% now.
- The nucleic span from 0.3 of the way from the point before to as far to the next (`TubeShortSpan`, the mesh's
  `NucleicShift`): 1tup's strands 1.0% apart before, 0.9% now.

### The drawing (step 3, done)

- **Clipping** was drawn already: by pixel in the fragment stage, by instance in the vertex stage (a chain whole),
  the ghost pass with them. What a tube lacks of a cylinder's is the skip of the test where no clip object is near
  (`vClipSome`): not needed.
- **A solid interior's cap**: a tube's surface is closed and its outward faces are front faces, so its caps are the
  stencil's as a mesh's (`DrawFact.SolidInterior` for `dTube`; the mark and fill passes in the tube's fragment
  stage, the mesh's code). At the near plane and at a clip object; a cut instance's cap at its level.
- **Culled on the GPU**: the culler's record of a segment and level holds the indices of the level's grid (the
  items the segment's, the base vertex by the finest grid's vertices an item), the draw binding a level's indices
  as before; the finest grid in the layout's key. A record is one draw, so only where a segment's items are a run's
  at most (`TubeChunkItems`, 2048 residues a chain: else culled on the CPU), and not paged.
- **Unmerged with levels** was drawn already (a level's list by its grid): now in a test.

`webgpu-tube-levels.test.ts`: a tube made by hand, as its own object, merged, and merged and culled on the GPU, is
the grid of its distance alone near, far and across the boundary. The parity test's cases with them:

| Case | Coverage apart | Shade |
| --- | --- | --- |
| capped (a clip plane's cut seen, tubular helices) / close (ribbons) | 5.0% / 4.0% | 4.8 / 8.8 |
| capped, levels by the distance; the same culled on the GPU | 5.0% | 4.8 |
| culled on the GPU, levels by the distance | 2.5% | 7.7 |
| 1tup, chains clipped whole | 0.8% | 2.9 |

Not drawn: a cap at the near plane (the camera in a tube), a cap of a transparent tube (the mesh draws none in the
blended pass either), a chain of over 2048 residues culled on the GPU (falls to the CPU's cull: not in a test).

### A geometry of its own, a long chain cut (before step 4)

The tube was prototyped on the cylinders: their data layout and texture, groups, sizes, marks, merge and item draws
were there. What that costs now: both stages of the cylinders' shader forked by `dTube` (the halves share their
inputs alone), a draw counted as boxes with the indices patched in where it is drawn, a solid interior that is two
things in one schema (an impostor's own cap, a surface's stencil), special cases in the draw facts, the culler and
the shader parity test. And a chain is one draw of a grid's shared indices: 2048 residues at most where a record is
a draw (the GPU cull).

**Two layers.** What is generic: items drawn by a shared pattern of indices (`ItemIndexPattern`: a sphere's quad, a
cylinder's box), here with a ladder of patterns (a level a coarser one of the same vertex ids, by the distance) and
pieces (ranges of the items with their own bounds). That is no kind's own: an item kind declares its patterns, and
the draws, the merge and the culls read a level's pattern and a piece's range without knowing the kind. What is the
kind's: the evaluator, the vertex stage's function from an item's data and a vertex id to a position and normal
(the tube's: a profile swept along a spline). Other evaluators the layer would carry, none built here: fibers and
streamlines (the same sweep, other points: the first test of it), shapes placed by an item's transform (blocks,
wedges, symbols, ellipsoids: a small fixed lattice). No framework of parametric surfaces: one evaluator is too few
to know its shape.

**The kind `tubes`** (`Tubes`; the name beside `mesh/builder/tube.ts`'s built tube: open)

- **Geometry** (`geo/geometry/tubes/tubes.ts`): the control points as now (12 floats a point: position, group, the
  direction across, half width and height, the neighbors and caps and profile, the arrow, the tension), the finest
  grid drawn, the levels by the distance, and its pieces (below). Params a surface's: a mesh's shading ones
  (`ignoreLight`, `celShaded`, `xrayShaded`, `transparentBackfaces`, `bumpiness`, `interior`, `solidInterior`), not
  a cylinder's (`sizeFactor` and `sizeAspectRatio` of an impostor, `doubleSided`: either side is a front face).
- **Renderable and shader**: `gl/renderable/tubes.ts` (its schema: the data texture `tTube`, the patterns, the
  finest grid), `webgpu/shader/tubes.wgsl.ts`: the vertex stage moved out of the cylinders', the fragment stage a
  surface's. The cylinders' schema, shader and draw facts back to what they were (`dTube`, `itemPatterns`,
  `itemLevel` gone; the shader parity test's exception with them).
- **The cap's code once**: a solid interior's mark and fill of a fragment (the cut's position, depth and normal) a
  chunk the mesh's and the tubes' fragment stages both use, not the mesh's copied.
- **A draw counted in its own indices**: by its shader code's pattern, the coarsest grid's (24 a point,
  `TubeCountItems`: the finest's 3264 a point would take a merged object's counts and bases past 32 bits at a
  million points), a level drawn its own pattern's of as many points. The merge's bases and counts and the culler's
  records need no patching by kind: a level's count and pattern are read as any item kind's with levels
  (`ItemLevelsSchema`: `itemPatterns`, `itemLevel`, `lodLevels`; `getItemListLevels`; a pattern's `runItems` for
  the runs a draw is cut in), `render-item.ts`, `merged.ts` and the culler name no tube.
- **Where a kind is listed**: `geometry.ts` (the unions, the draw count, the utils), `render-object.ts`,
  `shader-code.ts`, `webgpu/shader/programs.ts`, `renderable/schema.ts`, the merge's types and table
  (`merged.ts`), the draw facts (a surface kind: `DrawFact.SolidInterior`), `render-item.ts` (the levels' patterns
  by the kind, not by a value found), `units-visual.ts` (`UnitsTubesVisual`, its params), the mesh exporter (a tube
  exported is its built mesh: the visual keeps the builder).
- **WebGL2**: no program (the kind unsupported there, the visual the built mesh). Its vertex stage needs the vertex
  id and a texel fetch, both WebGL2's: a GLSL port is possible, later, if the tube is to be the default on both.
- Fibers and streamlines (built tubes, `addTube`) could be drawn by it: not here.

**A long chain cut into pieces**

- A piece is a run of a chain's points with its own bounds: drawn, culled and at its level by itself. Two pieces
  meet on a ring (a span's end ring is the same from either side, at any grid), also at different levels.
- A piece is a member of its own (settled, step 1): its points and the two beyond each cut, those held for their
  neighbors alone and not drawn (`TubeHidden` in a point's code), its own bounds; the instances again a piece (a
  merged object's rows: a pose 16 B a copy and piece). Not several segments of one member with one set of instances:
  an instance names one segment (`aSegment`), the culls walk a segment's instances into its own lists, and a member
  is a segment all through the merge.
- So the points are not one array: a piece's end spans are the chain's by the points it holds beyond its cut (four
  a piece at most).
- A piece is a run's items at most (`TubeChunkItems`), so a record is one draw whatever the chain: the limit gone.
  Its length: chains over a piece and a half (384 points) in pieces of 256 (picked: a ribosome's RNA a dozen pieces, a level and a cull a
  piece; shorter pieces are more segments and records). This is the pieces of Design 4a for this kind.
- Levels by a piece's nearest point: a long chain near the camera at one end is fine there and coarse beyond.

**Steps**

1. The pieces' form (done): members of their own with the points beyond their cuts hidden. A tube of twelve points
   cut in two is the tube whole to the pixel, as objects of their own, merged, and merged and culled on the GPU, at
   two grids (`webgpu-tube-levels.test.ts`; without the hidden bit it fails). Left to step 4: where a unit's tube
   becomes several members (the units visuals hold a geometry a group), the marks and colors of a piece (a group's
   index the chain's), a level a piece in a test.
2. The kind `tubes` (done): `geo/geometry/tubes/tubes.ts`, `gl/renderable/tubes.ts`, `webgpu/shader/tubes.wgsl.ts`,
   the trace visual on it (`UnitsTubesVisual`); the cylinders' geometry, schema and shader as before the prototype.
   The pattern levels are read by the draws, the merge and the culler as an item kind's. The three test files pass
   with their bounds unchanged. What differs from the prototype: no size theme cells (the sizes are the points'
   data), a data vertex a point (not two), `solidInterior` off by default as a mesh's. Open after it:
   - **WebGL2**: an object of a kind without a program is not added to a scene (`isRenderObjectSupported`), so the
     visual draws nothing there as before; not run on WebGL2.
   - **Export**: a tube's surface built on the CPU (`geo/geometry/tubes/tube-mesh.ts`), its data by control point.
   - The shader tests that read GLSL and WGSL side by side skip the program (`WgslOnlyShaders`): its data
     accessors and limits are not checked there.
3. The cap chunk shared with the mesh (done): `chunks/solid-interior.wgsl.ts` (the cap's position and the mark
   pass, its normal, its pick), read by `mesh.wgsl.ts` and `tubes.wgsl.ts`; no change of what is drawn.
4. Pieces (done): a units visual's builder says in how many pieces a unit's geometry is made (`pieces`, by the unit
   alone) and makes one (`createGeometry`'s `piece`); the merged units visual makes a segment a piece (the group
   again with its piece: found, updated, marked and told its level as any segment; its groups, colors and marks the
   unit's, so a pick and a loci need nothing). The trace: chains over a piece and a half (384 points) in pieces of
   256, each with the two points beyond a cut hidden and bounds of its own. A unit not merged is drawn whole (a draw
   in runs).
   - Tests: a hand-made tube of 2500 points in pieces of 256 is the tube whole, merged and on the GPU cull (the
     culler in use; the tube whole falls back to the CPU cull); a chain of 393 residues through the visual (two
     members, the points and hidden ones of each, marks across the cut, made again); its image against the mesh
     (whole, close, capped).
   - 4v5a (84 units, up to 2767 residues; WebGPU, a fast GPU, median of 3):

     | 4v5a cartoon                       | frame, whole | frame, inside turning | representations | GPU geometry |
     | ---------------------------------- | ------------ | --------------------- | --------------- | ------------ |
     | mesh, 8/16                         | 0.56 ms      | 0.51 ms               | 186 ms          | 117 MB       |
     | mesh, 8/16, levels (tolerance 2)   | 0.35 ms      | 0.50 ms               | 357 ms          | 163 MB       |
     | control points, 8/16               | 0.61 ms      | 0.53 ms               | 20 ms           | 7 MB         |
     | control points, 16/32 on, levels   | 0.35 ms      | 1.30 ms               | 20 ms           | 28–34 MB     |

     The last row's near pieces are at 16/32, four times the mesh's triangles: not the same detail as the rows
     above. Against the mesh at 512 px: 0.5% of the coverage apart whole, 0.6% close.
   - Open: a piece holds its unit's group textures whole (colors, marks: a unit's groups a piece); the pieces'
     length is picked, not measured; a piece's wants (finer levels made as a view wants them) have no geometry to
     make here; not run on a slow GPU.

Then step 4 above (one visual) on the new kind.

### Open

- The kind's name (`tubes`); a GLSL port or the mesh on WebGL2; the pieces' length.
- Which model to measure a target's cartoon on: PetWorld's targets are sites without a trace till a pack has one.
- The mmCIF particle reader's sites (from `atom_site` rows, no structure): no trace, the cartoon type not offered.

## Todo

What the built steps leave, by piece (each step's own text has the detail).

- **From the review after the merge** (verified by reading the merged code, nothing run; all fixed. Paths under
  `packages/graphics/src`: `T` = `repr/particles/representation/target`, `G` = `gl`, `PC` =
  `gl/renderable/merged-paged-culler.ts`, `M` = `gl/renderable/merged.ts`; line numbers as of the merge.)
  - **Fixed with a test that fails without the fix**: a level whose make throws asked for again; a merged visual
    made while its representation was destroyed disposed; a molecular surface target the GPU can't fit drawn by the
    CPU; a cartoon's mesh not made into another type's; a trace of no points not written (the pack writer); the
    tubes' finest grid (`itemLevel`) watched and compared by the merge key, the group key by it too, a merged object's
    layout not of it (`getLayoutMergeKey`: members that change it together keep their data); a merged object's
    levels the first member's with ranges where member 0 has none, the others' segment rows conformed to them.
  - **Tests' waits**: the timers a test waits for are module values it sets shorter and back (`LevelsOnDemandTimes`,
    `MergedWantsTimes`, `ArenaTimes`): the cooldown 500 ms, the arena's idle 1 s, the wants' 50 and 75 ms in the two
    level files. The two bands' test draws the blob surface and the cartoon once (their levels made with the visual;
    only the surfaces on the GPU make theirs as a view wants them).
  - **Fixed after the review by reading alone, no test**: a store object's arena buffers (`fillExtra` reads them
    again: an object of extras alone held none as its arena grew); a store's fifth surface object (a surface in the
    vertex arena has an object of its arena whatever `MaxStoreTypeObjects`: five arenas needed to see it); the pause
    and a page store's `updating` unset where an update throws (`finally`); the cut's spheres in the draw slots' order
    where a pending member's grid is built (`getCutSpheres`); the wants by the bounds as drawn, told again as the
    transient transform changes (a headless test of a preview transform did not reach the merged object's drawn
    transform through `canvas.update`: not traced); `wants.made` cleared by a read of all members alone; a freed part
    an empty array of its own; a page store's wants not told after a pool member's target changed (`mapping`); the
    dead guard of `letGo` (`units-merged-visual.ts`) now the segments a turn makes, not the plan's `seg.need`;
    `getVertexBox` by `Box3D.fromPositionArray`; the tubes' mesh's own vector math commented; a page store object's
    compacted lists back to the predicted ones where another object's cull wrote its records (no test reaches a store
    of several objects with occlusion and a still view).
  - **Fixed in the review by reading alone, no test**: a store's second occlusion phase with several objects;
    the tubes' index buffers and draw lists; the GPU cull's level counts; the near plane's cap over 1,024 copies;
    GPU surfaces freed; layers on levels made later; a removed representation adding itself back; the ray pick.
    The pick inside a level's member update (seen in the viewer on postsynstubby, blob to Gaussian) not
    reproduced headless.
  - **Local alone**: `webgpu-image-tiles`, `webgpu-motion-blur` and `webgpu-sphere-raster-split` (over its 120 s
    in the whole suite) fail on this Windows machine with or without this work; they pass in CI.
- **Decided for later**: the solid interior's caps (their cost, a store's missing cap, the long run), templates on
  a store of several objects (instance compositions reused without their memory again), a target's long chains in
  pieces (above), the fade (below).
- **The trace drawn from control points** (step 9)
  - **A particle target's long chains in pieces, on flat lists and in a page store** (needs planning, after this
    work): a copy's parts at levels and culled apart as a structure's chains are (over 384 points in pieces of 256),
    and a grid's indices then of a piece's points (no memory limit to set). What to settle: a piece is a member
    holding the target's instances again (PetWorld's largest target, 17,544 points, 69 members for one: its
    transforms and cull data as many times, not measured); a store's slot names one member a target today, pieces
    need a group of members a slot; the piece size is the structure's, picked and not tuned.
  - Rotation minimizing frames in the frames by unit: measured, not needed. The vertex stage turns by the angle
    between two points' directions now (not a linear mix); over the spans without a cap of 1crn, 1tup and the p53
    model (27, 271, 206) the direction across, before it is normalized, is 0.62 long at least (none near the curve's
    tangent), the turn is even in all but 2 of 1tup's (a step over three times the mean), and in the 4 to 7% of spans
    where a sign carried along the curve (the start's direction turned by the tangents' rotation) differs from the one
    by the dot product the turn is as long either way (110° on average: the curve bends there). 11 to 18% of those
    spans have directions over 60° apart.
  - An export does not apply wiggle: no geometry export does, by design.
  - **A far level** (done): after the grids a pattern of its own (`TubeFarItems`, four vertex ids a point after its
    grid's), a strip across the view from every fourth point of a chain to the one four on (or the chain's last), as
    wide as the profiles' mean, a CSS pixel at least; a point's place in its chain in its code (from a piece's first
    point drawn, so pieces join). The other points' strips collapsed in the vertex stage. A level as any: the last
    of the list by the distance, from where a pixel covers 5 Å over the tolerance; `tubeLevel` 5 draws it alone.
    Of the six patterns the culls' four are the two finest, the coarsest and the one between (grids 16/32, 8/16,
    2/4 and the strips from the finest): without the second finest a near view was slower (more drawn at the
    finest). A chain of one point has no strip; a strip is its first point's color and group; not closed, so no
    solid interior's cap of it.
    PetWorld's cartoon whole, no range, a frame with the GPU's work (640 px, the GPU cull, from 3,000 / 600 / 150
    Å, without the far level then with it): tolerance 4: 15.6 / 9.5 / 8.9 ms, 10.1 / 6.7 / 6.9 ms; tolerance 2:
    20.5 / 15.6 / 10.9 ms, 12.5 / 13.5 / 9.4 ms; on the CPU's cull 52.8 / 20.5 / 19.1 ms, 32.0 / 17.7 / 13.6 ms.
  - Left of the far level: sub-pixel copies are still drawn (a strip a pixel wide each: no drop, no fewer strips a
    copy farther off); its error a constant, not the trace's.
  - A piece's length (256 points of a structure's chain, a draw's items of a target's traces) is picked, not
    measured; a piece holds its unit's color and marker textures again.
  - `auto` quality could ask for a finer grid on a large structure (3j3q from inside: 0.60 ms from 16/32, 0.53 from
    2/4); without a tolerance a medium quality is 16/32 for all (21 ms on 3j3q).
  - WebGL2: the built mesh by the visual's choice, not run (the native GL backend has no binary for this Node on
    Windows and no compiler here). Not tried in the viewer after the level by the distance.
- **A particle target's surfaces and cartoon**: `lodTolerance` 4 and `tryUseGpu` on by default (the Gaussian
  surface's levels made as a view comes near, a cartoon's copies at the grid of their distance).
  - A molecular surface (`type: 'molecular-surface'`, `target/molecular-surface.ts`), of a structure's elements and
    of sites. With `tryUseGpu` extracted on the GPU by the structure's kernels from positions
    (`createPositionMolecularSurfaceTextureMesh`), its levels the Gaussian surface's (grids of 1, 2, 4 and 8 Å, the
    finer ones made as a view comes near a copy, let go over `lodMemory`); else a mesh on the CPU with its levels at
    2, 4 and 8 Å. A target of one element on the CPU. Not measured on a model; a field the GPU can't compute (the
    CPU's bricks) not tested for a target.
  - **A target's coarsest grid by its thinnest extent** (done). The cellPACK HIV-1 model's lipids (49 to 52 sites,
    6 Å across) all but disappeared zoomed out: at the levels' 8 Å grid a lipid's molecular surface is 0 to 16
    triangles (450 at 2 Å; its Gaussian surface 24 to 32), and a surface made on the GPU had every target's coarsest
    level at that grid, unchecked. Now a target's levels are of no grid coarser than its thinnest half extent (its
    principal axes' box, of 2,048 of its points at most) out by a site's radius (`getSurfaceMaxGrid`): a lipid's 4 Å,
    a ligand's of 20 sites 2 Å, a protein's 8 Å as before. On the GPU a coarser level is made at that grid over its
    own range (`capSurfaceLevels`: every target's ranges the same, a small target's surface twice); on the CPU no
    level of a coarser grid (the level before's, as where a grid's surface does not cover the finest's). Molecular
    and Gaussian surfaces, structure and sites targets; not the blob surface (its blobs' size its grid's). HIV-1,
    640 px, a frame with the GPU's work from 2,500 / 700 / 250 Å: 2.0 / 2.1 / 5.2 ms with the membrane gone, 3.5 /
    2.4 / 3.8 ms with it drawn. No headless test draws a thin target.
- **Targets at their defaults, measured** (`tryUseGpu`, `lodTolerance` 4, against tolerance 0 and no GPU; 640 px,
  headless WebGPU, a frame with the GPU's work, settled)
  - HIV-1 (230,158 particles, 66 targets), from 2,500 / 700 / 250 Å. Gaussian surface: load 1.7 s, 3.6 / 7.2 / 4.2 ms
    (was 62 s, 383 / 246 / 119 ms). Molecular surface: 0.9 s, 2.6 / 2.5 / 3.4 ms (was 91 s, 337 / 221 / 106 ms). Blob
    surface: 1.1 s, 1.8 / 2.3 / 3.0 ms (was 2.0 s, 12.8 / 9.2 / 6.4 ms).
  - PetWorld postsynstubby (150 targets), from 3,000 / 600 / 150 Å. Gaussian surface: load 3.5 s, 12 / 24 / 12 ms
    (was 261 s, 499 / 280 / 211 ms). Molecular surface: 3.2 s, 11 / 11 / 12 ms from the nearer two (was 481 s, 413 /
    228 / 170 ms). Blob surface: 4.4 s, 4.2 / 4.9 / 5.7 ms (was 5.8 s, 12.8 / 10.4 / 9.1 ms). Cartoon: 3.2 s, 9.8 /
    8.1 / 7.0 ms (was 89 s, 311 / 146 / 111 ms).
  - GPU memory: only the first type of a run is its own (the pools keep what a type before left): Gaussian surface
    122 MB against 754 MB on HIV-1, 507 MB against 2,329 MB on PetWorld. Per type, not measured.
  - **Frames while finer levels are made: a finer level of the copies near a view.** On PetWorld a Gaussian or
    molecular surface's first 45 frames or so after load had a dozen of 50 to 140 ms on the CPU (the others 6 to
    12 ms); not seen on HIV-1. Profiled: a finer level made was a member of all its target's copies (about 410,000
    in a level's object, 1,500 to 7,000 of them drawn at it), and each addition cost by those counts (the culled
    data written again for the whole object, the cut's spheres of every new member, the transforms per level, the
    members' largest scales). Now:
    - a finer level's member holds the target's copies within a sphere about the view's volume to the level's end
      (the frustum's corners from the camera plane to 1.15 of the end; twice their sphere's radius), one region a
      level for every target; all copies where a view has no end (orthographic) or the list is being moved;
    - a view within 0.85 of the region: nothing; beyond it: the level's members made again about the view (their
      surfaces kept, the copies alone); outside it: the level off until then, the next coarser drawn in its place;
    - the culler writes the segments' rows and the records alone where members' levels changed alone, not every
      instance's data; the largest scales and the cut's spheres are kept per member.
    PetWorld, Gaussian surface, 60 frames of an orbit after load: two frames at load of 47 and 118 ms, then 4 to
    23 ms; settled 9.5 / 10.3 / 7.5 ms from 3,000 / 600 / 150 Å (12 / 24 / 12 before). Open:
    - while a level's members are made again a view is within the region before and the new one, else the level is
      off; the new region is the level's once all are made and told. A view is told the scene before anything is
      culled for it (`Scene.tellView`): a level off is off in that view's frame. The frame after a jump to a far
      copy draws it (tested; so it did told during the cull: the miss a frame late not reproduced); with a level
      never off the copy is missing whole. The hole during a remake has no test: by the rule alone;
    - audited against the rule (`levels-of-detail.md §1`): a structure's surface with levels drew nothing while its
      props changed (crambin, the Gaussian smoothness: 0 to 12 of 2,300 pixels in every frame of the update; without
      levels drawn throughout). Now the coarsest draws everything from the update's start (`setPaused`), a
      structure's and a target's; tested for a structure's surface. The built trace's levels: a chain one mesh of
      its levels, swapped whole, by reading alone. A level let go over the memory not looked at frame by frame;
      PetWorld measured again after the fixes: as before;
    - the other changes of level drawn frame by frame, none dropping a thing: a structure's surface with its levels
      fewer, more or none, and let go over the memory and made again; a target's surfaces (Gaussian, molecular,
      blob) with other props, levels off and on; the built trace's on the way in and with its meshes made again.
      Without the pause the structure's two of an update fail, the target's passes all the same: it guards nothing
      of the pause there (a target's levels are not read as drawn before they are made, as it seems; not looked
      into);
    - a level's copies near a view by a grid over a target's (2,048 copies and more, made once a target), a view
      still within its region making the levels again no sooner than 100 ms after the last time, one outside at
      once: the copies' lookup 64 ms of a 60-frame orbit's 1.6 s on PetWorld (37 ms of it the grids, once), 163 ms
      before; the frames as before (two at load of 47 and 121 ms, then 4 to 28 ms). How many times the levels are
      made again in it was not counted;
    - an arena surface's kept kernels by its input's kind (bricks alone, a batch's by segments, a texture, a
      buffer), and a kept kernel made again for values of other names: a target's Gaussian surface extracted in a
      batch, then its molecular one alone in the same allocation, read a cell the kernel did not have (seen in the
      viewer on the HIV-1 model; not reproduced headless: by the stack and the reading);
    - a view of another camera (a ray pick's) is told as any: it can turn levels off and have them made about it;
    - an orbit makes the members again often (17 times in 60 frames of 60 Å each), about 10 ms each: a pass over
      every held target's copies, no index over them and no limit to how often;
    - the first two frames after load (the levels' objects made);
    - one view assumed (a second eye within the region's slack; a light's view not considered);
    - memory and the molecular surface not measured again; not tried in the viewer.
  - **Open: by eye.** At tolerance 4 the surfaces from 700 Å (HIV-1) are visibly rounder than at the finest grid
    (16 to 24% of the pixels apart, 640 px); on PetWorld a copy next to the view was still at a coarse level in the
    image taken (its finer level not made yet, or over the memory to keep: not looked into). A blob surface's
    colors on HIV-1's capsid differ between the two (not looked into).
- **A particle target's cartoon**
  - A file without atom names (`label_atom_id` the element, no sequence numbers: `isg_mature`, the cellPACK
    HIV-1 and MG_1184 files) gets no traces; none inferred, by decision.
  - A tile-ordered pack read whole (its list a slot list of its tiles on the GPU's cull, a page store's: spheres
    alone, any other target left out of its runs) drew nothing of a cartoon or a surface: now by its targets'
    visuals where a target is not the store's, as a pack by target (tested: the four types against the pack by
    target, the same pixels but 1 to 2% at edges). Still open: a tile view (a tile set read by range: its pages
    come and go) leaves such targets out, drawn as nothing; a list with templates is flattened for them (by
    reading: not tested), not at all where its templates are not read; without the GPU's cull, templates
    expanded by their copies' poses not tried.
  - Culled on the GPU a draw a member and level is issued whatever is in range (PetWorld within 400 Å: 1.3 to 3 ms a
    frame over the CPU cull; without a range the GPU cull is ahead): the choice goes by the instance count alone.
  - The sizes and profiles are the cartoon's defaults; one color a copy.
- **The built trace's levels** (steps 3 and 5)
  - Letting go cuts the finer levels off a chain's arrays (`cutMeshLodLevels`: the coarser ones their tail, not built
    again; tested against a mesh made from the coarser level, and the let-go test's images). The limit is a visual's,
    not the scene's. 3j3q not measured again at the default of 128 MiB.
  - A quality switch walks every chain's trace again (1 s on 3j3q). Levels by wants only for kinds made on the GPU:
    undecided.
  - A still image is of the settled view (`levels-of-detail.md §5`): its whole frame's view primed
    (`Renderer.primeView`: told, a page store culled on the GPU and its records read back, nothing drawn) till what it
    wants is made (`Scene.whenViewMade`), at most 10 s and 8 primes; then rendered once, its renders telling nothing.
    Tested: a cartoon on demand (both culls) and a page store's Gaussian surface against the image settled, each
    rendered once, different without the wait; a target's Gaussian surface from inside a copy (the same without the
    wait too: the image drawn again while the extraction is pending). A structure surface's levels (`UnitsView.whenMade`)
    by reading alone. A geometry export has no view: it reads what is made (every level's triangles, below). A prime
    measured (Dawn on a software Vulkan, the tests' scenes: P53's cartoon, a target's and a page store's Gaussian
    surface, 128 to 256 px): 0.05 to 0.9 ms on the CPU a prime, against 0.3 to 25 ms a render; a settled view's image
    pays one prime. The wait is the making: 18 to 47 ms for the cartoon's levels, 8 + 1 ms for the page store's (its
    GPU cull, the records read back, the levels made, a second prime's read). Not measured: a large scene (PetWorld),
    where a prime's CPU wants (by instance) scale with the instances.
  - The wants policy is the merged units visual's, not a shared helper. The cartoon's other visuals (gaps, blocks,
    wedges) have no levels. A change of the tolerance builds the meshes again.
  - What reads a mesh's triangles whole (an export) sees every level's.
- **The fade** (step 4): whether it is worth keeping, by eye in motion (`MeshLodFade` 0 is the hard switch); none
  with an orthographic camera; no offset an instance; WebGL2 a hard switch, its GLSL not run.
- **The stats display**: Struct\* has it as a device setting (`stats`, with the advanced ones); its first line drew greyer once (not seen again, nothing in its code found for it); its default position knows
  the viewer's corner button; WebGL2 not run.
- **Seen in passing**: the headless WebGPU
  suite at times ends with a worker's access violation (a different file each time, each passing alone).
- **WebGL2** (step 10): nothing here was run on it; ribbon levels show the interior color there.

## Not in scope

- Levels of unlike styles (a cartoon to a surface), bands and population lists: [mesoscale-lod.md](mesoscale-lod.md).
  The automatic detail preset stays three representations.
- Sphere and point levels ([screen-space-lod.md](screen-space-lod.md)).
- Pieces of a simplified mesh (clusters with locked borders): a cartoon's pieces and a GPU surface's bricks are in
  (Design 4a, 5).
- A volume too large to hold: its bricks streamed ([../streaming.md](../streaming.md)).
- Baked impostors.
- Lines, text, direct volumes, Gaussian splats.
- Levels streamed or stored in a pack: a level here is derived from what is loaded.
- A budget of drawn triangles a frame (mesoscale-lod.md Design 11).

## Open

- **With the mesoscale work that is not merged**: this lands first and that work takes its index-range levels,
  simplifier, fade by instance and wants policy from here (proposed: they are neutral pieces, smaller alone), or the
  reverse, or the pieces are lifted from that work as they are.
- **What gets levels first**: a structure's cartoon (proposed: the largest gap between what is drawn and what could
  be, Steps 0), or the surfaces.
- **The ladder**: errors a kind with one `τ` (proposed), or fixed boundaries in Å a pixel for every mesh.
- **`quality: 'auto'` where a kind has levels**: the finest level at the default segments whatever the structure's
  size, `auto` no longer lowering it (proposed: levels do that an instance), or `auto` kept as the finest's cap. A
  change of what a large structure looks like close up.
- **The fade between levels**: on, a narrow band (proposed), or none as the sphere levels have none (a switch moves
  a surface by `τ` pixels at most). By eye in step 4.
- **The parameter**: one tolerance in pixels on the mesh-like geometries (`lodTolerance`, 0 off, off by default:
  proposed; for now on the cartoon's trace alone, the one kind with levels), or `lodPixelSize`'s number reused, or
  by graphics mode alone.
- **The simplifier's home**: `@molstar/core` `math/geometry/` (proposed, as mesoscale-lod.md Design 9: generic, with
  tests; a new public API), or graphics' `geo/util/`.
- **Refinement at draw time**: the prototype after step 4 (proposed), before the stored cartoon levels (step 3 then
  thrown away), or not at all.
- **An instance's distance**: its bounds' nearest point (proposed: the error holds where it is looked at), or its
  centre (a unit's objects then agree, a large unit is too coarse close up).
- **A chain's pieces**: from which size a chain is cut and how long a piece is (proposed: over about 200 residues,
  pieces of 32; picked, not measured), and the joins of stored pieces: left as slivers under `τ` pixels (proposed
  until the refinement at draw time closes them), or pieces only with that refinement.
- **Bricks of one surface at different levels**: the overlap and the dither first, transition cells if seams show
  (proposed), or transition cells from the start (watertight for transparency, clipping and export), or not at all
  (surfaces a unit only).
- **The proxy's shape**: a sphere first and an ellipsoid when its impostor exists (proposed), or wait for the
  ellipsoid.
- **Baked impostors** for assemblies of one shape: not here (proposed), or planned with this.
- **Marks at coarse levels**: a marked atom without a vertex shows nothing (proposed, stated), or a marked instance
  is held at a level that has it.
- **Data by vertex**: kinds with smoothed colours wait for their data a level (proposed), or get levels with colours
  by group.
