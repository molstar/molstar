# Plan: one ladder of levels, stages a target

## Status

- **Current**: in progress: the design agreed (the open questions decided, each as recommended); steps 0 (the colour
  test), 2 and 3 built; step 1 next.
- Refines [mesoscale-lod.md](mesoscale-lod.md) (one metric, bands, the shared dither, proxies) for the page store: what
  a level is, what a target draws at it, and what the cull keeps per level. Builds on the page store
  (`packages/graphics/_spec/particle-store.md`) and the levels' rules (`packages/graphics/_spec/levels-of-detail.md`).
- Measurements cited from the unmerged branch `claude/mesoscale-lod-plan-f0e326` (its `mesoscale-lod.md`, Baseline).
- Done: step 0's colour test and its fix (a site's element color by its own size on screen, not its level's scale);
  step 3 (the renderer's hidden `freezeLevels`; `getLevelChange` in `plugin/headless/src/_test/level-change.ts`, a
  frame with the levels of the frame before against with its own, beside a floor and a control). Step 0's missing
  membrane was already fixed (the Hi-Z levels spanned the drawing buffer, not the viewport); a view within a particle
  budget still settles by its camera path (the budget's step finer), its fix a policy to decide. Step 2 for
  spheres and points: on WebGPU the page store's cull, the merged cull, the vertex stage and the sphere raster, the near
  region widened; on WebGL2 the vertex stage and the CPU cull (a cell across a boundary instance by instance, each at
  its own level); WebGL1 not spread (no integers in shaders). In the page store every member's level is spread,
  meshes, tubes and surfaces too, and off it as well (a dither hides one copy's change, the spread many changing at
  once).
  A debug tint by level (the renderer's `debugLevels`).
- Changed: the ladder retired. A level means comparable quality, not a shared band of distances: every stage starts
  at its own distance, where its error reaches its tolerance (`packages/graphics/_spec/levels-of-detail.md` §6); sphere
  levels and a template copy's halvings so, the page store's members all by their ranges (the level map gone). What
  this plan says of boundaries, bands and a member's map reads as each stage's own start.
- Found: a list draws through the page store where it has pages (a tiles pack) or every target is spheres; else
  through the merged objects (the _Mycoplasma_ `.mspk` without tiles: its seam was theirs, not the store's).

## Question

A level is two things at once today: a distance range and the geometry drawn in it. A `LodLevelsValue` entry is a range
with a stride and a scale (`getLodLevelsValue`); a GPU surface's level is a range with a grid
(`getSurfaceTargetGpuLevels`). So:

- **The ranges are tied to the geometry.** All sphere targets of a store are one object with one chain
  (`LodPixelChain`: strides 1, 10, 100, 1000, scale biases 1, 3, 2.7, 2.3), tuned for compact data. A level's scale
  `k^(1/b)` and its stride `k` cover a d-dimensional layout by `s^d / k`:

  | level | stride k | scale s | compact, `s³/k` | sheet, `s²/k` |
  | ----- | -------- | ------- | --------------- | ------------- |
  | 1     | 10       | 2.15    | 1.0             | 0.46          |
  | 2     | 100      | 5.5     | 1.7             | 0.30          |
  | 3     | 1000     | 20      | 8.2             | 0.40          |

  A membrane at the coarse levels has holes where a protein is overcovered 8×. Sheets go into a second store with
  finer strides; near the membrane of a _Mycoplasma_ model that store cost about 40 ms a frame (seen in use, not
  measured again).

- **Eight levels at most.** The culls take eight (`MaxCullLevels`, `PagedTableStages`: a surface target's six grids and
  its octahedron); the builders make four (`DefaultMeshLodLevels`), the spheres' chain four (the sphere raster's
  limit).
- **The cull's cost grows by levels.** Regions are a member's at a level (`member * levels + level`, the raster's
  again), draw records a level and segment; most of them empty where a member draws few levels.
- **A coarse level looks smaller.** A sphere level's scale is the only size correction; a surface's coarser grid loses
  thin parts and cuts convex ones by chords, a tube's coarser grid is inscribed in its radius. A change of level
  shows as a shrink.
- **A far mesh or tube stays a mesh or tube.** At a few pixels a copy is better drawn as a sphere or a few, by the
  raster.

## Design

### 1. Levels and stages

- **A level** is a distance band of one ladder, the same for every target of a store: level `j` means "good at
  distance `y_j`". Nothing about the geometry.
- **A stage** is one form a target is drawn in: its kind (the object that draws it: spheres, a mesh, a surface in an
  arena, a tube), its geometry and parameters (a stride, a grid, a mesh level, fitted spheres), its error `ε` in Å and
  its size correction (3). A stage is of one kind.
- **The empty stage**: a map may give a level nothing to draw, where the member's size is under the level's
  tolerance (a bond's radius long before the atoms).
- **A member's map** gives each level a stage. Levels next to each other share a stage where its error allows: a
  protein `0–1 → atoms, 2–5 → stride, 6–11 → one sphere`, a membrane `0 → atoms, 1–3 → surface, 4–11 → one sphere`.
- A band of [mesoscale-lod.md](mesoscale-lod.md) is a run of stages of one kind; its levels within are this plan's
  stages too.

### 2. The ladder by a rule

- **Geometric**: boundaries `y_j = y₀ · q^(j−1)` for `j ≥ 1`; level 0 under `y₀`, else
  `min(L − 1, 1 + floor(log_q(d / y₀)))`. Two uniforms; the ranges are not stored.
- **The constants**: `y₀ = 2 r₀ / D` (an atom `D` pixels across: the chain's first boundary), `q = √5.505 ≈ 2.346`
  (the chain's third boundary is `y₀ q²`), `L = 8`. Boundaries 3.40, 7.98, 18.7, 43.9, 103, 242, 567 over `D`, against
  `LodPixelChain`'s 3.4, 7.32, 18.7: stride 10 drawn 9 % further, compact strides as now at size factor 1. A stage
  starts at the first boundary past its error (a relative margin of 10⁻⁴). The sphere defaults move to the ladder
  (not a table of the chain's boundaries); eight levels fit a map in one word and a template copy's three bits.
- **More levels buy cost and choice, not calm**: strides 1, 3, 9, 27 popped as 1, 10, 100, 1000 (the branch's
  Baseline); a path's change sums about the same, a finer ladder only spreads it. Less popping takes a coarse stage
  nearer the finer one (3).
- **Where a level is picked once** (a change of kind, a mesh's or a tube's levels): by the copy's nearest point, as
  `PagedCullView.levelNearest`, read by every object; an object never decides a boundary on its own. Why: two objects
  deciding one boundary draw a copy by neither or by both (levels-of-detail.md §1).
- **A boundary spread by placement**: an instance's distance to a boundary times `1 + s (h - 1/2)`, `h` a hash of its
  translation in eighths of an Å (`LevelSpread` s = 0.5, `levelSpreadAt`, its CPU mirror `getLevelSpread`), so the
  instances at one distance change over a range of frames, not along one line of the view. Keyed by the placement,
  not an index: the same in every object that draws it (an index differs between a copy's near arena and the whole
  set, and between a copy and its particles: copies drawn by neither level). A copy's coarse level by its copy's
  placement; its particles' levels and a split copy's near side by their own, so a membrane that is one copy changes
  over a range too. Why: a seam sweeping over a membrane as the camera crosses a boundary is every instance on it
  changing at once; the branch's spread (`fadeOf`, `PagedSurfaceSpread`) removed that line. Where the cull picks, the
  vertex stage takes its pick (a page store's); where the vertex stage decides (merged spheres), the cull keeps the
  levels the spread can reach.

### 3. A stage's error and size correction

- **The map by error**: level `j` tolerates `ε_j = D · y_j` (`D` the pixel size); a member's level gets the coarsest
  stage with `ε ≤ ε_j`. Nothing tuned per kind or per data: a membrane gets denser strides by its spacing, a mesh drops
  to spheres where their fit is under a pixel.
- **Errors**: a sphere stride's from its spacing; a mesh level's from the ladder of errors meshes are made on; a
  surface's from its grid (`SurfaceLevelError · grid`, as now); a tube's from its sampling; a sphere fit's its
  Hausdorff distance to the shape.
- **Sphere strides by dimension**: a target's dimension `d` (1 a fiber, 2 a sheet, 3 compact; not an integer where
  the data are not) sets its strides for the ladder's scales: `k_j = round(s_j^d / c_j)`, `s_j` the level's radius
  scale, `c_j` the overcover the compact chain has (`s_j³ / k_j`). Compact: 10, 100, 1000 as now; a sheet: 5, 20,
  100; a fiber: 2, 6, 12 (nested, `getNestedStrides`). The size factor's adjustment `sizeFactor^d` (now `^b`). `d`
  given by the data (a membrane ingredient), else estimated once a target (neighbour counts by radius on a sample).
- **The radius scale is the stage's**, `s = o · k^(1/d)` (`o` the chain's overcover), constant over the levels the
  stage spans: a scale by level steps the size at every boundary inside a stage (about 13× the volume a level at `q`).
  A level's own factor (a sheet's, a surface's apparent volume) is a multiplier interpolated in log distance between
  the levels' midpoints: a size grows smoothly and steps only where the stage changes; the stage's reach and largest
  sphere take its largest over the stage.
- **Strides by dimension the default; fitted clusters an option, not built here**: a rung of a hundredth was nearer the atoms than a
  stride of a tenth (a stride's scaled atom does not cover its neighbours, a cluster covers its members; radii by
  volume; the branch's `LodRungs`, `lodFitted`), but costly: the fit 2.3 s at load for PetWorld (nearly all k-means'
  nearest center), 11 % more sites data, the yeast's textures 331 to 388 MB. Worth it only made ahead (stored in a
  pack) or for a target whose strides leave holes a radius scale cannot close.
- **Size corrections**, the drawn stage's (a coarser stage drawing in a finer one's place keeps its
  own): a sphere stride's radius scale; a surface's or simplified mesh's offset along its normals, `d ≈ (V_finest −
  V_j) / A_j` measured when made (a rule `α · grid` where not); a tube's width scale for its radial grid
  (`1 / cos(π / n)`); a sphere fit matched by projected area. A surface's kernel widened with its grid besides, so
  thin parts are not lost before the offset can restore them.
- **Corrections coupled across visuals** of one selection (a visual's empty stage giving its area to those still
  drawn): [copy-visuals.md](copy-visuals.md).
- **The cull's reach includes the correction**: a surface moved out by its offset is not culled at its new edge.

### 4. Spheres as a far stage of any kind

- **A tube**: spheres at its points, radius its width, at a stride. Nothing fitted.
- **A mesh of particles** (a structure's surface or cartoon, a site's mesh): the target's own sphere stages.
- **A mesh without particles** (a shape, an imported mesh): a few spheres fitted once a target (a sphere tree cut at
  1, 4, 16), flat and long shapes by several.
- **An ordinary sphere stage**: a far stage of spheres is a stage like a stride's, in the store's sphere object (a
  record there), drawn by the raster; no template path. A particle target's one sphere a copy at its particles'
  centroid, its radius matched by mean projected area.
- **Color and marks**: a sphere's color by a rule still open (Open: a coarse stage's color); markers and picks as the
  store's now. A copy's own color (overpaint, a
  color by a data column) is not baked: read by copy as the store's layers are, over the stage's.

### 5. One cull, stages in several objects

- **What exists**: a store culls once (`PagedShare`: the first object's dispatch, the others write their records); the
  cull's regions are by target and level, read by every object; a member has a record in another object for the
  levels that object draws (`StoreObject.extras`, now for surfaces in other arenas), its own record drawing nothing
  there.
- **Extras across kinds**: a member's record in each object its stages are of; a stage of another kind a record in
  that kind's object. No second cull for a second kind.
- **A member's row** (16 B): its map, 8 levels × 4 bits of a stage index (15 the empty stage), its first stage row,
  its stage count, flags (by nearest point).
- **A stage table**, a row a stage (32 B): its object (its kind), first and count in the member's geometry, its
  stride, its scale or correction, its corrected reach, its largest sphere (the raster's size test), flags (made, may
  stand in, anchor). At most 15 stages a member.
- **Regions and draws by stage row**, not by level: the cull computes the level by the rule, looks up the member's
  stage, writes into that stage row's region (the raster's too, sphere stages alone). An object draws a list a stage
  index (`uLodLevel`); the vertex stage reads the stage row at its member's first row plus the index. Regions and
  records grow by the stages used, not the ladder's levels.
- **Templates on the ladder**: `copyLevel` reads the ladder's level at the copy's centre, a split copy's particles by
  the same rule; a template's coarse levels become stride stages by its own dimension, a copy's stage in the entry
  word's three bits.
- **Merges**: a store object's key without level ranges (`getStoreObjectKey`, `getMergeLodKey`): the ranges are the
  ladder's.
- **What occludes**: the object's grid or the last frame's depth, as now; the Hi-Z test reads the corrected reach.
- **Clips by the drawn reach**: a stage with a size correction is tested (`clipSphereClass`) by its grown reach, as
  the cull's.

### 6. Fades and the fallback

- **Nested strides switch**, the spread scattering it. A geomorph (the dropped items shrinking, the kept ones growing,
  mesoscale-lod.md's Design 3) is provisional: it scored worse than a switch on the branch's metric, which counts every
  frame of a growth; judged by eye and the metric at step 9.
- **Across kinds**: a copy within the band (a share 0.1 of the boundary's distance) is written by the cull into both
  stages' band regions, its signed fade into a parallel array sized by the band regions alone; each draw reads the
  fade by entry and dithers by one screen-space pattern, the two stages complementary: every pixel once. Band entries
  stay in the sphere raster, which skips a pixel's write past the entry's fade by the same pattern (a dither is a
  discard per pixel, not a blend): the band is widest where the raster matters most. Measured at step 9 through the
  raster, through the impostors and without a band; if the raster's dither proves impractical, a band only where the
  sphere side is past the raster's size.
- **The anchor and the fallback**: a member's anchor is its coarsest shape-keeping stage (coarsest stride, surface
  grid or mesh level, levels-of-detail.md §1's coarsest), made first, never let go, drawing everything while stages are
  made again. A missing stage is drawn by the next coarser made one, down to the anchor; a made finer stage stands in
  where the coarser one may not (its flag: a near molecule stays its atoms until its cartoon is made, never a blob; the
  branch's `standIn`), in the store the next finer made one, off it one within the near region. Never a hole; nothing
  made for a stand-in.
- **Making stages**: by the cull's wants, the nearest level first and the levels in turn (finest first left far
  targets their atoms for seconds), let go after the cooldown (`letGoCooldownMs`, 1 s), under the GPU budget. A made
  stage draws from the next frame, no time fade (it would break the settled image and the raster). Far spheres of
  every kind go through the sphere raster, whose buffers only grow today (a release on shrinking is separate work).

### 7. Off the store

- WebGL, and WebGPU's merged objects: the ladder's rule gives their ranges, at most four: a member's map clamped to
  its fourth stage, the last range open, so a copy draws at every distance. The ranges stay in the merge key: members
  of other maps are another object. No stages across kinds, no far spheres of meshes and tubes; the vertex stage's
  dither as now; no spread on WebGL1.
- Meshes', tubes' and surfaces' levels keep their own boundaries for now (`error / tolerance`, surface grids 2× apart):
  made at the ladder's errors they cost about 30 % more triangles, since a level between two boundaries starts up to a
  band later. An object off the page store stores its own ranges, so moving them later changes no layout; a hand-off
  to another kind starts on a ladder boundary.

## Steps

Each measured on the _Mycoplasma_ model's membrane, near and whole (`.benchmark/MG_1184_cellpack_atom_instances`,
`.bcif` and `.mspk`), the HIV model (`.benchmark/hiv1_cellpack_atom_instances`, `.bcif` and `.mspk`) and PetWorld's
postsynaptic model (`.benchmark/postsynstubby_2-no_bonds`, `.bcif` and `.mspk`): frame time, primitives drawn by kind,
images by eye at the default pixel size.

0. **Two failing tests first**: coarse sites carrying elements drawn in another site's color (the HIV membrane blue
   at 1,200 Å: the `base` path step 1 builds on), and a view settling to different pictures by its path (the
   _Mycoplasma_ membrane's case was the Hi-Z's viewport, fixed; within a particle budget the budget's step finer
   decides), before the occluder takes other kinds (step 7).
1. **Strides by dimension on the four levels**: `d` per target (given, then estimated), a member's own strides and
   scales on the store's shared ranges (the `base` path coarse sites take: a member's stride, scale and count); the
   membrane in the main store, the second store dropped; measured against it. A membrane and proteins in one store
   at different strides at one distance.
2. **The boundary spread by placement** (2): no line of change over a membrane as the camera crosses a boundary. On a
   field of copies at one distance dollied away: at most 3.6 % of luma a frame, about ten frames a crossing, against
   13.6 % in one frame without.
3. **The popping metric** (`freezeLevels`, the level change a frame, `getLevelChange`), before any fade is judged;
   a tint by level to look at (the renderer's `debugLevels`).
   On a sheet of sites dollied away over the levels' boundaries: 8.4, 7.8 and 1.7 % of full-scale luma at the three
   crossings, the floor and the control 0.
4. **The ladder by rule** in both cullers: `y₀`, `q`, the level by the rule; the store's members on it; the popping
   metric, frame time and primitives by kind not above the parent's on a camera path, the images looked at.
5. **Stages and the map**: a member's row and the stage table; regions and draws by stage; the four-level limit gone.
6. **Size corrections**: the sphere scale by stage and a level's factor interpolated; the surfaces' normal offset
   (rule, then measured) and widened kernel; the tube's width scale; the reach grown by them, the clips' too.
7. **Extras across kinds**: a member's stages in several objects, picked once at a change of kind; the anchor and the
   fallback; stages made by wants.
8. **Far spheres**: tubes' points, meshes' particles, a sphere tree for meshes without, as ordinary sphere stages.
9. **Fades**: the dither across kinds through band regions, the raster included; the geomorph judged.

## The page store's other requirements

Separate work, each built so that it holds under the stages:

- **A view settles to one picture**: settled is every wanted stage made. The budget may delay a stage, never decide
  what a settled view shows; else two opens of one view settle by the camera's path. The occluder is the previous
  frame's, which may have drawn other stages.
- **Marking draws the marked copies alone**: in the cull, a region of the marked copies a stage (as the raster's and
  the ghost's), not a CPU list an object (the CPU does not know a copy's stage). A marked copy in a fade is in two
  objects: the marking pass by the same dither, or its outline doubles.
- **A page moved in place**: its store indices kept. The band regions' entries are keyed by them (the boundary's
  spread by placement); a page removed and added again jumps its copies' fades. A membrane split into members by region (Open) makes
  a particle crossing a region a change of member, not a move.
- **A placed store occludes**: one design with "a copy occludes whatever draws it" (5): both change what the occluder
  is built from. A placement with a scale scales the stages' errors and reaches in Å, or the ladder picks by the
  wrong size: placement kept apart from the poses.
- **The raster's buffers released** as a scene shrinks: by the stages' policy (budget, cooldown, 6), not a rule of its
  own; before far spheres (step 8), which send more through the raster.
- **A color by a data column** a copy: one read every stage's kind does (spheres, meshes, arena surfaces, tubes, the
  raster): the store's layer by store index, which the kinds read already, not a read added a kind.

## Not in scope

- Ellipsoids as a far stage: the raster draws spheres alone.
- An object's own distance range set without an update (`lod` → `uLod` written by a setter): a change of its own,
  not the ladder's.
- Several visuals of a copy over one cull and a store an instance source: [copy-visuals.md](copy-visuals.md).
- The page store's other requirements (above: built apart, under the constraints there) and the clip unions and
  handles.

## Open

- **A coarse stage's color**: a stride draws its kept item's own color, which may not stand for its neighbours (an
  element-colored membrane's sample); an average (by area, of the groups a sphere covers) mixes them into a color none
  has. Neither is right in general; a stage's rule (sample, average, the most common, the theme's choice) to decide,
  by eye on an element-colored membrane and a chain-colored protein.

- **Dimension**: given by the data first, estimated where not; a wrong estimate draws holes or spheres in excess,
  unseen (a debug report of the estimate).
- **A membrane as one copy** switches stage whole at its nearest point: tiles needed (copies of a patch, or a target
  split into members by region); how the _Mycoplasma_ membrane is laid out decides.
- **Per-member ranges** on top of the map (a target drawn finer than its error asks): not in this work; a stride or
  error multiplier a member, if a host asks.
