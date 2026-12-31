# Levels of detail: each stage at its own distance, stages a target

## Intent

A level means comparable quality for any data: a stage of a membrane, a protein, a mesh or a tube starts where its own
visible loss reaches one shared threshold, at its own distance. What a target draws at a level is its own: a sphere stride by its dimension, a surface, a few spheres,
nothing. One cull decides a copy's level once, every object reads it, and the cull's cost follows the forms a target
draws, not the count of levels. A reader sees no seam where a boundary is crossed and no step of size inside a stage.
Needs G36–G42 ([sources](../sources/README.md#levels-of-detail)).

## Precedents

- Screen-space error (chunked LOD): taken, a level by its error in Å against a pixel at its distance; not taken, a
  quadtree of chunks.
- Geomorphs (progressive meshes): taken, a change of stage blended over a band; not taken, vertex-level morphs.
- Sphere levels per ingredient in mesoscale viewers: taken, spheres dropped by distance by kind of data; not taken, a
  level tuned by hand per ingredient (here by the target's dimension and the error).
- The package's own (`lod-levels.ts`, `LodPixelChain`, coarse sites' `base`, `PagedShare`, `StoreObject.extras`, the
  spread, `freezeLevels`, `getLevelChange`, `debugLevels`): kept as the mechanism and the measures.

## Decision

### 1. Levels and stages

- **A level** is where a stage is drawn: from its own start (its error over its tolerance in pixels) to the next
  stage's. It says nothing about geometry, and levels of two members need not line up.
- **A stage** is one form a target is drawn in: its kind (the object that draws it: spheres, a mesh, a surface in an
  arena, a tube), its geometry and parameters (a stride, a grid, a mesh level, a sphere tree's cut), its error `ε` in Å
  and its size correction (3). A stage is of one kind.
- **The empty stage**: a level may draw nothing of a member, where the member's size is under the level's tolerance
  (a bond's radius long before the atoms).
- **The anchor**: a member's coarsest shape-keeping stage (its coarsest stride, surface grid or mesh level, as the
  spec's coarsest today), always made (6). The one sphere a copy is an ordinary far stage, made by wants.
- **A member's stages** are its levels, each from its own near end: a compact target strides 1, 7, 49, 343; a sheet
  (`d = 2`) its own strides, starting where a compact target's do not.

### 2. Each stage at its own distance

- **Comparable quality, not shared distances** (the author: "level X means distance Y for any data" meant a shared,
  comparable quality; the error need not be in Å, since what is optimised is human perception). Each stage's start is
  where its own visible loss reaches one shared threshold, at its own distance; nothing has to line up. Sphere levels
  start where the finer level's spheres are the pixel size across, merged members each by their own ranges; a template
  copy's level `l` where its spacing times `2^l` is `PagedCoarsePixels` pixels; meshes, tubes and surfaces by their
  error over their tolerance (`levels-of-detail.md` §6 in the spec). Why: snapping a start to the next boundary of a
  shared ladder held a finer level up to a band (×2.35) longer, its spheres shrinking well under the pixel size and a
  copy a band late; the ladder is retired (LADDER-RETIRE), its store map with it.
- **Units**: `y` is Å a pixel covers at a distance (view depth, as `LodView.getRange`); `D` is `lodPixelSize` in CSS
  pixels, so `D · y` is in Å. An orthographic view has one `y`: one stage for the view.
- **The base** `y₀ = 2 r₀ / D` (an atom `D` pixels across, `r₀ = LodNominalRadius`): under it a copy is whole, as a
  sphere level 0; one for a store (its sphere members' pixel size), so its one cull serves every object.
- **A level picked once a copy**: by the copy's nearest point (`PagedCullView.levelNearest`) where its stages span
  kinds or are draws of their own, else by its centre; read by every object, never decided by one. Why: two objects
  deciding one boundary draw a copy by neither or by both. The level comes from the member's invariant reach, never a
  stage's corrected one: the stage follows from the level.
- **A boundary spread by placement** (built, `levels-of-detail.md` §1, unchanged): a distance times `1 + s (h − ½)`,
  `s = LevelSpread = 0.5`, `h` a hash of the placement, never an index. In the store every member's level, every copy
  and split; off the store every kind too, and template copies' coarse levels expanded on the CPU; none on WebGL1.
  Why: a seam sweeping over a large layout is every instance on it changing at once (13.6 % of a field's copies in one
  frame, at most 3.6 % with it). The dither (6) comes on top: it hides one copy's change, the spread that of many at
  once, so surfaces and meshes have both.

### 3. A stage's error and its size correction

- **A stage's start by its error**: a stage starts where its error `ε` is `T · y` (`T` the kind's tolerance in pixels:
  spheres `D`; meshes, tubes and surfaces their own), at its own distance, never before a finer stage's start. Why:
  starts on shared boundaries rounded each up to a band (×2.35) late, 8× the spheres there for a stride just past one;
  nothing tuned per data.
- **Errors**: a sphere stride's is the detail it drops, the next finer stage's sphere diameter, `ε_i = 2 r₀ s_{i−1}`
  (the chain's own rule: a stride starts where the one it replaces is `D` pixels across); a mesh level's the error it is
  made on; a surface's `SurfaceLevelError · grid`; a tube's from its sampling; a sphere tree's cut its Hausdorff
  distance to the shape.
- **Sphere strides by dimension**: a target's dimension `d` (1 a fiber, 2 a sheet, 3 compact; not an integer where the
  data are not) keeps the compact chain's spacing `σ_i = 10^(i/3)` on screen: `k_i = round(σ_i^d / sizeFactor^d)`,
  then rounded to a multiple of the finer (`getNestedStrides`' order); the radius scale **the stage's**,
  `s_i = o_i k_i^(1/d)`, `o_i` the chain's overcover (1, 1, 1.19, 2.02, held at 2.02 past the chain). The density
  `s^d / k = o^d` is the formula's; coverage is measured (STRIDES):

  | `d` | strides | `s` | `s^d / k` |
  |---|---|---|---|
  | 3 | 10, 100, 1000 | 2.15, 5.50, 20.2 | 1.0, 1.67, 8.2 |
  | 2.5 | 7, 49, 294 | 2.18, 5.63, 19.6 | 1.0, 1.53, 5.8 |
  | 2 | 5, 20, 100 | 2.24, 5.30, 20.2 | 1.0, 1.41, 4.1 |
  | 1 | 2, 6, 12 | 2.0, 7.12, 24.2 | 1.0, 1.19, 2.0 |

  Compact is today's chain at size factor 1 (at 2, stride 100 becomes 13 here, 15 today). Level 0 draws every item
  whatever the size factor: the size factor is how the nearest view looks, never strided there. The scale is the
  stage's, constant over the levels it spans. A level's own factor (a multiplier interpolated in log distance between
  the levels' midpoints, so a size steps only where the stage changes): not built until something makes one (a
  stride's coverage is constant over its levels; a surface's volume is its offset). The author confirmed CORRECT's
  choices ("Confirmed"); a silhouette-keeping factor (ball and stick, a membrane's spheres at mid distance) is where
  it would come back.
- **The one sphere a copy** of a particle target: at its particles' centroid, its radius matched by mean projected area.
- **Fitted clusters** (particles grouped and a sphere fitted a group): an option, not the default: nearer the atoms
  than a stride, but 2.3 s at load on a scene of millions of particles, 11 % more sites data, about 17 % more texture
  memory. Not built in this work. Not the **sphere tree** of a mesh without particles (4).
- **Size corrections**, a stage's own: a sphere stride's radius scale; a surface's or simplified mesh's offset along
  its normals, `(V_finest − V_i) / A_i` measured when made, at most half a grid, closed meshes only, the kernel not widened
  (widening at 8 Å joins blobs 18 Å apart, +214 % volume); surfaces made on the GPU and structures' surface levels not
  yet (a lane of their own); a tube's width scale its mean width against the finest drawn, `n sin(π/n) / π` (the
  average kept, the finest unchanged; `1 / cos(π / n)` 4 % wide at 8 around); a sphere tree's spheres matched by mean projected area, never by the reach.
- **The corrected reach** (the stage's, with a level's factor at its largest over the stage, 3): the
  frustum, the clips (`clipSphereClass`), and the raster's size test read it; the Hi-Z test
  by it is EXTRAS' (still the member's reach).

### 4. Spheres as a far stage of any kind

**Built otherwise** (FAR): a kind's far level is drawn inside its own shader and render objects, as one more level of
the same geometry, never handed off to another kind's; spheres stay the far stage of sphere targets alone. Its shape
today is one octahedron of the target (6 vertices), from where its bounds cover `lodFarPixels` (6); a cartoon drawn as
a mesh stands in by its coarsest grid as well, till a near one is made (levels-of-detail › 6). Why: no hand-off
between objects, so no seam, no second cull and nothing to keep in step; the shape is the kind's choice.
Levels-of-detail › 6. What follows is the design as agreed.

- A tube: spheres at its points, its width their radius, at a stride. A mesh of particles: the target's own sphere
  stages. A mesh without particles: a sphere tree made once a target, cut at 1, 4, 16 spheres.
- These are an ordinary sphere stage: N spheres in the target's frame, instanced per copy as a sphere target's stride
  is, in the store's sphere object (a record there, 5), drawn by the raster. No template path, no expansion at cull.
  Markers and picks as the store's now (an instance's own group and slot).
- A copy's own colour (overpaint, a colour by a data column) is read by copy from the store's layers, never baked; a
  coarse stage's colour rule is **open** (Tensions).

### 5. One cull, stages in several objects: the layout

- **The member's row** (16 B): its first stage row, its stage count, flags (by nearest point), two words unused. Why
  per store: the row is a member's, not a copy's (a few thousand a store).
- **Every member by its ranges**: each stage's near end in its stage row; the cull walks a member's stage rows (at
  most 15) to the last whose near end the distance reaches, the last open. Why: each stage at its own distance (2); no
  slower than a map by shared levels (3 M particles: 1.71 ms against 1.80 ms, GATE 2), and nothing lines up a map's
  levels any more (LADDER-RETIRE).
- **The stage table**, a row a stage (32 B, eight words): its object (its kind by it), first and count in the member's
  geometry (a mesh's index range, a stride's items), its near end, its scale or correction, its corrected reach, its
  largest sphere at its scale (the raster row), flags (made, may stand in, anchor). At most 15 stages a member.
- **Regions by stage row**: a region a stage row (the member's first row plus the stage index), a band region beside it
  (6); raster regions `uRasterBase` plus the row, for sphere stages alone. Regions and records grow by the stages used.
  A member's record in each object its stages are of (extras across kinds); no second cull for a second kind.
- **Draws**: an object draws a list a stage index (at most 15, those its members use), `uLodLevel` the index; its
  records name each member's region at that index. The vertex stage reads the row at its member's first plus the index
  (scale, stride, first), for `segmentLod`'s vec4 by level; the raster's per-instance level the same lookup.
- **The store's coarse base** (`y₀`, 2): one a store, from its first member with sphere levels (a pixel size), else
  the default; never an object's (GATE 2, again at LADDER-RETIRE: an object's own re-ran the store's cull).
- **Merges**: a store object's key without level ranges (`getStoreObjectKey` drops `getMergeLodKey`): a member's index
  ranges are in its stage rows.
- **A template copy's stage** in its entry word's three bits (at most eight stages a template): `copyLevel` halves the
  template's spacing while the copy's distance allows it (`spacingHalvings`, the CPU's `getSpacingHalvings`, equal to
  the float at each start), a split copy's leaves near where the first coarse level's spacing is not yet allowed
  (`isNear`), with the same base and spread; the template's coarse levels are its stride stages by its own `d` (today
  `8^L` with an area scale).
- **What occludes**: the object's grid or the last frame's depth, as now, never a reach.

### 6. Fades and the fallback

- **A change of stage** other than nested strides, compared after the fallback (two mapped stages drawn by one made
  stage are no change): a copy within the band (a share 0.1 of the boundary's distance, as `fade` now) is written into
  both stages' band regions, its signed fade into a parallel array sized by the band regions' rooms alone (grown as
  rooms are now): memory follows the band's share. A band region's draw reads the fade by its entry and never
  recomputes it (`dCulledPaged`). **Band entries stay in the raster**: its kernel skips a pixel's write where the
  pixel's dither threshold is past the entry's fade, by the impostors' screen-space pattern (a dither is a discard per
  pixel, not a blend), the fade read from the same array by the raster's entries. Why: the band is widest where the
  raster matters most (far spheres of meshes and tubes, a sheet's coarse strides, millions of tiny spheres); sent to
  the impostors, they cost quads and a second draw each where the raster drew them. If the raster's dither proves
  impractical: a band only where the sphere side is past the raster's size (a change of kind under it switches, the
  spread scattering it). Their cost measured at FADES.
- **Sphere levels switch** (nested strides within one object), the spread scattering it: no dither, no geomorph (the
  author: "Don't think dither or fading (shrink/grow) for sphere lodlevels is useful"). A band holds the finer level's
  spheres over it; a smaller stride step or pixel size buys quality and less popping for the same spheres, everywhere.
  A band is for a change that **crosses render objects**, same kind or not (the author: "dither and fading could be
  useful for in between render objects even if same kind"); surface levels keep their dither (FADES).
- **The anchor** is the spec's §1 coarsest: made first, of every copy, never let go, drawing everything while the
  stages are made again (`setPaused`). A missing stage is drawn by the next coarser made one, down to the anchor. A
  made finer stage stands in where the coarser one may not (its flag: a near molecule stays its atoms until its cartoon
  is made, never a blob): in the store the next finer made one (of every copy already), off the store one within the
  near region. Where none is made, the anchor draws whatever its flag: never a hole. Nothing is made for a stand-in.
- **Stages made by wants**, the nearest level first, let go after the cooldown (`LevelsOnDemandTimes.letGoCooldownMs`,
  1 s, a module value; a change measured), under the memory, the anchor not counted. A made stage draws from the
  next frame, no time fade: settling stays the spec's §5 and `freezeLevels` freezes it.
- **Settled** is every wanted stage made: the budget may delay a stage, never decide what a settled view shows.
- **A budget's bias** adds levels only to copies at level 1 or coarser: a copy at level 0 stays whole, may split and
  wants its leaves under any bias (the author: "near copies whole"). Why: a copy filling the screen drawn coarse is
  the error a budget must not make; far copies hold most of the primitives.

### 7. Off the store

- WebGL, and WebGPU's merged objects (a flat list with a cartoon or surface target, or a non-managed structure's
  cartoon or surface): each stage's own start gives the ranges (`LodView.getRange`), at most four, an object storing
  its ranges: a member clamped to its fourth stage (every distance from that stage's start draws it, the last range
  open), so a copy draws at every distance. The ranges stay in the merge
  key: members of other ranges are another object.
- No stages across kinds, no far spheres of meshes and tubes; the vertex stage decides the level and dithers as now;
  no spread on WebGL1.
- What a reader sees differ: at most four stages a member, meshes and tubes their own kind to the widest view, a line
  at a boundary on WebGL1.

### 8. Representations shown together

- **Layers**: a list's representations handing over by distance are written from their boundaries and one overlap
  (`VisualBands.handOver`), never each range by hand, and read back by a mirror of the shaders' fade. Why: ranges meet
  exactly only where the finer one's max less its overlap is the coarser one's min; an app has to know what shows.
- **By the copy** (`lodFadeBy`, particle targets): a copy's visuals fade by one distance, that of its target's boundary
  sphere's center, the same for every kind. Why: visuals at different depths of a copy, or by spheres of their own (up
  to 18 Å apart), left pixels undrawn at a hand-over.
- **Out of its range a layer costs nothing**: every cull drops its copies, and a density grid hides only at distances
  its list is drawn whole.
- **A cull a layer** (the author): a list's layers share its poses, values and cells, each culls by its own ranges. Not
  one cull for all: with copies looked at by group it would save 1 ms at most on the largest cell, and tie the layers'
  ranges and levels together. A copy is colored by the same metric its layers hand over by.

## Defaults

With no setting, at the closest view nothing changes. What moves unasked:

- compact strides 7, 49, 343 at size factor 1 (the author: "Make step 7 default"; 10, 100, 1000 before), each level's
  spheres keeping the items' volume (overcover 0; the chain's own biases before: up to 1.8× the area at mid distance);
  each level from its own distance (where the finer level's spheres are the pixel size across), not a ladder boundary;
  template copies' coarse levels at their own distance (LADDER-RETIRE: 30 % fewer spheres in the templates scene, the
  popping a little up, by `PagedCoarsePixels` to tune; the author: "know that we can and that there is no hidden
  cost");
- meshes', tubes' and surfaces' levels as now, their own boundaries (`error / tolerance`, surface grids 2× apart):
  the rule for every kind now (the author: "Just keep own for now"; on the ladder they cost 30 % more triangles). A
  hand-off to another kind (EXTRAS, FAR) starts where the coarser kind's error reaches its tolerance;
- a sheet in the same store has no holes at its coarse levels; a coarse surface or tube keeps its size; far meshes and
  tubes are spheres; past the chain, one sphere a compact copy.

Dark and light alike (no colour of its own). **Mock**: none: no new control. The images of STRIDES at the default pixel
size, a sheet beside compact targets near and whole, tinted by level, stand for it at Gate 1. **Precedent**:
per-ingredient sphere levels in mesoscale viewers.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `lodPixelSize` (exists) | as now | sets `y₀` | — |
| a copy's `PagedCoarsePixels` | 4, internal | a level's spacing 4 px; 2.5 keeps the worst popping frame at the ladder's | 2.5–3 |
| a target's dimension `d` | given by the data, else estimated | strides per layout | estimated only; given only |
| the spread (exists) | `levelSpread` 0.5, a renderer setting; every kind, in the store and off it | no seam | none |
| a stage's colour rule | not built (Tensions) | — | sample, average, most common, the theme's |

## Rejected alternatives

- **Ranges a member (four, as now) to fit a sheet**: ties the ranges to geometry again and keeps the four-level
  limit; for a sheet a level's own factor serves better (3).
- **A second store for sheets**: a cull and an object more, about 40 ms a frame near a membrane.
- **A level of two kinds** (balls and sticks one stage): concurrent visuals overlap, each its own stages over the one
  cull; not stages: ball & stick is an object and its companion (`slice-12`, `_spec/particle-store.md`, section 2).
- **Larger balls for dropped bonds**: one visual imitating another; a coupled correction (`slice-10`) instead.
- **A table of boundaries** (the chain's three, then times `q`): today's sphere images kept exactly, but a rule
  becomes a table, and meshes, tubes and surfaces would still move.
- **A radius scale by level, as a step**: a size change at every boundary inside a stage (about 13× the volume a level
  at `q`), hidden only by the spread's scatter.
- **One ladder of distances for every kind** (built at LADDER, retired at LADDER-RETIRE): a level a band of one
  ladder (`q` 2.346, eight levels, four fine bands, f32 boundary chains), a member's map of them. Every start rounded
  up to a band; the map matched no member once spheres started at their own distance. **Meshes', tubes' and surfaces'
  levels made at the ladder's errors** (Gate 0's question 14, built and measured at
  LADDER): surface triangles 112 k → 148 k, an assembly's 4.70 M → 6.13 M, popping up to 15 % (a level off a boundary
  starts up to a band later; grids `q` apart against ×2; a capped grid on no boundary). Set aside for now, not
  rejected for good.
- **Progressive sphere levels** (SPHERE-STEP): each level a prefix of a progressive site order, the count and size
  continuous with distance, then with the chain's levels as checkpoints. Popped least by the abrupt score, but too
  detailed by eye in every variant (the author: "remove progressive"); smaller stride steps gave most of the gain.
- **A geomorph or dither between sphere levels** (FADES): the finer level's spheres held over a band, for pops already
  small at step 7; the stride step and pixel size do the same for less (the author).
- **The fallback coarser only**: a coarse shape shows while a near cartoon is made.
- **A time fade of a made stage**: a mechanism beside the dither; breaks the settled image and the raster.

## Consequences

- `_spec/levels-of-detail.md` §1, §4, §5 by the In the specs table; new §6 and §7.
- `_spec/particle-store.md` §2; `_spec/sphere-raster.md` §1.
- The sphere raster draws far spheres of sphere targets (far meshes and tubes end in a level of their own, in their own objects, 4);
  its buffers only grow today: their release is an open item.
- Representatives: a sheet of millions of particles beside compact targets, near and whole; a scene of thousands of
  copies of tens of targets; frame time, primitives by kind, the popping metric, images at the default pixel size.

## Tensions

- **A coarse stage's colour**: a stride draws its kept item's colour, which may not stand for its neighbours; an
  average mixes them into a colour none has. Open: decided by eye on an element-coloured sheet and a chain-coloured
  compact target.
- **Dimension given or estimated**: a wrong estimate draws holes or spheres in excess, unseen.
- **A band through the raster**: no measurement isolates the raster against the impostors for tiny spheres (a whole
  scene drew faster without it in one case); FADES measures the band both ways before it is kept.
- **A sheet that is one copy** changes stage whole at its nearest point: tiles (copies of a patch, or a target split
  into members by region) needed; out of this work.

## Self-check

One rule of quality serves every target; negated, a shared band of distances, every stage holds a finer form up to a
band late. A copy's level is still picked once, so two targets of one copy change together.
Carried: the colour rule, dimension's source, tiles.

## In the specs

| Decision | Where |
|---|---|
| each stage at its own distance, its units, orthographic; a copy's halvings; a level once a copy, from the invariant reach | levels-of-detail › 6 (LADDER, LADDER-RETIRE) |
| layers from boundaries, their mirror; a range faded by the copy | levels-of-detail › 1 |
| a density grid by the distances drawn | particle-store › 5 |
| the spread, every kind in the store (unchanged) | levels-of-detail › 1 |
| stages: error, correction, corrected reach; strides by dimension; off the store; a member's rows by ranges | levels-of-detail › 7, particle-store › 2 (STRIDES, MAP, CORRECT, LADDER-RETIRE) |
| the anchor, the shape-keeping coarsest, `setPaused`'s; a finer stand-in by its flag; never a hole | levels-of-detail › 1 |
| a band's two stages: in the store band regions and their fades from the cull | levels-of-detail › 1 |
| memory and let-go by stage, the anchor not counted | levels-of-detail › 4 |
| settled: every wanted stage made, no time fade | levels-of-detail › 5 |
| the row, the stage table, regions and draws by stage index, extras across kinds, template copies' stage | particle-store › 2 |
| a level once (every object's); no `getMergeLodKey`; `MaxStoreTypeObjects`' reason | particle-store › 2 |
| far spheres of sphere targets; a surface's or cartoon's far level in its own objects (an octahedron today); band entries rasterized with their fade, dithered by the impostors' pattern; raster rows by stage row | sphere-raster › 1, levels-of-detail › 6 |
