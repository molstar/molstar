# Levels of detail: one ladder of distances, stages a target

## Intent

A level means a distance for any data: level `j` is "good at distance `y_j`" for a membrane, a protein, a mesh and a
tube alike. What a target draws at a level is its own: a sphere stride by its dimension, a surface, a few spheres,
nothing. One cull decides a copy's level once, every object reads it, and the cull's cost follows the forms a target
draws, not the count of levels. A reader sees no seam where a boundary is crossed and no step of size inside a stage.
Needs G36–G42 ([sources](../../../sources/README.md#levels-of-detail)).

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

- **A level** is a distance band of one ladder, the same for every target of a store and every template. It says
  nothing about geometry.
- **A stage** is one form a target is drawn in: its kind (the object that draws it: spheres, a mesh, a surface in an
  arena, a tube), its geometry and parameters (a stride, a grid, a mesh level, a sphere tree's cut), its error `ε` in Å
  and its size correction (3). A stage is of one kind.
- **The empty stage**: a level may draw nothing of a member, where the member's size is under the level's tolerance
  (a bond's radius long before the atoms).
- **The anchor**: a member's coarsest shape-keeping stage (its coarsest stride, surface grid or mesh level, as the
  spec's coarsest today), always made (6). The one sphere a copy is an ordinary far stage, made by wants.
- **A member's map** gives each level a stage; levels next to each other share one where its error allows. A compact
  target: `0 → atoms, 1 → stride 10, 2 → 100, 3–4 → 1000, 5–7 → one sphere`; a sheet (`d = 2`): `0 → atoms,
  1 → stride 5, 2 → 20, 3–7 → 100`.

### 2. The ladder by a rule

- **Units**: `y` is Å a pixel covers at a distance (view depth, as `getLodPixelBoundary` and `LodView.getRange`); `D`
  is `lodPixelSize` in CSS pixels, so `D · y` is in Å. An orthographic view has one `y`: one level for the view (as
  `uCoarseOrtho`).
- **Bands**: level 0 is `[0, y₀)`, level `j ≥ 1` is `[y₀ q^(j−1), y₀ q^j)`, the last open; `y_j` names a level's near end
  (`y_0 = 0`). `j = 0` under `y₀`, else `min(L − 1, 1 + floor(log_q(y / y₀)))`. Two uniforms, no ranges stored.
- **The constants**: `y₀ = 2 r₀ / D` (an atom `D` pixels across, `r₀ = LodNominalRadius`, the chain's first boundary);
  `q = √5.505 ≈ 2.346`, the literal (the chain's third boundary is `y₀ q²`); `L = 8`. Boundaries 3.40, 7.98, 18.7,
  43.9, 103, 242, 567 over `D`, against `LodPixelChain`'s 3.4, 7.32, 18.7. Why eight: levels buy cost and choice, not
  calm (strides 1, 3, 9, 27 popped as much as 1, 10, 100, 1000); eight cover the chain and four stages past it, and fit
  a map in one word and a template copy's three bits (5). What moves, and the ladder against a table: Gate 0's
  questions 11 and 14.
- **A level picked once a copy**: by the copy's nearest point (`PagedCullView.levelNearest`) where its stages span
  kinds or are draws of their own, else by its centre; read by every object, never decided by one. Why: two objects
  deciding one boundary draw a copy by neither or by both. The level comes from the member's invariant reach, never a
  stage's corrected one: the stage follows from the level.
- **A boundary spread by placement** (built, `levels-of-detail.md` §1, unchanged): a distance times `1 + s (h − ½)`,
  `s = LevelSpread = 0.5`, `h` a hash of the placement, never an index. In the store every member's level, every copy
  and split; off the store spheres and points; none on WebGL1. Why: a seam sweeping over a large layout is every
  instance on it changing at once (13.6 % of a field's copies in one frame, at most 3.6 % with it). The dither (6)
  comes on top at FADES; surfaces' spread then is Gate 0's question 13.

### 3. A stage's error and its size correction

- **The map by error**: level `j` draws a member's coarsest stage with `ε ≤ T · y_j (1 + 10⁻⁴)`, `y_j` the near end,
  `T` the kind's tolerance in pixels (spheres `D`; meshes, tubes and surfaces their own, as now); the relative margin
  keeps an error made on a boundary on it. A stage starts at the first boundary past its error: never coarser than its
  error allows. Nothing tuned per data.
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

  Compact is today's chain at size factor 1 (at 2, stride 100 becomes 13 here, 15 today). A scale by level, and a
  level's own factor, are Gate 0's question 12.
- **The one sphere a copy** of a particle target: at its particles' centroid, its radius matched by mean projected area.
- **Fitted clusters** (particles grouped and a sphere fitted a group): an option, not the default: nearer the atoms
  than a stride, but 2.3 s at load on a scene of millions of particles, 11 % more sites data, about 17 % more texture
  memory. Gate 0's question 7. Not the **sphere tree** of a mesh without particles (4).
- **Size corrections**, a stage's own: a sphere stride's radius scale; a surface's or simplified mesh's offset along
  its normals, `(V_finest − V_i) / A_i` measured when made, `α · grid` where not, its kernel widened with the grid; a
  tube's width scale `1 / cos(π / n)`; a sphere tree's spheres matched by mean projected area, never by the reach.
- **The corrected reach** (the stage's, with a level's factor at its largest over the stage, question 12): the
  frustum, the clips (`clipSphereClass`), the Hi-Z test and the raster's size test read it.

### 4. Spheres as a far stage of any kind

- A tube: spheres at its points, its width their radius, at a stride. A mesh of particles: the target's own sphere
  stages. A mesh without particles: a sphere tree made once a target, cut at 1, 4, 16 spheres.
- These are an ordinary sphere stage: N spheres in the target's frame, instanced per copy as a sphere target's stride
  is, in the store's sphere object (a record there, 5), drawn by the raster. No template path, no expansion at cull.
  Markers and picks as the store's now (an instance's own group and slot).
- A copy's own colour (overpaint, a colour by a data column) is read by copy from the store's layers, never baked; a
  coarse stage's colour rule is **open** (Tensions).

### 5. One cull, stages in several objects: the layout

- **The member's row** (16 B): its map, 8 levels × 4 bits (a stage index; 15 the empty stage); its first stage row;
  its stage count; flags (by nearest point).
- **The stage table**, a row a stage (32 B, eight words): its object (its kind by it), first and count in the member's
  geometry (a mesh's index range, a stride's items), its stride, its scale or correction, its corrected reach, its
  largest sphere at its scale (the raster row), flags (made, may stand in, anchor). At most 15 stages a member.
- **Regions by stage row**: a region a stage row (the member's first row plus the stage index), a band region beside it
  (6); raster regions `uRasterBase` plus the row, for sphere stages alone. Regions and records grow by the stages used.
  A member's record in each object its stages are of (extras across kinds); no second cull for a second kind.
- **Draws**: an object draws a list a stage index (at most 15, those its members use), `uLodLevel` the index; its
  records name each member's region at that index. The vertex stage reads the row at its member's first plus the index
  (scale, stride, first), for `segmentLod`'s vec4 by level; the raster's per-instance level the same lookup.
- **Merges**: a store object's key without level ranges (`getStoreObjectKey` drops `getMergeLodKey`): a member's index
  ranges are in its stage rows.
- **A template copy's stage** in its entry word's three bits (at most eight stages a template): `copyLevel` reads the
  ladder's `j` at the copy's centre, a split copy's particles by the same rule (`isNear`), with the same `y₀`, `q` and
  spread; the template's coarse levels are its stride stages by its own `d` (today `8^L` with an area scale), made on
  the ladder, not against `PagedCoarsePixels` halvings. Gate 0's question 4.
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
- **Nested strides switch**, the spread scattering it; a geomorph is **provisional** (it scored worse than a switch on
  the metric, which counts every frame of a growth): settled by eye and the metric at FADES.
- **The anchor** is the spec's §1 coarsest: made first, of every copy, never let go, drawing everything while the
  stages are made again (`setPaused`). A missing stage is drawn by the next coarser made one, down to the anchor. A
  made finer stage stands in where the coarser one may not (its flag: a near molecule stays its atoms until its cartoon
  is made, never a blob): in the store the next finer made one (of every copy already), off the store one within the
  near region. Where none is made, the anchor draws whatever its flag: never a hole. Nothing is made for a stand-in.
  Gate 0's question 5.
- **Stages made by wants**, the nearest level first, let go after the cooldown (`LevelsOnDemandTimes.letGoCooldownMs`,
  1 s, a module value; a change measured), under the memory, the anchor not counted. A made stage draws from the
  next frame, no time fade: settling stays the spec's §5 and `freezeLevels` freezes it.
- **Settled** is every wanted stage made: the budget may delay a stage, never decide what a settled view shows.

### 7. Off the store

- WebGL, and WebGPU's merged objects (a flat list with a cartoon or surface target): the ladder's rule gives the
  ranges (`LodView.getRange` from `y_j`), at most four: a member's map clamped to its fourth stage (every level from
  that stage's first draws it, the last range open), so a copy draws at every distance. The ranges stay in the merge
  key: members of other ranges are another object (Gate 0's question 10).
- No stages across kinds, no far spheres of meshes and tubes; the vertex stage decides the level and dithers as now;
  no spread on WebGL1.
- What a reader sees differ: at most four stages a member, meshes and tubes their own kind to the widest view, a line
  at a boundary on WebGL1.

## Defaults

With no setting, at the closest view nothing changes. What moves unasked (Gate 0's questions 11 and 14):

- compact strides 10, 100, 1000 as today at size factor 1 (others slightly, 3); stride 10 drawn 9 % further (7.98
  over `D`, today 7.32);
- meshes', tubes' and surfaces' levels, in the store and off it, start on ladder boundaries: made as now, up to `q`
  further (more triangles at a distance), and surface grids, 2× apart, can share a band so that one is never drawn;
  made at the ladder's errors (question 14's recommendation), on their boundaries;
- template copies on the ladder instead of their halvings (question 4);
- a sheet in the same store has no holes at its coarse levels; a coarse surface or tube keeps its size; far meshes and
  tubes are spheres; past the chain, one sphere a compact copy.

Dark and light alike (no colour of its own). **Mock**: none: no new control. The images of STRIDES at the default pixel
size, a sheet beside compact targets near and whole, tinted by level, stand for it at Gate 1. **Precedent**:
per-ingredient sphere levels in mesoscale viewers.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `lodPixelSize` (exists) | as now | sets `y₀` | — |
| the ladder's `q` and `L` | 2.346, 8, internal | the chain's boundaries; levels buy choice, not calm | a table (question 11) |
| a target's dimension `d` | given by the data, else estimated | strides per layout | estimated only; given only |
| the spread (exists) | `LevelSpread` 0.5, internal; every kind in the store | no seam | surfaces without (question 13) |
| a stage's colour rule | not built (Tensions) | — | sample, average, most common, the theme's |

## Rejected alternatives

- **Ranges a member (four, as now) to fit a sheet**: ties the ranges to geometry again and keeps the four-level
  limit; for a sheet a level's uniform serves better (question 12).
- **A second store for sheets**: a cull and an object more, about 40 ms a frame near a membrane.
- **A level of two kinds** (balls and sticks one stage): concurrent visuals overlap, each its own map over the one
  cull; `slice-10`'s, not stages.
- **Larger balls for dropped bonds**: one visual imitating another; a coupled correction (`slice-10`) instead.
- **A time fade of a made stage**: a mechanism beside the dither; breaks the settled image and the raster.

## Consequences

- `_spec/levels-of-detail.md` §1, §4, §5 by the In the specs table; new §6 and §7.
- `_spec/particle-store.md` §2; `_spec/sphere-raster.md` §1.
- The sphere raster draws far spheres of every kind; its buffers only grow today: their release is FAR's first item.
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

One ladder serves every target; negated, levels per target fail where two targets of one copy must change together.
Carried: the colour rule, dimension's source, tiles.

## In the specs

| Decision | Where |
|---|---|
| the ladder, its units, orthographic; a level once a copy, from the invariant reach | levels-of-detail › 6 (new, LADDER) |
| the spread, every kind in the store (unchanged) | levels-of-detail › 1 |
| stages: error, correction, corrected reach; the map; strides by dimension; off the store | levels-of-detail › 7 (new, STRIDES, MAP, CORRECT) |
| the anchor, the shape-keeping coarsest, `setPaused`'s; a finer stand-in by its flag; never a hole | levels-of-detail › 1 |
| a band's two stages: in the store band regions and their fades from the cull | levels-of-detail › 1 |
| memory and let-go by stage, the anchor not counted | levels-of-detail › 4 |
| settled: every wanted stage made, no time fade | levels-of-detail › 5 |
| the row, the stage table, regions and draws by stage index, extras across kinds, template copies' stage | particle-store › 2 |
| a level once (every object's); no `getMergeLodKey`; `MaxStoreTypeObjects`' reason | particle-store › 2 |
| far spheres of every kind; band entries rasterized with their fade, dithered by the impostors' pattern; raster rows by stage row | sphere-raster › 1 |
