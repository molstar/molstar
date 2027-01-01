# Levels of detail

A mesh, a tube or a surface is drawn at one of several levels (`LodLevelsValue`), an instance at the level of its depth
from the camera plane (`LodView.getRange`); finer levels may be made as a view wants them (`repr/levels-on-demand.ts`)
and, for a particle target, of the copies near the view alone (`repr/particles/representation/target/near-copies.ts`).

## 1. Nothing is dropped by a change of level

- **What a view draws is drawn at some level in every frame.** A change of level (by distance, a finer level made, let
  go, made again of other copies) shows an instance coarser or finer, never not at all. Why: a coarser shape for a frame
  is not noticed, a hole is; and a still image is one frame.
- **The coarsest level is always there, of everything**: made first, of every instance, never let go, never limited to a
  region. Every other rule falls back on it.
- **A finer level draws an instance only where it can**: made, its geometry drawing (`LevelsOnDemandKind.whenReady`),
  and holding that instance. Until then, and from the moment that stops being true, the next coarser level that can
  draws it (`LevelsOnDemand.refresh`: a level draws its range only if every coarser one does too; `setOff`).
- **A level with parts missing is not drawn, nor one without any geometry** (`LevelsOnDemandKind.isWhole`, `isEmpty`: a
  surface past the room for it, or smaller than its grid's cells): the next coarser level draws in its place and no
  finer one is made over it. Empty, it draws as any where no coarser level has any. With parts missing it is made again,
  ever more seldom, where a told view wants it (`LevelsOnDemandTimes.retryMs`), not by a timer. Why: the rest of a
  surface is a hole, and an empty one drawn is its copies gone; room comes as others are let go, but what never fits
  must come to rest. A surface with one grid alone is drawn as far as it holds and reported: nothing can stand in.
- **Turned off before it is wrong, on after it is right.** What makes a level unable to draw an instance takes the level
  off before the frame that would show it is culled (`Scene.tellView`, from `Renderer.update`: the view told before
  anything is culled for it); a level is on again only once what it draws is made and told what draws it. Why: off a
  frame late is a hole for a frame.
- **What decides a copy's distance is one sphere, its target's** (a structure's unit's), for every kind, level and path.
  Why: a sphere a kind or a level leaves copies in between drawn by neither, or changed far apart.
- **A unit's surface level is of a grid the unit holds** (`getUnitLevelProps`): no coarser than the coarsest grid halved
  till two fifths of the unit's thickness (its least extent along its own axes), no finer than the finest; one limit for
  all its levels. Why: a peptide or a ligand falls between the points of an 8 Å grid, its coarsest level empty: gone
  from afar, and near till a finer one is made. Halved: units of one grid are computed in one batch. Not the coarsest
  level at quality `auto`: its grid is what the whole structure affords, of every unit. Not scattered atoms (a unit of
  waters), still gone from afar; a blob's grids are by its blobs' size.
- **While the levels are made again the coarsest draws everything** (`LevelsOnDemand.setPaused`, set when an update of
  the props or the data begins and told at once, unset as the levels are read again, also where the update throws). The
  one of every item stays the coarsest where the count of levels changes: the finest are dropped or added. Where one
  member draws all of a target's levels (`resident-levels.ts`) it draws its octahedron at each before the finer surfaces
  are let go, every target's at once where the count changes (`StoreSurfaceLevelsHost.dropAll`). Why: the levels are
  made one after another, a finer one made again draws nothing till read, and the coarsest before it still left that
  range to it; an update that threw leaves the levels as far as they were made, read as any.
- **A target's surfaces of its props before draw the levels whose own do not yet** (`TargetLevels.before`: the same
  target by other props), till none of its own is being made (`LevelsOnDemand.isMaking`), let go earlier only where no
  view wants a finer level of it or they hold the room the new ones need. Why: an iso value or a resolution moved step
  by step would else show octahedra for as long as it is moved. Why not till its first is: a target's coarser surfaces
  draw first, a turn or a read-back before the finer ones, and near copies would flash coarse. Once one of its own
  draws, only its own are handed on to the next props, else the near copies stay as at the first step. The page store is
  made again beside the one drawn for any props changed, an opacity too: the new one takes the surfaces the other draws
  (`drawAsBefore`), their geometry of two owners (`shareTargetGeometry`), its values by the new props.
- **In the page store a stage not made is drawn by another** (`drawnStage`, its stage rows' flags): the next coarser
  made one where it may stand in, else the next finer made one, else that coarser one (the anchor, the coarsest, always
  made). Why: never a hole; a coarse shape that may not stand in for a near one (a blob for a cartoon) leaves the finer
  one drawn meanwhile.
- **In the page store a stage is made by wants** (`StageMaking`, the share's): wanted where a record predicted by the
  stage's own distances may draw (`StoreStageRows.mapped`), made at the cull that wants it, the nearest first (its
  object's `make` hook, `setPagedStageHooks`, may defer it: its stand-in draws meanwhile). Let go, at a cull, once not
  wanted for `PagedStageTimes`' cooldown (1 s), and only where its object frees geometry (a `free` hook) and predicted
  its records within the cooldown. The anchor is made whatever is wanted, never wanted nor let go. Why: wants are an
  object's own predictions, so an object not dispatched (its view still, another's moving) wants nothing and would lose
  its stages to the anchor; the cooldown keeps a stage near a boundary from being made and let go a frame each. Until a
  host makes and frees geometry by the hooks (none as yet) this is bookkeeping: every stage is made where wanted and
  none let go, no memory saved.
- **A region is predicted by the stages it is drawn for** (`StoreStageRows.ranges`: a stage's distances its drawn
  stage's), and every object's records are predicted again where the cull's stages changed (`SharePart.predictAgain`).
  Why: a copy at a stage not made is in its stand-in's region; predicted by that region's own stage alone, its record
  was not, and the copy drawn by none.
- **Two levels in a fade band both hold the instance** (`LodLevelsValue.fade`: a dither between them over a band before
  a boundary). The coarser level is drawn from the band's start, the finer one to its range's end: neither reaches past
  what it holds. Off the store and on WebGL too: one rule (`levelRangeFade`), its mode a level draw's `uLodFade.x`
  (`size` scales spheres by t, meshes and tubes whole as `none`). Why: one band whatever draws the levels.
- **A band's share is taken by the copy or by its parts** (`LodLevelsValue.fadeBy`, a stage row's `StageByShift`; across
  two objects the larger of theirs). By the copy (the default) the cull computes it once, both sides' fade the same
  float. By group or fragment the cull puts a copy in both stages where any of it is in the band (its nearest point to
  its farthest) and writes the band itself (`levelBandFade`: its end over the copy's spread, its share, its size bit, in
  an exact f32 integer); each sphere takes it at its centre (the impostors, the raster, its shading alike,
  `levelBandAt`), a mesh's or tube's fragment at its own distance (linear in the vertex's: interpolated, then clamped).
  Only where an object draws such a band do its programs carry it (`dLevelBand`). Why: a copy as large as the band
  changes as a whole by the copy; by its parts the change sweeps through it, a by-copy store pays nothing for it. Off
  the store and on WebGL: a mesh's, surface's or tube's fragment at its own distance (`hasLevelBandByPart`, the instance
  at every level its extent reaches; merged objects alike, on the CPU cull and the cell cull, `uLevelRanges` 2; a page
  store's by its stages; tubes WebGPU's alone), in the instance's own range as the vertex stage tests it, not the
  object's `uLod`, all its members' together (by that a larger target would be drawn at its far level too, from the
  smallest target's start of it on); spheres' bands are by their centres there already, by any `fadeBy`. Their mode and
  `fadeBy` are in the merge key.
- **An object's own range fades as a band** (`uLodRange`: its `lod`, min, max, overlap in Å; `fadeLod`, `fade_lod`): by
  fragment, with levels too (their draws' `uLod` their own). Fading in it keeps the pixels below its share, fading out
  those at or above it, so that two objects whose ranges meet with one overlap split the band's pixels. Why: both ends
  had kept the low ones, a hole where both draw part. A level draw's `uLod.z` is a share; `lodAt` takes it in Å.
- **An object's own range counts in a unit** (`LodUnit`, a particle target's `lodUnit`): `distance`, Å from the camera
  plane (the default, every other geometry's), or `screen`, the Å a CSS pixel covers there: the distance times the
  view's `layerScale`, one number a view (`LodView.layerScale`, `uLayerScale`). By `screen` the overlap is a share of
  each boundary, not a width (`getLodFadeWidths`; `VisualBands.handOverScreen`, `toScreen`). Why: levels of detail
  already go by size on screen, and by distance a hand-over kept its place whatever the field of view and the canvas's
  height; by a share as a zoom passes a far boundary as fast as a near one.
  - **Orthographic views as the perspective one of their camera**: by the camera's distance and the same scale, true at
    the target's depth. Why: what is in front stays finer than what is behind, the change sweeps through the scene, and
    switching the projection changes no layer. Levels of detail keep to the true size on screen, one for the view. Why:
    by the perspective view's a copy in front of the target was drawn finer than it shows (27 ms a frame against 5 close
    up in a cell), one far behind it visibly coarse.
  - **The scale is the canvas's** in an image (as laid out, whatever scale the view is shown at: `canvas.md` §3), its
    tiles and the view it primes, and in a ray's pick (`RenderCamera.layerScale`, `Camera.getLayerScale`), a ray's
    distances from the canvas camera's plane too (`levelPlane`: along a ray off the view's axis a copy is farther than
    it is drawn as). Why: an image shows what the canvas does, and what is seen is picked. An XR eye's is its own
    projection's, a ray's in XR then the drawn eyes' (`setShownLevels`; not tried on a device), and the occluder of a
    list none. `freezeLevels` freezes each camera's by itself: a frozen canvas's images and rays may show and pick other
    layers (an option for measurements).
  - **Kept in its unit, converted where it is read** (`getLodDistances`: the CPU's culls, the cell cull, the store's
    band, the wants, the occluder; the fade in the shaders). `uLod`'s overlap is packed below 0 for it
    (`packLodOverlap`), `uLodRange`'s w is 1. Why: `uLod` is in the merge key and the draw table; written anew each
    zoom, the members would be grouped again.
- **A range with a min and no max** (`lod`'s max 0) holds `BaseGeometry.UnboundedLodMax` in `uLod` and `uLodRange`
  (`getLodMax`). Why: the culls (the CPU's, the cell cull, the sphere raster's) test a max of 0 as 0, the fragment's
  fade as none; such a band drew nothing.
- **Every cull drops a copy wholly outside its object's range** (`uLod`): the CPU's, the cell cull and the page store's
  (`PagedCullView.band`, `uBand`: an item and a selected copy by their spheres). Why: its draws discard every fragment
  there; the store had culled and drawn them all, a layer past its band costing as one in it.
- **Representations shown together** are written as layers (`VisualBands`, `repr/visual-bands.ts`): `handOver`'s
  boundaries and one overlap, so ranges meet as the band above needs; its mirror of `fadeLod` (`draws`, `share`,
  `coverage`, `check`) tells an app what a frame shows by distance. Why: ranges written by hand meet only by the exact
  rule above, and nothing checked it. Held on the frame by a test of each target kind, on the store and off it. A
  particle list's layers by the plugin's `setParticleLayers` (`state/helpers/particle-layers.ts`: its layers updated in
  place, their copies drawn until the new are; calls for one list one after another, as each looks for the layers the
  one before made), Automatic Detail's hand-over by `handOver`.
- **A layer's fallback for a target shows where no other layer draws the target itself** (`structure.fallbackLod`, in
  the unit of `lod`; `getParticleLayerBands` gives it, `VisualBands.without`): what a cartoon draws without a trace (its
  atoms as spacefill, `fallbackSize` their radius factor), ball & stick without atoms (beads), both of shapes and
  volumes. Why: a cartoon that stays on under ball & stick hid a lipid's sticks in its spheres (99% of a cell's copies,
  drawn for nothing). The range is the layer's less the others', by the bands as given, once as layers are set, so
  nothing by frame; it hands over to them as layers do. Alone it is the layer's: nothing goes missing for want of
  another. Of two layers that both fall back one's shows (ball & stick's before a cartoon's, else the first's). By the
  spec's layers: one hidden or removed by hand leaves the fallback's range as it was (set the layers again). A layer one
  sees through (`alpha`, `xrayShaded`) does not count: a ligand in a clear surface stays. One range: where another layer
  draws a middle part alone, the fallback shows over it too; of unlike overlaps some pixels by both, never none.
- **Automatic Detail of a particle list** (`state/helpers/particle-detail.ts`: `showParticleDetail`, its spec by
  `getParticleDetailSpec`; the action `ShowParticleDetail`) is what a pack with atoms opens with: a surface, from 300 Å
  a cartoon that stays on, from 100 Å ball & stick over it, element colors coming with it but the list's on carbons (a
  molecule keeps its color as its sticks come). By size on screen, the distances those of a 45° view 1000 pixels high.
  `lodTolerance` 4: at 8 a protein's surface is faceted from 700 Å, at 2 a dense pack takes twice the time. Not a list
  with templates: flattened it is billions of atoms; the page store draws its spheres. The canvas is the app's to set
  (the viewer's `particle-packs.ts`: occlusion by many scales, no far clipping, `occluderOpticalDepth` 12, as 5 leaves
  pixels of the background between dense layers up close). Why: a list's look does not change a scene's settings.
- **A list's first layers are shown one before the others** (`ParticleLayersSpec.first`; Automatic Detail's its
  surface): made and drawn alone, then the others in one update. Only where the list has none yet: layers there already
  are set together, their ranges meet only so. A layer is found again by its number, a tag of its cell, not by the
  tree's order. Why: nothing of a large list was seen till its last layer was made. Two updates, not a transaction: that
  takes all layers back where one fails.
- **A particle target fades its range by the copy** (`lodFadeBy` `instance`, its default: `dLodFadeInstance`, the
  instance's bounding sphere's center taken in the vertex stage, `lod_instance_distance_wgsl`) in meshes, tubes, spheres
  and cylinders; other kinds and `fragment` by the fragment's. Why: a copy's visuals at different depths (a cartoon
  inside its surface) split a hand-over differently per pixel, leaving pixels neither draws; by one distance every pixel
  is drawn by one. Structure representations keep the fragment's (no `lodFadeBy`), and by default no band (`lodFade` 0,
  `lodTolerance` 4): thin coils of two levels dither into dashes in a still view. The point is the center of the
  target's boundary sphere (`getTargetBoundarySphere`, of its elements' centers): every target object's invariant sphere
  is that sphere's, expanded to hold its geometry (`fitTargetInvariantSphere`), as a structure visual's is its unit's
  boundary expanded. Why: a geometry bounding itself (a cartoon's tubes by their points, a surface's far octahedron by
  its vertices) is centered up to 18 Å from another kind's of the same target, a share as far off at a hand-over.
- **Every level of an item has the same bounds** (a structure's surface levels are objects of their own: out by the
  farthest any of them is drawn, a blob's by the coarsest grid, `lodCoarsest`, `getSurfaceLevelsOutwards`; a target's
  and a cartoon's levels are of one object or one sphere). Why: an instance is drawn by the level whose range holds its
  bounds' nearest point; with a coarser level's radius 2 Å larger, an instance within 2 Å of the boundary was before the
  one's range and past the other's, drawn by neither.
- **An instance's distance is spread by its placement** (times `1 + s (h - 1/2)`, `h` a hash of its translation,
  `levelSpreadAt`; `s` the renderer's `levelSpread`, 0.5 by default (`LevelSpread`), 0 none: one for all objects of a
  view, in `LodView.spread`, which the shaders, the kernels and the CPU's predictions all read, and a part of what a
  view is compared by): levels of every kind (spheres, points, meshes, tubes, surfaces: these by their nearest point, a
  band by part by each fragment's distance, times it), on the page store and off it, the store's splits (a split by its
  copy's: its leaves and its sample are other particles), and the coarse levels of template copies expanded on the CPU,
  by the copy's placement (`getCopyBuckets`). Keyed by the placement, never an index: every object and pass that tests
  the instance (the cull, the vertex stage, the raster, a copy's particles) sees the same factor, or a level draws it
  where another does not. A cull that leaves the vertex stage to decide keeps every level the spread can reach (the
  CPU's cells, `lodMin`), an instance it tests alone the levels of its own factor (`setInstanceSpreads`, of the float32
  rows the vertex stage reads; none where the shader composes them), a cell's alone where that takes no more draw
  entries than the cell whole (an entry a draw call without multi-draw, the factors random over a cell). Not without
  integers in shaders (WebGL1, `LodView.spread`): the vertex stage and the culls alike. The levels a view wants made are
  by the same factors. An instance of levels of ranges is always tested alone: a draw of another level runs all its
  vertices to drop them. Why: the instances at one distance otherwise change at once, a line sweeping over a membrane.
  Not a fade's purpose: a band hides one instance's change, the spread that of many together, so a kind with a fade is
  spread too. Not pixel for pixel the same on the store and off it: the store hashes the particle's position, off it the
  instance's translation is hashed (its target's center taken off). Where the spread is 0 the levels of ranges are the
  same: both pick by the nearest point of the target's bounding sphere as the copy turns it (particle-store.md §2).
  Spheres' are not: the store picks a copy's one level by that sphere's center, off it each sphere's is by its own
  depth.

## 2. A level of the copies near a view

- **A finer level's visual is of the copies within a region about the view** (the view's volume to the level's end over
  the spread's least factor, a sphere about it twice as large; all copies for a view without an end or a list being
  moved). Why: a level's object of every copy of its targets costs by that count at each change, where a view draws a
  few of them at that level.
- **A level is drawn while the view's volume is within its region**, else it is off (§1). Near the region's edge its
  visuals are made again about the view, their geometry kept.
- **While they are made again the view is within the region before and the new one**, else the level is off; the new
  region is the level's once every visual is of its copies and what draws them is told. A level off when that began
  stays off until then, and so does one whose making was left unfinished. Why: until then some visuals hold the one
  region's copies and some the other's.
- **A view still within a level's region makes it again no sooner than `NearRemakeMs` after the last time; one outside
  it at once.** Why: near a region's edge the level still draws whole, so a view moving on steadily need not make it
  again each time it nears one; outside, the coarser level stands in until it is made.
- **The drawn view alone is told** (`Renderer.update`'s `tellView`): a pick's update and a ray's (its own camera, a view
  without an end) tell none. Why: a ray's view would take every finer level off and have it made of all copies; and what
  a told view sets off (a changed member laid out, a compute pass) ends a pick's open render pass.

## 3. Held by a host

- **A host may hold the levels** (`LevelsOnDemand.setHeld`; a particle target's:
  `ParticleTargetRepresentation.setLevelsHeld`): while held nothing is made, made again about a view (§2) or let go.
  What is made draws on; a level turned off stays off, the coarser one in its place (§1 holds as it is), till a view its
  copies hold again: then drawn again, nothing made. Released, the view is told again and what it wants is made. Why: a
  host that bounds its own work in a move (a task's time, a frame's) cannot bound what a view sets off here; held, a
  move costs what it draws.
- **Not a prop**: a change of props makes the levels again (the coarsest alone meanwhile, §1); a hold changes nothing
  drawn.

## 4. Kept within a memory

- **What the view told last draws is kept and made, over the memory too** (`LevelsOnDemandHost.getMemory`: of the finer
  levels, the coarsest not counted). Why: the memory bounds what is kept of views left, not what a view shows; a view
  made coarser to fit is worse than the memory it saves.
- **What that view does not draw is let go once it is a while since** (`LevelsOnDemandTimes`), the longest unseen first,
  an item's finer level before its coarser ones, till under the memory. A while before the view was last told, not
  before now: a still view tells once, and what it drew then it draws still; it is told again once after the while, for
  what it left.
- **The waits are the wall clock's, in module values** (`LevelsOnDemandTimes`, `MergedWantsTimes`, `ArenaTimes`), not
  options through every host: they are tuned, not configured. A test steps the clock past them; one about the levels'
  own cooldown may set it (`LevelsOnDemandTimes`, writable for that), and sets it back.
- **A want is of the view told last**: its distance that view's, dropped where no view told it for a while, so what a
  view passed on the way is not made before what it shows. A level is not let go while a finer one of the item is still
  to be made, and one whose coarser level is neither held nor wanted is dropped: no turn makes it.
- **An item forgotten is held by no level** (`LevelsOnDemand.forget`: a store's target replaced in place, a flat list's
  target whose finest level is now coarser, its quality lowered): a view that draws it has its levels made anew. Why the
  whole item: a level held but not made would be read as drawing, the coarser ones then not drawing before it.
- **A make that fails holds nothing**: the items a turn added are let go where the host's update throws
  (`LevelsOnDemand`'s turn), what it made of them dropped by its next update of their levels, and a view that wants them
  has them made again. Why: held, an item is never asked for again, and a level held but not made reads as drawing.
- **What is let go is destroyed**: a surface in the vertex arena gives its pages and triangles back
  (`destroyTargetGeometry`), after what drew it is told. Why: the memory is the arena's, and a surface only dropped
  holds it for good.
- **A mesh lets its finer levels go by a cut** (`cutMeshLodLevels`, a units builder's `letGoLevels`): its arrays from
  the coarsest kept level on, the levels' ranges as made from that level, nothing made again. Why: the coarser levels
  are the arrays' tail already; building them again was a chain's CPU work for memory alone.

## 5. An image is of the settled view

- **An image's view is primed, then drawn once** (`ImagePass.primeLevels`): told what it wants with nothing drawn
  (`Renderer.primeView`), again once that is made (`Scene.whenViewMade`), till nothing is left to make; then the image's
  renders, once. Within `MaxPrimes` primes and `ImageWaitTimes.levelsMs`, counted from the last surface made
  (`Scene.getViewMadeCount`); past them it is of what is made then. Why from the last: made in turns (§6) a view of many
  surfaces takes long and is getting there, a limit from the start would cut it off. Why: an image is one frame, read
  once; a frame of the canvas is followed by others that draw what was made, an image is not. And a render is the costly
  part (illumination traces it): rendering till settled would draw it for nothing.
- **The whole frame's view is primed**, a tiled image's once, not a tile's; **an image's renders tell nothing**
  (`Renderer.setStillViews`, `LodView.still`). Why: a tile's part of the view told last would have what the other tiles
  want let go over the memory (§4), and a near region's level turned off (§2).
- **A primed view is told whatever the time since the last** (`Renderable.tellWants`'s `force`): not once a while as a
  moving view's (`MergedWantsTimes`), or an image taken soon after a frame would wait for nothing. Its version is not
  compared (it is a cull's, after it): the next cull's view is told again whatever its version.
- **A page store's records are read back by the prime** (`MergedCuller.whenTold`): a cull on the GPU of the view, no
  draw (`prepareCullView`), its records read and told at once, not by a later cull as a frame's. Why: a frame's are read
  at the next cull, a render later. The wait gives whether anything was left to make once they are told; nothing left
  ends it. Why: a frame drawn meanwhile has each prime cull anew, so there are always records to read, and a view with
  nothing left to make would never settle. They are copied when the prime is, a read in flight or not. Why: a frame of
  another view may cull while they are waited for.
- **Settled is each owner's to say** (`MergedWants.whenMade`, a page store's `paged.wants.whenMade`,
  `LevelsOnDemand.whenSettled`, `UnitsView.whenMade`): nothing wanted left, no turn to come or running, what was made
  read as drawing; a level's copies being made again about the view (§2) at once. Given up counts as settled (held,
  disposed, not live): the wait is for work that will come, not for work that won't.

- **A geometry export is of the finest levels, whatever the view** (`Canvas3D.holdFinestLevels`,
  `MergedWants.holdFinest`): every item of the visible structures made at its finest and kept over the memory (§4) till
  released, what views tell meanwhile adding nothing coarser. Why: a file is looked at from anywhere; what a view had
  made leaves the rest of it coarse. At a quality by the structure's size, the level the whole affords, what it is
  without levels (a surface's coarsest). Of particle targets the cartoons drawn as meshes too, each copy once: a far
  object its near one draws is left out (`finestValues`), and what an update meanwhile brings is made too. Their
  surfaces made on the CPU are written at the finest made.
- **A structure's cartoon is drawn from control points where the backend can** (`tryUseGpu`, WebGPU), as a target's; the
  rules of this section on cartoons are the built mesh's (WebGL, `tryUseGpu` off). Why: no mesh to make or hold, its
  levels a grid's choice each frame. With levels at a quality by the structure's size its finest grid is a medium
  quality's too (`withFinestLevel`). An export builds its surface, coarser the more points it has in all. The two look
  the same (`geometry.md` §5).
- **A small structure's cartoon has every level at load** (`MeshLevelsOnDemand.minResidues`, by its symmetry groups'
  polymer residues). Why: little memory or time to save, and its first frames would show it coarse.

- **At a quality by the structure's size a cartoon's finest level is a medium quality's** (`refineOnDemand`), where its
  levels are made on demand in a merged visual: only there is the finest not made of the whole. An export holds the
  level about as fine as the size's quality. Why: the size bounds what the whole costs, not what a near view shows.

- **Without a context a structure has its finest level alone**, at the quality given (a representation made without a
  canvas: `lacksLevels`, `UnitsLevelsRepresentation`). Why: nothing draws a coarser one or wants a finer one; what reads
  the objects reads the finest. A canvas attached after a load has the representations updated for its context
  (`addRepresentationsToCanvas`), one being made meanwhile once it is, the levels made then. Detached again they stay as
  the canvas had them, an update's too: its context is kept.

## 6. Each stage at its own distance

- **A level means comparable quality, not a shared distance** (`gl/lod-pixels.ts`): `y` the Å a CSS pixel covers at an
  instance's view depth (orthographic: the view's); a stage of any kind starts where its own error reaches its tolerance
  in pixels of `y`. Why: what levels of other kinds and data share is the loss their start means; a band of distances
  shared by kinds snapped each stage to the next boundary past its error, holding a finer stage up to the band's ratio
  longer (spheres shrinking well under the pixel size, a copy's levels a band late).
- **A sphere level starts where the finer level's spheres are the pixel size across** (`getLodPixelRanges`):
  `2 r sizeFactor s` of the whole (the stride unclamped by the count), never before a finer level's start. A larger
  stride step then draws fewer, larger spheres at every distance.
- **A merged object's sphere members keep their own ranges** (`Merged.cullLevels`, `tSegment`'s level starts,
  `uLodView`): the object is culled by all members' ranges together (each level from their earliest start to their
  latest end), the vertex stage drawing a member's item by its own (`memberLodRange`). Sphere levels by size on screen
  are not in the merge key (`getMergeLodKey`): members of other sizes and layouts are one object. Why: per-member ranges
  in one key split a cell pack's spheres into 100 objects; the members' ranges differ by a few % there, so the levels
  drawn together cost a few % of vertex work. In the page store a member's ranges are its stage rows' (particle-store.md
  §2).
- **A kind's far level is drawn inside its own shader and render objects**: one more level of the same geometry, never a
  hand-off to another kind's objects; its shape is the kind's (one octahedron of the target for surfaces and cartoons, 6
  vertices). Why: no seam between objects, no second cull, nothing to keep in step.
- **A cartoon target's far level is one octahedron too, after its strips** (`tube-octahedron.ts`,
  `TubeOctahedronItems`): its tube's first point, drawn by the tubes' shader in their objects, 6 vertices whatever the
  chains' length. Why: the strips are a point's each, four vertices of every point run; a cell's copies turned at a few
  frames a second.
  - Of the area the strips it replaces cover where it starts (`1 - exp(-s)` of their outline), not of a volume as a
    surface's. Why: a cartoon's outline is mostly empty, filled its copies would grow where the level changes.
  - A pixel's area at least, as a strip is a pixel wide. Why: smaller, most copies fall between the pixels' centers.
  - Its start the target's own by its trace's reach (`lodFarPixels`), the levels before it ended there; never in place
    of a near level whose indices no buffer holds (`getItemListPattern`).
  - A level before it that would start past it ends where it starts: no range and no band of its own
    (`LodView.getRange`, `memberLodRange`, `stageAfter`), the octahedron fading with the level before both. Why: both
    drawn there covered pixels twice, or the octahedron had no fade.
- **A clip ghost culled on the GPU has two levels** (`getGhostLevels`), a region and a list each: a target's far
  octahedron for its copies at that level, the coarsest level before it for the others; without a far level the coarsest
  alone. Each target's own (its segment data's, `GhostNearLevel`; a cartoon's the strips, one list of items for all),
  the octahedron where no surface is made yet. Why: a removed part near is to look like its surface or cartoon; a region
  a level would hold each copy's slot as often.
- **A CPU surface's far level is one octahedron of the target** (`createTargetOctahedron`, `setTargetSurfaceLevels`):
  along its points' principal axes, of the finest surface's volume, from where its bounds cover `FarOctahedronPixels`
  (6, `lodFarPixels`) on; a grid level starting past that none. Its levels' starts are its own (`LodLevelsValue.own`):
  merged as the sphere members' above (their starts in `tSegment`'s texel 7, the object culled by all members' ranges
  together, the key their count). Why: the far level is for a copy a few dozen pixels across, a size on screen of its
  own; one shared start draws a lipid as octahedra at a few pixels and a ribosome at hundreds. Made without a grid: a
  target too small for any grid has a far level.
  - **Off the store, a target's surface is made when a copy is near** (`TargetFarOnly`, `MergedWants.memberLevels`): a
    flat list's CPU-surface targets drawn by their far octahedra first (one object, each member's start its own),
    standing in before their far level; a target a view draws within twice its far start has its surface made as an
    object of its own (without the octahedron), the stand-in turned off in place. Kept within `lodNearMemory`; over it
    the ones no view drew near for `letGoCooldownMs` (before the view last told: a still view is told again then) are
    let go, the longest ago first, their octahedra standing in again. Why: a cell of thousands of targets, nearly all
    far, made every surface at load (yeast: 54 s); the far object laid out again per target made would copy its millions
    of copies each time. A near surface is of the copies within a region of the view alone (`near-copies.ts`), by bucket
    of the distance it is made from, and of the levels from the finest a copy wants on (`getNearProps`); the near
    surfaces merge in chunks of `NearChunkTargets` (64) and `NearChunkBytes` (32 MB, their copies' too). Letting go
    waits for the frame's end: the cull tells its wants while drawing. Why: a cell in perspective has millions of copies
    near, most a few pixels across; every surface's finest, or one object of them all merged again per batch, ran out of
    the JS heap.
  - **They are made in turns, the nearest target first** (`makeFar`): a turn is an update of the representation of its
    own, one target at least, about 30 ms (`TargetBatchTimes.turnMs`); what no view asked for in a while is dropped
    unmade. Why an update of its own, not pauses in one: other updates (a theme, a clip, a region) wait in the same
    queue and take their turn between. Why at all: made in one go, a jump into a cell blocked the page for 22 s.
  - **An update of the list leaves none made and not drawn** (`endUpdate`): what is made till then is drawn with it, its
    octahedra off. Why: the state between a surface made and its group merged is this stage's alone; left to the next
    turn, targets were drawn twice, or objects of a list gone. Letting go is a task of the queue too, never amid an
    update.
  - **An update's far-only targets are found apart from the ones before** (`farNext`), theirs once it ends well. Why:
    one that fails midway leaves what was drawn, which is let go and made again by the targets before; by the few found
    till the failure, all near surfaces were let go with nothing standing in.
  - **While one waits for what is wanted, and a second after, nothing wanted or made is dropped** (`whenFarMade`),
    whatever the memory. Why: an image tells its view once, the canvas its own at each frame; the image's were dropped
    as not asked for in a while, made again at each prime and never all there. But what an export held and gave up is
    made no further, whoever waits.
  - **A target whose surface fails is left as it is drawn** till the list's next update, the others made, the error
    logged. Why: one bad molecule is not to fail an image or an export.
  - **What is made is drawn at intervals** (`FarDrawMs` for a target drawn far till then, `FarRefineMs` for one made
    finer). Why: a chunk is merged again whole at each draw; drawn a surface at a time that was most of the work.
  - **A cartoon drawn as a mesh is made so too** (no WebGPU, `isFarOnlyTarget`): its far object is its coarsest grid
    (`CartoonMeshPart` `'far'`), standing in till a near one, of the grids from the wanted one on (`TargetNearLevel`),
    is made, a quarter ahead of where it is wanted (`CartoonMakeAhead`); within `lodNearMemory` as the surfaces. It is
    of all the target's copies, not of a region's. Why: a view that jumps draws no copy missing, and the copies of
    molecules with a trace are few beside a cell's lipids. Without a backend, with one grid or without levels it is made
    whole at load. Why: a whole view draws no cartoon, and their meshes at every grid were 12 of 15 s of a load. Why the
    far stage, not levels each a visual of its own: a level's object merges all its meshes again for each one made.
- **A volume target's isosurface has levels as a structure's surface does** (`target/volume.ts`): with WebGPU in the
  vertex arena, made as a view tells what it wants, one member of all of them; on the CPU by the far stage above; both
  on the page store and off it. Why: a list of a map's copies is as long as one of a structure's.
  - **Its grids are one chain, each the mean over a step of the finer one** (`core/math/geometry/grid-levels.ts`,
    `gl/compute/grid-levels.ts`, `VolumeLevelBuffers`), kept by the volume and let go with it, made once whatever its
    iso value. The finest is the volume's own grid, whatever the quality. A value that is no number is the grid's mean
    in the coarser ones. Why: a mean over one is none, and the holes grow a step a level.
  - **Each grid has an iso value of its own, that covers the area the finest does** (`getGridLevelIsoValue`), found by
    counts of the grids' cells made with them. Why: means flatten what is a few cells thick. At the one iso value a
    crystal's map loses 99 % of what it encloses at the first level; by volume a ribosome's withers to a stub, by area
    it stays within 5 % at every level, its hollows filled.
  - **What an iso value encloses is the side with fewer points on the box's faces** (`isGridRegionBelow`), of an even
    count the sign's. Why not by the sign alone: a dark particle in a map of positive values is below its iso value.
  - **Its octahedron is of the region the iso value encloses** (`measureGridRegion`): along its principal axes, of the
    area it covers, found in one pass over the grid without a surface. Why area: by volume a map's is a sliver, as its
    levels.
  - **As many levels for every volume** (`VolumeTargetSlots`), those of a small one that are none of no range; in a list
    with structures' surfaces theirs as many too (`lodSlots`), padded with ones of no range. Why: a merged object's
    members have one count of levels.
  - **Its levels start by its largest copy** where copies are of sizes (`scaleByRadius`, `lodScale`). Why: a level is
    picked by distance, a copy's scale unknown to the pick; the smaller copies are finer than they need be. The scale is
    rounded up, by quarters of a doubling. Why: the surfaces are made again where it changes. The page store does not
    draw volumes scaled so: a list on it alone (a slot list) shows none.
- **A template copy's coarse level by halvings of its spacing** (`getSpacingHalvings`, `spacingHalvings` in WGSL): level
  `l`, of a spacing its template's times `2^l`, from where that spacing is `PagedCoarsePixels` pixels (4: a level's
  spacing, not its error; a tolerance to tune, nothing depends on its value); none under `getLodBase` (an atom the pixel
  size across: a copy whole, as a sphere level 0); a budget's bias a level coarser a step, from level 1 (a copy at level
  0 stays whole, may split and wants its leaves under any bias; why: a copy filling the view drawn coarse is the error a
  budget must not make, the far copies hold most of the primitives). A split copy's leaves near where its first coarse
  level's spacing is more than its distance allows, where `copyLevel` starts that level. The CPU's and WGSL's halvings
  agree to the float at each start (`webgpu-spacing-halvings.test.ts`): a copy's bucket and its cull's level are the
  same.
- **Levels of ranges (meshes, tubes, surfaces) by their own boundaries**, by error over their tolerance (in the page
  store by their stage rows). A hand-off between kinds starts where the coarser kind's error reaches its tolerance.

## 7. Strides by dimension

- **A sphere level's stride is by its items' layout's dimension `d`** (1 a fiber, 2 a sheet, 3 compact, between where
  the data are; `getDimensionStrides`): `k = round(stride^(d/3) / sizeFactor^d)` of the level's own stride, nested as
  `getNestedStrides`. Why: the levels' boundaries assume the compact chain's spacing on screen (`stride^(1/3)` items
  apart); a sheet keeps that spacing by dropping fewer items a level, where the compact strides leave holes in it.
- **Level 0 draws every item** (stride 1, scale 1) whatever the size factor and the dimension; the formula applies from
  level 1 on. Why: the size factor is how the nearest view looks (smaller spheres, the gaps between them shown), never
  strided away there.
- **A level's scale is `o · kept^(1/d)`** (`getDimensionScale`), `o` the level's overcover over the compact layout's
  (`stride^(1/bias - 1/3)`), constant over the level. Why: the density `s^d / k` is then `o^d` at any `d`, a sheet
  covered as a compact target is; and at `d` 3 and size factor 1 the levels are the chain's as they were.
- **The chain's defaults: strides by 7 (1, 7, 49, 343), overcover 0** (`LodChainDefaults`; `o` 1 at every level, the
  items' volume kept). Why: judged by eye on mesoscale packs and measured against full detail, the chain's own biases
  (overcover 1) covered up to 1.8× the volume at mid distance and looked lumpy, overcover 0 within 1 %; step 7 against
  10 is less lumpy and pops less for about 10 % more spheres. Both are parameters (`lodStrideStep`, `lodOvercover`).
- **A volume's dots thin to about 700 whatever their count**: their step is by it (`getVolumeDotStrideStep`: the count
  over 700, times the size factor's cube, in three equal steps), 7 the least, as a structure's; no option. Why: strides
  by 7 end at every 343rd, 30,000 dots a copy of a volume of ten million, for as many copies as a list has. Why 700:
  100,000 copies of so many took 5 ms on WebGPU and 17 on WebGL2 (a large desktop GPU); down to 8, a far copy was a
  cluster of balls and only WebGL2 faster. Why not more levels: a sphere's data and both backends' shaders hold four.
  The price: a larger dot at a switch (3.2 times as large where the step is 32, 1.9 at 7).
- **The dots of a volume alone are as large as covers as much of a view as all of them do** (`LodCover`), not as keeps
  their volume: measured on the CPU where they have levels (`lodPixelSize` above 0; off by default), along at most
  27,648 lines of sight in three oblique directions (one direction for over two million dots), again for another size. A
  level's radius is the distance that as many lines have at most to one of its dots as all dots cover. Why: the cube
  root keeps the area only where dots hide each other. Dots of half a cell lost 10 to 44 % at every 49th and 21 to 65 %
  at every 343rd on maps and a tomogram, now 2 % at most over those directions, up to 8 % in others, 16 % in a tomogram.
  **Along an axis of the grid, or near one, they cover up to 3.6 times as much**: there all dots stand behind each
  other, a level's do not. It takes 6 to 210 ms for up to 580,000 dots, the most for dots of many cells. Each level
  starts where the finer one's dots, as large as they are, are the pixel size across (§6): by the cube root's distances
  the larger ones were balls of several pixels.
  - **Their strides are the chain's whatever the size factor.** Why: they are measured as large as they are; the longer
    strides of a small factor (§7's, for the size of large items) were balls of up to 250 pixels at the first switch.
  - **Only dots of one size are measured** (`LodLevelsValue.covering`); of sizes of their own (a theme's by value) the
    levels keep the volume. Why: measured as the largest, a level covered less than by the cube root.
  - **Where under 300 lines are covered, none counts as hidden** (`sqrt` of what a dot stands for), and a dot stands for
    no more than there are. Why: of fewer lines a level's share is chance, and one dot alone grew with the distance.
- **A target's dots keep their volume** (the cube root). Why: what covers more is more pixels to fill, which are most of
  the time of many copies: 103,823 of a ribosome's map took 22 ms for 14 on WebGL2, and 35 to 41 for 26 zoomed in, for 7
  to 13 % of its area. And measured sizes are each target's own, so are the distances: no two would merge.
- **`kept` is the items a sphere is drawn for**, the level's drawn stride of a coarse read's `base` (at most the whole),
  not the stride asked; `o` by that count among the levels' strides, interpolated in the log of the stride
  (`getKeptOvercover`). Why: a level a coarse read rounds, or one finer than its base, draws as densely as a level of
  its drawn stride, neither the asked one's size nor the next coarser level's overcover.
- **The ranges by each level's own error** (§6): a layout's levels start where its finer level's spheres are the pixel
  size across, a sheet's and a compact target's apart. In one store, one object and one cull, each member's counts,
  scales, strides and ranges its own.
- **A target's sites carry their dimension** (`ParticleSites.dimension`): the data's where they give one, else estimated
  of the whole once, before a coarse read (`ParticleSites.coarsen` carries it; `getSitesDimension` reads it, estimating
  only where none). Why: an estimate can be wrong (holes, or spheres in excess), the data know; a coarse read's sites
  are too few to tell, and every n-th of a lattice is a line of it.
- **A target's sites in a spatial order** (`ParticleSites.inSpatialOrder`, `@molstar/model`: Morton order of a fine grid
  over their box, each chain's among its own, a cell's sites scrambled: a cell of a sheet of millions holds several),
  made where their order is fixed: the pack writer always (a pack's read as written, views of its bytes), the mmCIF
  reader at load where asked (`spatialOrder`, off by default: in place, about 1 s on the yeast cell's 7 s load, 20 M
  sites). A `structure` target's atoms are not reordered (its model's order). Copies needed no change: those sampled by
  order are in a spatial one already (`Particle.getSampleOrder`, a pack's levels). Why: a level keeps every stride-th
  item, so in the data's order a lattice whose rows are a multiple of the stride draws lines, and lipids of a few beads
  keep the same bead of each (one leaflet); the data stored reordered, no remap (a pick is a copy's, a site drawn and
  colored by its own values).
- **The estimate is of a sample of a fixed size** (`estimateLayoutDimension`, `@molstar/model`): the slope of the log of
  the mean count of neighbours against the log of the radius, from a few spacings to `DimensionFarSpacings` of them or a
  quarter of the box, about queries hashed over the sample; a radius counted by the queries whose ball it is within the
  box on each axis thicker than the ball; a whole dimension within `DimensionWholeSnap` of one, else to a tenth, clamped
  to [1, 3]. Why: a bounded cost at load whatever the count; queries anywhere (a centroid may sit in a void), off the
  edges, where a ball holds fewer; a whole dimension and tenths, so an estimate a little off gives its strides, not a
  neighbour's rounding of them.
- **Compact where the estimate cannot tell**: under `DimensionMinCount` items, fewer than `DimensionMinRadii` radii
  counted, or a fit off its line (`DimensionMaxResidual`: clusters with gaps between them, a rod compact at the near
  radii and a line past its width). Why: such a layout has no one dimension to keep a spacing by; a rod or a cluster is
  compact at a level's spacing, and too few items draw as the chain did.
- **The sample and the queries picked by a hash, independently.** Why: every n-th item of a lattice is a line or a sheet
  of it, and a sample stratified by the items' order has fewer close pairs, its slope too high.
- **A coarse site's sphere mesh is scaled by the stride's cube root, whatever `d`** (no levels for meshes): the sample's
  volume kept. Why: a mesh is drawn so at every distance, the nearest too, where a fiber's `stride^(1/d)` would be
  spheres as many times as large as its stride.

## 8. A stage keeps its apparent size

- **A sphere stage's scale is the stage's**, constant over the distances it spans (a stride's `LodLevelsValue` scale; in
  the page store its stage row's, read by the stage index drawn). Why: a scale by level would change a stride's spheres
  within the stage; the size steps only where the stage changes, where the spread scatters it.
- **The corrected reach** (`getStageReach`, the page store's stage rows): the member's reach with its largest sphere at
  the stage's scale, never less than the reach. The cull's frustum, clips, Hi-Z test and raster size test read it; the
  level is picked by the member's bounding sphere (the stage follows from the level). Groups are padded by the largest
  stage reach, and the records predicted by a member's largest, its own reach and the stage's both times the instances'
  largest scale. Why: a coarse stage's spheres reach past the member's own; tested by its reach, a copy at a view's edge
  is cut off with its spheres in view, and one behind an occluder hidden with its spheres poking out. What occludes
  stays the pyramid of the last frame's depth, never a reach.
- **A tube's coarser grid is as wide as its finest on average** (`getTubeWidthScale`, a level's scale, read by the
  tube's vertex stage): a round profile's offset times the finest's mean width over the grid's (a polygon of `n` around,
  its vertices on the profile: `n sin(π / n) / π`); corners, strips and the far level as they are. Why: the polygon's
  mean width, not its circumscribed one (`1 / cos(π / n)`, wider than the profile at every angle): a reader sees the
  width on average, and the finest drawn stays as it is.
- **A surface's coarser level is drawn offset along its normals to the finest's volume** (`measureSurfaceLevelOffset`,
  where a target's levels are made on the CPU, `setTargetSurfaceLevels`): by `(V_finest − V_level) / A_level`, twice
  (the second for the curvature's part), the mesh's bounds out by the largest. Why: a coarse grid's marching cubes cut a
  Gaussian's convex falloff by chords (larger) and drop parts thinner than the grid (smaller), each by the data; an
  offset measured when made fits both, a constant `α · grid` neither. The kernel is not widened with the grid: a wider
  kernel joins parts a grid apart, which no offset undoes.
  - **At most half the level's cell either way** (`SurfaceLevelError · grid`). Why: a level that lost or gained more
    than that is not mended by moving its surface; unclamped, a level missing a part would swell to make up its volume.
  - **Only where both meshes are closed** (`isMeshClosed`: every edge two triangles'). Why: an open mesh's signed volume
    is not one; an offset by it moves the surface by an arbitrary amount.
  - **Coverage checked after the offset** (`coversSurface` on the level as drawn). Why: the level drawn is the offset
    one; a level short of coverage before its offset and within it after is a level, one past it after is none.
- **Ball & stick: sticks to the end of the finest level** (`sticksUntil`, Å a pixel), at least `stickMinPixels` wide
  (`LodLevelsValue.minPixels`, CSS pixels) and, as lines, than a pixel of the pass drawn (a canvas or a pick below full
  resolution), then spacefill's levels (`getLodBallsLevelsValue`). Why: fewer balls without sticks read as loose dots,
  sticks thinner than a pixel are lost between pixels. By default until 0.7, within spacefill's finest level at the
  default pixel size (its first solid spheres every atom, not few large ones; not at `performance`'s), and a pixel wide:
  thickened sticks drawn far cost most (1.15 and two pixels: `isg_mature` close up 14.4 ms, 10.5 with the defaults),
  thin ones show single chains. Until a target's sticks are made its balls are drawn larger (`bare`), so nothing is
  missing. On a page store a copy changes whole, by its own distance; off it an atom and a stick each by theirs, so a
  large copy at the end shows both. Balls of meshes have no levels: their sticks are drawn at any distance. A clip ghost
  is of the balls alone.
- **Ball & stick of structures** has the same levels by `lodPixelSize` and `sticksUntil` (`withBallsLevels`), its balls
  not larger (`lodBalls` 1): its sticks are made with them. Only where balls and sticks within units are both drawn, as
  impostors, in a grid (`cellSize` above 1): else none. Why: sticks alone would end in nothing, balls alone stay loose
  dots. On by default from `Structure.Size.Huge` (30,000 residues), where a whole view's sticks cost more than all else;
  smaller ones, ligands and focus views as before. Bond orders do not change with distance (at a protein's usual view a
  double bond's sticks are under two pixels already); bonds between units, drawn a structure at a time, have no levels.
  The balls' bounds, and by them the instance grid, hold every atom at full size (`getBoundsSizeFactor`), as spacefill's
  do, not the larger spheres of the levels of fewer atoms.
- **A target without bonds** (an atom a residue) has spacefill's balls at its finest level too (`LodBare` `whole`), on
  the store and off it, as a prop changes and exported; without levels its balls stay small. Why: its small balls alone
  are specks.
- **Sticks are made as views draw a target's balls at their finest level**, off the store and on it by one maker
  (`sticks-on-demand.ts`): in turns, frames drawn between and updates waiting let first; the bonds found before, in
  turns too (`prepareParticleSiteBonds`), and their cylinders filled (`withPreparedSticks`). Their sizes and colors are
  the balls' tables by type (`Cylinders.siteTypes`), not an entry an atom made again. On WebGPU no cylinders are made on
  the CPU: a stick is its two sites (`Cylinders.sites`, `dCylinderSites`, 8 bytes, and 8 a site for a copy of the
  sites), unpacked by a kernel from the packed bonds (`compute/packed-bonds.ts`, a `DataArray.gpu` writer: a pack's as
  stored, else packed after the search) and read by the vertex stage; an export reads them back as cylinders
  (`Cylinders.expandSites`). Why: a third of the GPU memory, nothing kept on the CPU but the pack's bytes; the reads
  cost 2 to 4 % of a frame. WebGL fills cylinders (48 bytes). Over `stickMemory` those no view drew for a while are let
  go, their bonds too; a still view is told again once for it, not on and on. Held for an export (`holdFinest`) all are
  made and kept.
- **Sticks are merged in chunks of 64 targets and 131,072 copies at most** off the store (`createSticksChunks`), a
  target of more copies alone. Why: one made merges its chunk again, all its copies' poses and bounds written again: a
  cell's large targets in one chunk were seconds of blocked page at each new view.
- **Which targets want sticks is told by the GPU's cull** where it culls (`MergedWants.drawn`), as a surface's levels
  are. Why: the search on the CPU made a sphere, a factor and a grid entry of each of 31 M copies at the first close
  view, 3 s and hundreds of MB.
- **Applied where drawn, never baked** (`LodLevelsValue`'s `offset`: an object's level `uLodOffset`, a merged or a page
  store's member's a segment's, by `uLodLevel`): the mesh vertex stage moves a vertex along its unit normal by its
  level's offset, both backends; a surface is made as extracted, its bounds (and a store stage's reach, by them) out by
  it. Why: one method for surfaces made on the CPU and on the GPU (no marching cubes of their own), as a sphere stage's
  radius scale; the value one function's (`getSurfaceLevelOffset`), a CPU mesh's along its own normals
  (`getMeshLevelOffset`: closed, its normals' side). Cost: a uniform or a texel and a normalize a vertex.
- **Where the finest is not at hand, an estimate by grid** (`getSurfaceLevelOffset`: structures' levels, targets' made
  on the GPU, `applySurfaceLevel`): a molecular surface's `0.15 (g − g₀) + 0.025 (g² − g₀²)` outwards, `g₀` the finest's
  grid (`lodFinest`), within half a cell; none for a Gaussian's or a blob's. Why: measured by projected area (what is
  seen), a molecular surface thins by about a fraction of the grid whatever the shape; a Gaussian's chords fill
  crevices, not its outline (within 5 % to 4 Å), and at 8 Å keep or lose thin parts by the shape, either way; volume
  overstates a Gaussian's growth.

## 9. Setting them, and reading what a view draws

A particle list drawn by its targets (the `target` representation) has its options in two places: its own props, and
`structure`'s, the props of the targets that are structures or sites, or `volume`'s, of those that are volumes ("both
groups" below; a surface is an isosurface there). **One `structure.type` draws every target of a list**: spheres here
and surfaces there are two representations, each of its own list. An option of another kind than the type drawn changes
nothing. The levels of a list of both kinds are kept within the memory of both together (`getListLodMemory`).

| Option              | In          | Draws                  | What it sets                                                                                                                              | Default    | Off        |
| ------------------- | ----------- | ---------------------- | ----------------------------------------------------------------------------------------------------------------------------------------- | ---------- | ---------- |
| `lodPixelSize`      | props       | `spacefill`            | CSS pixels a finer level's sphere is across where the next starts; larger: coarser                                                        | 3          | 0          |
| `lodStrideStep`     | `structure` | `spacefill`            | a level has every this-many-th sphere of the finer one (§7)                                                                               | 7          | -          |
| `lodOvercover`      | `structure` | `spacefill`            | how far a level's spheres grow past keeping the volume, 0 to 1                                                                            | 0          | 0          |
| `lodTolerance`      | both groups | surfaces, `cartoon`    | pixels a level may be off the finest where it starts; larger: coarser                                                                     | 4          | 0: 1 level |
| `lodFarPixels`      | both groups | surfaces, `cartoon`    | pixels a target's bounding radius covers where it becomes one octahedron (§6)                                                             | 6          | -          |
| `lodFade`           | both groups | surfaces, `cartoon`    | the share of a level's start it is dithered in over (§1)                                                                                  | 0.1        | 0          |
| `lodFadeBy`         | props       | all                    | levels' bands and the `lod` range by the copy (`instance`; the range in meshes, tubes, spheres, cylinders) or by `fragment` (`group` too) | `instance` | -          |
| `*LodMemory`        | `structure` | surfaces, GPU          | MiB of a type's finer levels kept (§4): `blob`, `gaussian`, `molecular`; `isosurface` in `volume`                                         | 256        | 0: all     |
| `lodNearMemory`     | both groups | surfaces, cartoon, CPU | MiB of the meshes made for near copies kept                                                                                               | 256        | 0: all     |
| `cartoonLodMemory`  | `structure` | `cartoon`              | MiB of a grid's shared indices; a target of more points starts at a coarser grid                                                          | 32         | 0: all     |
| `gpuCulling`        | props       | all                    | who culls and picks the levels, not which: `auto`, `true`, `false`                                                                        | `auto`     | `false`    |
| `pageStore`         | props       | all                    | whether the GPU's page store draws the list, not at which levels                                                                          | `auto`     | -          |
| `lod`               | props       | any representation     | the range it is drawn in as a whole: min, max, overlap in `lodUnit` (§1), no level                                                        | 0, 0, 0    | 0, 0, 0    |
| `lodUnit`           | props       | all                    | what `lod` counts in: Å from the camera plane, or by size on screen Å a pixel, the overlap a share (§1)                                   | `distance` | -          |
| `colorLevels`       | `structure` | all but blob surfaces  | colors by a target's atoms or residues near the camera, each `until` a size on screen (§10)                                               | none       | none       |
| `colorLevelOverlap` | `structure` | with `colorLevels`     | the share of a level's `until` it mixes with the next over                                                                                | 0.25       | 0          |

- **The levels seen**: the renderer's `debugLevels` tints each draw by its level, red for 0 (the finest) through orange,
  yellow, green and cyan to blue for 5 and coarser. Not the points.
- **The levels counted** (`Canvas3D.readDrawnLevels`, `DrawnLevels`): the copies of the current view at each level, by
  the kind of geometry (a surface made on the GPU a `textureMesh`, on the CPU a `mesh`; as many levels as the kind has,
  a surface's last its octahedron), from the lists the GPU draws by, the records it wrote itself read back. The view is
  culled again for it, without the occlusion; nothing is drawn. `stats.instanceCount` has none of those culled on the
  GPU. Why: that no copy is left out (§1) is then a number to check.
  - **Never fewer than the copies in view; more where a copy is listed twice**: at both levels of a band, and, off the
    page store, spheres and surfaces made on the CPU at each level the object's targets reach at that distance (§6, the
    vertex stage then draws it at its own). Copies just outside the view are in it by their bounds.
  - **By the level its own target draws**: one a target has no surface for (a grid that has lost parts of it, a level
    not made yet) is the one drawn in its place, its octahedron at the latest, nearer than `lodFarPixels` says. The tint
    is a list's, its first target's: another's may be off where their targets draw other levels.
  - **A page store's class draws by the cull's own counts** a target and level (`MergedCuller.getClassCounts`), not
    their instances' poses. Why: those are of every copy, too much to read back for a large list.
  - **A copy is an instance of an object**: a target drawn by two objects counts twice.
- **The settled view waited for** (`Canvas3D.whenLevelsMade`): the view primed as an image's (§5), whether what it wants
  was made in time. An image waits by itself; a frame does not, it draws what is made.
  - **The same view drawn the same** with `anew`: what earlier views had made is let go first, then what this one wants
    made (`Renderable.letGoViewMade`, `MergedWants.letGoAll`). Why: a surface made on the CPU is made from the finest
    level wanted so far on, its coarser ones to that one's volume (making each alone costs more), so a view come to from
    near differs from one come to from afar. An option, not the default: coarser levels are drawn meanwhile, and what
    was made is made again.
- **A list by hand** (`Particle.create`, `@molstar/model`): the coordinates, a target id a particle, and what each id
  is.

```ts
// two molecules, 10,000 copies of them on a sheet, drawn as Gaussian surfaces
const molecule = (length: number): ParticleTarget => ({
  kind: 'sites',
  sites: {
    count: 200,
    positions: Float32Array.from({ length: 600 }, (_, i) => Math.sin(i * 12.9898) * (i % 3 === 0 ? length : 8)),
    radii: new Float32Array(200).fill(1.7),
  },
});
const list = Particle.create({
  coordinates: Float32Array.from({ length: 30_000 }, (_, k) => [(k / 3) % 100 | 0, (k / 300) | 0, 0][k % 3] * 50),
  targets: Int32Array.from({ length: 10_000 }, (_, i) => i % 2),
  targetMapping: new Map([
    [0, molecule(10)],
    [1, molecule(20)],
  ]),
});

const provider = ParticleTargetRepresentationProvider;
const themes = { colorThemeRegistry: ColorTheme.createRegistry(), sizeThemeRegistry: SizeTheme.createRegistry() };
const repr = provider.factory({ graphics: canvas.graphics, ...themes }, provider.getParams);
const props = PD.getDefaultValues(provider.getParams(themes, list));
const structure = { ...props.structure, type: 'gaussian-surface', lodTolerance: 4 };
await repr.createOrUpdate({ ...props, structure }, list).run();
canvas.add(repr);
// the camera set by hand: not reset to the whole scene once it is committed
canvas.setProps({ camera: { ...canvas.props.camera, manualReset: true } });

// the point looked at from `radius` away; nothing within 5,000 Å of it clipped (`getFocus` clips to `radius`)
const look = (radius: number) =>
  canvas.camera.setState({ ...canvas.camera.getFocus(Vec3.create(2500, 2500, 0), radius), radius: 5000, radiusMax: 5000 });
look(200);
await canvas.whenLevelsMade();
const near = await canvas.readDrawnLevels(); // { textureMesh: [copies at level 0, at level 1, ...] }
look(5000);
await canvas.whenLevelsMade();
const far = await canvas.readDrawnLevels(); // all 10,000, at the last level: their octahedra
```

## 10. Levels of color

What a target's groups (its atoms, a cartoon's residues), or its copies whole by the list's own themes, are colored by
near the camera, up to 4 levels, then its particles' colors by the representation's theme (`colorLevels`,
`target/color-levels.ts`; shaders `site-color`).

- **Measured as layers are** (`lodUnit` `screen`, §1): Å a CSS pixel covers at the vertex or the sphere's center, an
  image by the canvas's scale. Why: a layer and a color given one end change at one distance, whatever the field of view
  and the canvas; an atom's radius in pixels (`siteColor`) is another measure. **By the atom, not the copy**: a target
  of thousands of Å near the camera would lose its atoms' colors in front with its center's. So a layer handing over by
  the copy (`lodFadeBy` `instance`) and a color at the same end change together only about the copy's center.
- **A table a target, not a color a copy**: the groups' colors are alike in all its copies. An entry has a texel a
  level, near to far; its alpha tells the next level's color (0), its particle's own (128: the theme's after all levels)
  or the level's (255), between them a mean's share (`getSiteColorAlpha`). A group's entry is its type: a quantized
  site's own where the spheres are drawn from them (`siteType`, nothing more stored, an entry a type even where no level
  colors it), else two bytes a group (`groupType`: a cell of 20 M sites 41 MB, not 81 MB a level). A structure's entries
  are the sets of colors that occur in it, once each; past 65,535 of them (an entry the mean's), colors a little apart
  are one.
- **One storage for all targets of a list**: packs, structures, shapes' meshes and beads of no element alike, those with
  no color by group an entry of the next level's. Why: `dSiteColor` and the count of levels are defines; a merged object
  is of one set of them, and a page store draws a type by few objects (`MaxStoreTypeObjects`), the others' targets would
  read a table that is not theirs.
- **A carbon by element is the next level's, its particle's own or its element's** (`carbonColor`). The next level's
  keeps the color it had farther off, no shift of hue; its own where the next is a color a residue, which mingles with
  the elements'.
- **Overpaint stays over them**: a particle's is whole or none, so the color it is pre-mixed with (the particle's, not
  the level's) is never seen.
- **Any theme by group of a structure**: its own defaults, asked an element at a time; secondary structure computed for
  the target first (`attachColorLevels`). A pack has elements for its spheres and surfaces, and secondary structure (its
  trace's points', its sites' `kinds`) and residues' names for all of them (residue name, hydrophobicity), in the
  themes' colors of a structure's, a kind of the trace's a color; a residue not known has none, nor one without a
  hydrophobicity (a lipid, a nucleotide), which that theme colors as 0: it is colored as by the next level. A pack's
  spheres share one table (by its types), made once.
- **A level a target or kind has nothing for is the next one**, not a gap: elements in a pack's cartoon, a sequence id
  in a pack. A blob surface has none by group: its group is one atom of many. A representation's theme with a palette is
  of indices: not mixed, no levels.
- **A far octahedron takes its groups' mean** at each level (a table's first entry, `MeanSiteColorEntry`; its alpha the
  share of the groups the level colors), a surface's made on the GPU and a cartoon's: it is of no atom. Why: by its
  particle's color a copy changed color with its shape, scattered over the change of the shape, in place of about the
  level's end. Of all atoms, not those at the surface. One made on the CPU takes its first group's color.
- **A list's layers are given them once** (`colorLevels` of `setParticleLayers`' spec, always by size on screen, a
  layer's own in their place). `VisualBands.colorShares` mirrors the shaders' mix; `getParticleLayerColors` tells a
  layer's colors at a size, by the targets over the share of their groups each level has a color for
  (`getColorLevelParts`, of a sample of a large target's), and `getParticleLayerColorJumps` the hand-overs that change
  the color with the layer, anywhere in their overlap. Why told, not refused: a cartoon by its secondary structure wants
  it.
- **A level by the list** (entity, compartment, hierarchy, index, attribute: `target/list-levels.ts`) is its theme's, by
  its defaults, made of the list the representation's theme is of (`setColorThemeList`). It colors every kind of visual,
  volumes and shapes drawn as meshes or spheres too (not lines, points and text), so no hand-over of layers changes it,
  and is **measured at the copy's center**: a copy is one color, mixed as a whole. One the list tells nothing of is left
  out.
- **Memory only for the levels given**: a color a target (`tTargetColor`, by the segment) where every target of the list
  has one (`ColorTheme.targetColor`; of a flat list its runs of one color, `isTargetColorConstant`), else a color a copy
  (`tCopyColor`, 4 bytes a copy and level: 126 MB on the yeast cell's 31.5 M; on the store by store index). Decided for
  the whole list: the counts are defines. The levels by copy lie in one layer, within the device's largest storage
  binding (the adapter's is asked for). Both a texel without such levels, and again once they are off; without levels by
  group no table of those either. `uSiteColorSources` tells each level's place; with none by the list the shaders are
  those of the levels by group alone.
- **In place of `siteColor`** where any is given: two measures would mix.

## 11. Levels within a ray: direct volumes

A direct volume has no levels to switch between: its rays read, at each step, the mip level of the cells a pixel covers
there (`gl/renderable/direct-volume-levels.ts`, the shaders `direct-volume` and `volume-levels`).

- **The level goes by the depth of the sample**: as many cells across as a pixel covers, blended with the next; a step
  is as long as its cells, its opacity that of as many. The grid blends into its first level from 1.5 cells a pixel to
  2: not from 1, where the grid's picture is as good and reading both takes up to half as long again. Why: nothing
  changes at once as a view zooms, and a volume near and far at once has each part at its own level.
- **By the pixels of the picture, not those marched** (`volumeResolutionScale`): `lodTolerance` is the cells' size in
  pixels at most, 1 by default. Why: at half the resolution the picture is scaled up again, and the detail is judged
  there.
- **Not past a thin volume**: a step is at most a quarter of the ray's way through the box (`MinSamples`), its level as
  before. Why: one of sixteen cells hits or misses four by its jitter, which drew a slab as noise.
- **A level holds averaged opacity**, not averaged values: values averaged first lose 45 to 48 % of it in maps of
  crystals at the first level. So the levels are made again for another transfer function or grid: a pass a slice of the
  first and the mips of it, 3 ms (WebGL2) and 5 (WebGPU) for 256³ cells.
- **The first level halves evenly to the last** (`getDirectVolumeLevelDim`): a texel for up to two cells an axis, as
  many as are a multiple of the halvings, each weighing its part of the cells. Why: a mip of an odd size skips a slice,
  and a membrane in 300³ cells was gone four levels on.
- **Colored by value, the colors are averaged too**, by their opacity (`tLevelColorsTex`, a second target of the same
  pass; made again with the palette; in linear light where samples are blended in it). Why: the color of the mean value
  is that of what is hidden beside what shows, by up to a fifth of the palette, and between two peaks one that nothing
  has. It is as large again: 2.3 bytes a cell of the grid in all, and 0 to 1 ms more to make for 256³.
- **It is read between the cells** (0.21 of a cell to either side along each axis), as a ray reads it: noise at the
  cells themselves is stronger than in between, and a transfer function of the high values alone made a tomogram 74 %
  too opaque.
- **Beside it the value, the opacity of what is lit and the slope of the values** (`rgba` half floats, an eighth of the
  cells and its mips: 1.1 bytes a cell of the grid). The value gives the gradient; samples of under 0.01 opacity are not
  lit near, so as much of a level is not; and where the values are steeper than the level's own gradient, it has lost
  detail, whose normals point to all sides: that part (what `shownDetail` leaves) has the same light from any side, a
  quarter of it (`MeanCosine`), the mean of an environment and no highlight. Why not by a mean normal: one toward the
  camera was a third as bright by a light from the side.
- **A thin shell of full opacity gets fainter** (a tenth of the ribosome by a narrow peak): averaged opacity spreads it
  over its neighbors. Averaging what it absorbs instead would keep a shell and make noise too opaque, where maps are 0
  to 6 % above already.
- **The coarsest level has 16 cells across** (`MinLevelCells`): of fewer a volume is a blur, 28 % too opaque.
- **Empty bricks are skipped still**: the bricks next to a visible one are marked too (128 of 255), as the cells of the
  first levels reach into them; past the second level none is skipped.
- **Drawing by levels is a program of its own** (`dLevels`), picked as a view is drawn (`Renderable.viewLevels`), where
  a pixel covers a cell and a half at the volume's far side. Why: one loop for both made the views that read no level a
  fifth to a third slower, two loops in one program two to three times as long to compile for every volume. Till it is
  compiled and the levels are made, in the background, the grid itself is drawn: the program is asked for as a job
  (`collectCompiles`, `selectCompiled`), as WebGL holds the frames for any made for one. It is no part of a signature
  (`precompile.ts`): most views never need it.
- **`composite` and `additive` alone**, of a grid in a 3d texture: the brightest sample of a ray (`maximum`,
  `attenuated`) is not that of a mean. Picks and marking read the grid. Without 3d textures or half-float targets there
  are no levels.
- **On WebGL the levels' program reads every texture at an explicit level**: a read by derivatives in a branch is always
  made there, which took twice as long.

**A large one is drawn from its first frame by a placeholder** (`repr/volume/direct-volume.ts`): a grid of about 64³ of
its cells (more of one thinner than it is coarsened) in the same box, by the same shader, without bricks or levels. The
grid's texture is filled and its bricks read in the background, a few milliseconds at a time, and drawn in its place
once all is there; an image waits for it (`pending`). Not its smallest level: that one is made on the GPU from the grid,
which is not there yet. A grid of up to 2^20 cells is filled at once, as is one already drawn another way: what was
there stays till then. Why: reading the bricks and filling the texture is about 10 ms a million cells, before which
nothing was drawn.

## 12. An isosurface alone

- **No levels by default** (`lodTolerance` 0). Why: a level saves nothing a large desktop GPU shows (4v5a's map, 13.2 M
  points: 0.6 ms far away on WebGPU and 1.0 on WebGL2, with levels and without), and its light is smoother than that of
  the full surface. It is there for weaker GPUs, which are not measured.
- **With it, the levels of a volume target's surface** (the same coarser grids, each with the iso value at which its
  surface covers as much; `repr/volume/levels.ts`), each from where half its cell is `lodTolerance` pixels; no
  octahedron (nothing to stand in for: one surface is made at once, not as a view nears). On maps a level covers within
  2.1 % of the averaged picture of the full surface; of a tomogram's noise the second level covers 21 % more, the full
  surface drawn as small 7.
- **A level is a visual and a render object of its own** (a key of `VolumeRepresentation`), drawn in the range its
  geometry has (`lodLevels` with `ranges`), not ranges of one mesh. Why: the finest is the surface as without levels,
  made by the same path on either backend and not again as they are turned on, and the coarser ones are made by compute
  kernels where there are any (WebGPU), else on the CPU (WebGL2, where the finest still is made on the GPU).
- **The ranges are written together**, once every level is made (`relate`), and a level made again keeps its range till
  then. Why: a level with another's range for a frame is a hole, or two surfaces at once.
- **All have the finest's bounding sphere**: it tells the level (§1), and two spheres would leave a distance drawn by
  neither. A new one is every object's before the first surface by it is made (`prepare`), not each level's as its own
  is: made one after another, they left such a distance for as long as the update took.
- **A count read back tells the representation** (`whenComplete`), a surface made on the GPU having its own later; while
  an update runs its end tells. Why: a cull does not draw by values newer than the object's render item, so till the
  next update every level was drawn at every distance. Not by an update of the one object before a frame: in the middle
  of the representation's update that gave it a program not compiled yet, and the surface was gone till it was.
- **Till the item is updated, an object of ranges of up to 64 copies, or of any number without an instance grid, draws
  them all by its own counts** (`keepUntilUpdate`): the vertex stage tells the level. Why: the last lists lack the level
  a view reaches meanwhile. Of more copies the last lists are kept, and a level reached within an update is missing till
  its end: every level of 100,000 copies would be billions of triangles.
- **The instance grid follows the surface made last**, also where the placements are as they were. Why: the grid's
  bounds tell the level and the cull, and an iso value lowered left those of the small surface: none drawn at some
  distances.
- **Every level is picked and marked by instance or by cell as the finest is** (`getKeyProps`), not each by its own
  count of cells.
- **A level covers a line at least where anything is enclosed**, and has no surface where nothing is. Why: a point of a
  large grid meets none of the lines counted, and a constant volume's rounded means are on either side of its value.
- **In perspective a level starts up to a third farther out than the tolerance says**: its distance is scaled by how far
  apart the placements are drawn (`getLevelSpread`), as every object's.
- **Marks set before levels are turned on are not on the coarser ones** till marked again; an iso value changed clears
  them all, with levels or without.
- **A level picks and is colored by the volume's cell nearest to its own, and is marked where a marked cell's nearest
  is** (`getVolumeLevelCell`, `applyToVolumeLevel`): a cell picked far away is the volume's, marked at every level.
- **Colored by position, a level has the color of the finest surface beside it** (`getDrawnTheme`,
  `createVolumeSurfaceFinder`: along the normal to the iso value, up to a cell of the level away). Why: by the volume's
  own value the finest is of one color all over, and a level, a little beside it, was of the values there: a ribosome
  turned from white to red as it got small.
- **The wireframe has no levels**: the finest's lines at any distance. Why: lines have no ranges of their own, so each
  level would be an object by distance with lines from its own grid, for the same picture: where a level starts at one
  pixel its cells are two pixels across, and lines three wide.
