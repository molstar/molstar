# Thread FADES: a dither where a change of stage crosses render objects

**Started from**: the author, on sphere levels: "Don't think dither or fading (shrink/grow) for sphere lodlevels is
useful. But dither and fading could be useful for in between render objects even if same kind". **Base**: `5483a467f`.
**Status**: open. **Lane id**: FADES.

## Question

Where a copy's change of stage moves it from one render object to another (same kind or not), can the two objects
blend the change by a dither, driven by the cull's one decision, and does it help? The goal is the mechanism working
and shown useful on a case or two, not the best band or values (the author: "the primary goal is not to find the best
param values but enable the functionallity and show that it can be useful").

## Steps

1. **Survey at the base**: off the store, a mesh level's draw fades over a band by itself (`cull_level_instance_wgsl`:
   an instance in two ranges' lists, `vLevelFade` and `fadeLevel` split the pixels), which is the surfaces' dither.
   In the store (`dCulledPaged`) the cull picks one stage a copy (`pickStage`) and writes it into that stage's region
   alone: every change switches, also where a member's stages are in two objects (spheres near, a mesh or surface far:
   `webgpu-paged-stages`' two-object tests). A copy's frame slot (32 B) has no room for a fade. Proposed: the cull
   writes a copy within a band before its next stage's start into both stages' regions when their rows' objects
   differ, with its fade in a parallel array by entry, read by the vertex stage into `vLevelFade`; band entries off
   the raster for now.
2. **Built, WebGPU, uncommitted**: a stage row carries its band share (8 bits of its flags, from its object's levels'
   `fade`: spheres 0, surfaces their advanced `lodFade`), and its range starts the share earlier. The cull writes a
   copy within a band into both stages' regions (any two stages: across objects, or a surface's own), its fade after
   the room's slots (`-1 - t` the finer's, `1 + t` the coarser's, t quantized to 14 bits, the raster's); the indices buffer is twice
   the room, so the room halves under a device's limit (the draws already cut there). The vertex stage reads it into
   `vLevelFade`; the sphere impostors now test `fadeLevel`; the raster carries it in its chunks' count word and tests
   each pixel. One threshold function (`level_dither_wgsl`) for both: the raster's pixel mapped to the frame's by the
   view's origin, the target's height, the frame rect and the view offset. A fade change alone now remakes a
   surface's levels (it did not reach existing ones). Proof: `webgpu-paged-stages`' band test (both stages, one
   object the coarser's, complement fades; the band across objects and the mesh's own); the reached Dawn files pass.
   Not shown yet: an image of a band across objects (no viewer case draws a member's stages in two objects; ISG's
   surfaces are off the store) nor the raster's exact complement by pixel.
3. **Fade modes, per object** (the author: "Object need to be able to define overlap but no dither (on their side)",
   and "Neither side dithers is not pointless if combined with a fade"): a levels value's `overlap` (where another
   object takes over: the band across two objects the larger of the two, else their `fade`) and `fadeMode` (`dither`
   the default, `none`, `size`). A stage row carries its object's mode (2 bits); the cull writes each side's fade by
   its own: dither ±(1 + t), none 0, size ±(3 + t). Spheres apply size to their radius (impostors, raster, resolve:
   `t` fading in, `1 - t` out); meshes and tubes draw a size side whole. Proof: `webgpu-paged-stages`' mode test
   (spheres size or none beside a dithered mesh, the wider overlap theirs, the same t both sides). No representation
   sets `overlap` or a mode yet: surfaces dither by `lodFade` as before.
4. **Shown in an image**: a page store's Gaussian surfaces made on the GPU (300 copies, a slot view of their tiles),
   tinted by level, `lodFade` 0 against 0.3, two views across the levels' boundaries, settled (the finer levels made on
   demand: a first try compared unmade levels). The band's copies show both levels' tints dithered (blocks of two
   levels 8 without, 70 with); no hole more than without (3 and 8 isolated background pixels); 3 % fewer pixels drawn,
   a band copy partly at its coarser, slightly smaller surface. The test in the surface levels' Dawn file; its images
   by `MOLSTAR_BAND_OUT`. Within one object (a surface's levels, the fragments alone): the raster against the impostors
   by pixel still unshown, no case drawing a sphere band (the spheres' own levels have none, by decision).
5. **An independent review of a band derived from overlapping ranges** (adopt with changes): bands stay explicit,
   two-sided (an overlap nearer and one farther per boundary); off the store the two sides need one distance (each
   draw measures from its own object's sphere: a surface's levels' differ), each level its own bands' edges, not its
   neighbours'. Fixed from it at once: the cull's t in the raster's 14 bits (it rounded to 15); the CPU's predicted
   ranges by the share's 8 bits, as the cull reads it; a band clamped to start past the boundary before it (no
   distance in two bands; `pickStage` tests the next boundary alone). Proof: a quick test of the clamp and the
   rounding (`paged-stages.test.ts`); the reached Dawn files pass.
6. **Where a band's share is taken: `fadeBy`** (the author: "start with fadeBy"; "adding fragment as an option to store
   should not be costly when instance is used"; "size can make sense per vertex group (for spheres)"): `instance` (the
   default, as before), `group`, `fragment`, per object's levels, in two bits of a stage row's flags (the larger of two
   objects'). By part the cull takes a copy's extent (its own stage's band where its nearest point is before the
   boundary, the next's where its farthest is in it) and writes the band, not a share (`levelBandFade`: an exact f32
   integer from 2^23, its end over the spread in 14 bits, its share, its size bit). Spheres take it at their centre
   (impostors, raster, the raster's shading), meshes and tubes per fragment (the vertex's share interpolated, clamped);
   a program carries it only where its object draws such a band (`dLevelBand`). The raster's chunk count in 7 bits,
   its fade code in 25. Target surfaces got an advanced `lodFadeBy`. Proof: a Dawn test of the cull's codes (both
   sides one band, the row's share); the band image test by fragment too (blocks of two levels 8, 70 by copy, 73 by
   fragment; holes 8, 5, 5); the band programs compiled in the particle Dawn files with the define forced. Not shown:
   a copy as large as its band (the test's copies are small: the two images alike); WebGL.
7. **An object's own range as a band, off the store** (the author: "start", on the Automatic Detail preset): its `lod`
   (min, max, overlap in Å) in its own uniform (`uLodRange`), so its levels' draws (`uLod` their own) fade it too,
   where they had dropped it. Fading in after its min it keeps the pixels below its share, fading out before its max
   those at or above it: where one object's max less the overlap is another's min, the same overlap, each pixel is
   drawn by one (both had kept the low ones: holes). By fragment, as before. A level draw's `uLod.z` (a share) now an
   overlap in Å where `lodAt` reads it; none at 0. The preset: ball & stick (-20, 40, 20) to cartoon (20, 150, 20) a
   band; the surface (30, 1e7, 100) fading in over the cartoon whole, which ends after. The same in GLSL. Proof: a test
   of two spacefills meeting, WebGPU and WebGL (native `gl`), without levels and with: 1,148 pixels drawn by one, 1,148
   by both (860 and 288), where the old fade drew 954; 3PQR in the viewer by eye. Not shown: the per-fragment depth
   gap between two representations (the surface's over the cartoon's), the sphere raster with a range (it stays off).
8. **`fadeBy` on a large copy** (the author: "yes", to the image while the lane runs): one crambin copy as a surface
   made on the GPU, a tolerance of 4 (its boundaries near: the copy large at one) and a band of 0.9, at seven distances.
   By the copy its near and far rows split alike (within 0.04); by fragment its far rows are more at the coarser level
   (0.16 to 0.27 apart in four views); holes 1 by copy, 8 by fragment of 26,000 pixels (the coarser surface's
   fragments a little deeper). Proof: a Dawn test in `webgpu-particle-target-levels`; images by `MOLSTAR_BAND_OUT`.

## Handed to lanes

- **OFFSTORE-FADES** (`briefs/offstore-fades.md`): one object's level bands off the store as in it (the band on WebGL,
  fade modes and `fadeBy` on both backends); owns the off-store level chunks and their tests; running.

## Decisions

- **No dither or fade between sphere levels** (the author, above): a smaller stride step or pixel size buys quality and
  less popping in the same currency (more spheres), everywhere and with no mechanism; a geomorph or dither held the
  finer level over a band for pops already small at step 7 (progressive, which did much the same, looked too detailed).
- **Surface levels keep their dither** (the author: "Dither for surface lodlevels is already useful currently").
- **A dither where a change crosses render objects**, same kind or not: neither object can blend alone; the cull
  decides each copy's stage once, so it can give both the same fade.
- **Who sets the band** (the author: "for surface lodLevels it should be a user controllable (advanced) param. for
  in-between renderobjects it should be controlable but if it is a param is up to whoever sets up the ranges"): a
  surface's levels by an advanced param; between objects the member's own share, from the levels that set up its
  ranges (a representation may expose it or not).
- **The raster at once** (the author: "at once to get the shared dither func right"): one threshold function for the
  fragments and the raster, its pixels the frame's.
- **One-sided bands** (the author: "Since we keep bands explicit I don't think two sided bands are worth it"): a band
  lies before its boundary, its share set by whoever sets up the ranges; no overlap farther than the boundary.

## Measures

Frame time on Dawn with the hardware GPU, 1280 by 800, a target as Gaussian surfaces made on the GPU with levels
(tolerance 4), at 0.15, 0.4 and 1.2 times the scene's radius; the band's settings interleaved over three rounds on one
representation, the median of each view's 21 frames, the middle round (a script kept out of the tests):

| Scene | none | 0.1 by copy | 0.1 by fragment | 0.3 by fragment |
| --- | --- | --- | --- | --- |
| ISG grid 2×2×2, off the store (ms) | 19.9, 46.9, 69.8 | 20.6, 47.1, 69.8 | 22.9, 48.3, 69.7 | 22.8, 48.2, 69.7 |
| Mycoplasma, 8 tiles, the store (ms) | 7.6, 7.8, 2.2 | 8.4, 3.9, 4.7 | 8.4, 3.9, 4.7 | 8.3, 3.8, 4.6 |

Off the store the band by copy costs 3 % near and nothing farther; by fragment 15 % near (the program with
`dLevelBand`, every copy at each level its extent reaches), 3 % mid, nothing far. The store's frame time has two modes
(about 4 or 8 ms mid, 2 or 4.6 far) in every setting, none and banded alike, from one round to the next: the band's
cost is under that noise there. Not measured: the commit before FADES (no second checkout), the cull's own time.

The popping metric along the surface scene's path (6² crambin copies 40 Å apart, Gaussian surfaces made on the GPU, in
the page store, `webgpu-ladder`'s path and helper, run with the scene changed by hand): a band of 0 pops 3.0 and 6.7 at
the boundaries' crossings in two runs, a band of 0.1 and of 0.3 nothing (0 at every frame), the surfaces drawn alike
by the tinted images: the plan's "lower at FADES".

## Close

1. **Lanes**: OFFSTORE-FADES merged (`00b94119c`, four rounds).
2. **Tests reached** (the schema and shaders reach every renderable: the whole suite): native GL's medium lane 175
   files and Dawn's 129 (668 tests) pass; the quick lane's 7 failures are not this thread's (Seq*'s stories, the UI and
   struct stylesheets not built, struct's canvas prop table missing `debugLevels` and `freezeLevels`: followups).
3. **The options across their range**: modes and `fadeBy` by every path (store, unmerged, merged on the CPU and the
   cell cull, WebGL); `lodFade` 0, 0.1, 0.3, 0.9; not across every target kind (blob alone).
4. **Measures**: above.
5. **A fresh review** ([its brief](../briefs/review-fades.md)): nothing blocking. Fixed: the store's `dLevelBand` read
   only at an update, so a band by part could be drawn a while by programs without it (now set at the dispatch that
   writes the rows, its render item updated; a sphere drawn whole where a band's code reaches it without the define);
   a band clamped where two stages share a start; where a band is taken written only with a band. Followups: the rest.
6. **Records**: [the brief](../briefs/fades.md), the findings row, the followups, the levels spec's band bullets.
