# Levels of color: a copy colored by the same value its visuals hand over by

A draft for GATE 0, revised after an independent review. What it says of the code is read, not run; its counts are the
packs' headers'; its one measured cost is under Probe.

## Intent

An app shows a copy by atoms near, as a cartoon farther, as a surface far; colors it by element, then by residue or by
what a copy is of, then by the list's theme; and sets both on one scale: a color change put at a hand-over stays at it on any canvas,
field of view, zoom and projection. The author: "we need to be able to control visual and color changes with the same
metric".

## What there is

- **Layers** hand over in Å from the camera plane (`lod`, `uLodRange`, `VisualBands`), a value a copy (its target's
  boundary sphere's center) or a fragment (`lodFadeBy`).
- **Detail levels** (`LodLevelsValue.pixelSize`) are kept in Å a CSS pixel covers, made distances per view (`LodView`).
- **Element colors** (`SiteColorParams`) blend in by an atom's radius in pixels, an atom at a time, in spacefill alone.
- **The list's color** is a texel a copy, or one a target where the theme gives that (`targetColor`).

## Decision

### 1. The metric: the Å a CSS pixel covers

`m = a · d`: `d` the distance from the camera plane layers use now, `a` the view's scale (`2 tan(fov / 2)` over the
canvas's height in CSS pixels). It is the size on screen the plan recommends, the other way up. Why this way up: it
grows with distance, so near to far stays small to large as `lod` does; it is linear in `d`, so a band keeps its shape;
it is the unit detail levels have.

**An orthographic view has the `a` of the perspective one it corresponds to**: the camera keeps its position and field
of view, and its zoom is its distance to the target, so `m` is the true size at the target's depth, less in front, more
behind. A toggle of the projection changes no layer and no color; zoom moves a hand-over through the scene's depth, and
only the copies in its band are drawn twice. The author: "Would a camera distance based metric be useful for ortho to
distinguish between fore and back ground?". The price: a copy behind is as large on screen and shows a simpler visual.

**Detail levels stay by the true size on screen** in an orthographic view: by the perspective's, a copy ten times the
target's distance would be off by ten times the tolerance, and a far octahedron be some 60 pixels large. To be tried in
the testbed beside it; the author looks and times in the browser.

**The scale is an input of a view**, not taken from the camera drawn:

- the canvas: from its camera;
- an image: the canvas's own scale (its projection with the frame's height over `pixelScale`, 1 where the canvas has no
  height), in its priming camera too; detail levels stay by its own pixels. Why: an image four times as high would show
  atoms where the canvas shows a cartoon;
- a ray's pick (`RayHelper`): its caller's. Why: its camera is orthographic and a few pixels wide, one `m` for all
  copies and unrelated to the view, so it would pick a layer that is not shown;
- frozen with `freezeLevels`.

**A band's overlap is a share of its boundary.** Why: boundaries lie decades apart (0.05 and 2 Å a pixel). The width at
each end follows from the end and the share, so `lod` stays three numbers. What assumes one overlap for both ends takes
two: `VisualBands` (`handOver`, `draws`, `check`, its steps relative too), the shaders (`uLodRange`'s fourth value is
free), `getOccluderRange`.

**Ranges are made distances where they are read**, never written back into `uLod`. Why: `uLod` is in the merge key and
in the draw table's rows, so each resize or zoom step would merge again. The unit joins the key.

### 2. The levels: themes, by what they color

| Level | Data | Kinds |
|---|---|---|
| by group (element, residue name, secondary structure) | a table a target, alike in all its copies | those whose groups have the part |
| by target (entity, function) | a texel a target | every kind |
| by copy (compartment, index) | a texel a copy | every kind; one at most beside the last |
| the list's theme | as now | every kind, always the last |

The author: "We also need to add support for per residue which is like per atom a per group granularity". So element is
no kind of its own: a level by group is any theme of group granularity, asked once for a target's groups.

What a target can answer decides which themes it has:

| Target | Element | Residue |
|---|---|---|
| structure | every group theme there is | every group theme there is: residue name, sequence, secondary structure |
| pack, spheres and surfaces | yes, a site's type | **not in the pack**: sites have an element, a radius and a chain |
| pack, cartoon | no | its secondary structure (a trace point is a residue and has its kind); no name |

**Residue names in a pack**: the site's type (uint16, 7 of them used in the yeast cell) becomes radius, element and
residue name, some hundreds. Why: no byte more a site, and spheres and surfaces color by it through the table they
have for elements. A trace point gets a name's byte (2.4 MB on the yeast cell). A pack made before has no names: it is
converted again from its structures. A color by a residue's place in its chain needs an index a site (41 to 81 MB more)
and is left out for packs.

**No chain level.** Why: every target of `yeast_cell_atoms`, `yeast_atoms_3x3x3` and `isg_mature` has one chain, so by
chain is by target there, which a list theme does. A structure's targets have it as any group theme.

**A kind without a level's part draws the next level**: a cartoon by element, a blob surface (a blob's group is one atom
of many), a far octahedron (its group is 0, a real site: it needs a flag). The mirror (§6) names the jumps this makes.

### 3. The change: a mix, by the copy or by the atom

Two levels mix over a band about their boundary by the smoothstep the layers fade by. Where the change is measured:

- **list themes by the copy**, as its layers: at a hand-over a color and a visual are the same share through;
- **levels by group by the atom** (a surface's and a cartoon's by the vertex). Why: a copy's distance is its center's. At a default boundary of
  0.2 Å a pixel the center is some 250 Å off, and the largest targets reach 650 Å, so atoms next to the camera would
  lose their elements. At a hand-over an app can ask for the copy's.

Both on the one scale `m`. A carbon takes the next level's color where asked, as now.

### 4. Where it is computed

In the vertex stage, into the color it writes. It needs: a uniform color made an object's (as spheres' is with elements),
in every kind; the copy's distance without a `lod` band too (`dLodFadeInstance` is off then), in the sphere raster's
resolve also; one or two more tables in the schemas of meshes, tubes and texture meshes, under the limit of 16 textures
a stage. Palette colors are looked up in the fragment stage: no levels with them (no particle theme has one). A level's
table is read only where its share is above 0. Overpaint, markers and the rest come after, unchanged.

### 5. Memory, on the yeast cell (31.5 M copies, 5,639 targets, 20.3 M sites)

| Level | Bytes |
|---|---|
| element, spheres by site type | 158 KB (more by the types residue names add) |
| element or residue name, surfaces | 20 to 41 MB: one or two bytes a site and a table (81 MB as colors) |
| residue name, cartoons | 2.4 MB: a byte a trace point and a table |
| a list theme by target | 23 KB |
| a list theme by copy | 126 MB |

### 6. Where it is set

- **On a representation**: `colorLevels`, a list of `{ coloring, until }` near to far and one `overlap` share; `lod` with
  a unit beside it, Å (the default) or Å a pixel. `lod` in Å stays for every representation.
- **By the layers helper**: `setParticleLayers` takes the levels once and writes each layer its own, as `lod`.
- **A mirror on the CPU** beside `VisualBands`: each layer's and color's share at an `m`, the jumps at a hand-over; from
  Å at a view to `m` and back.

### 7. On the page store and off it, WebGPU and WebGL

One rule for all: the same scale, the same point, the same mix. A theme by copy is a layer more by store index.

## Defaults

With nothing set nothing drawn changes: the element colors of spacefill stay as they are (`siteColor`, by an atom's
radius), and go where `colorLevels` has an element level. The testbed's layers set levels.

## Rejected

- **Å from the camera as the metric**: another field of view or canvas looks different.
- **One size for all copies of an orthographic view**: the whole scene changes at once, or is drawn twice while the zoom
  rests in an overlap.
- **A share of the view's height**: the same picture on any canvas size with no rule for images; but a small panel would
  show atoms of a pixel, and detail levels, by pixels, would drift against the layers.
- **A pixel size of the copy** (its radius on screen): copies of different sizes at one place would hand over apart.
- **Elements by the copy's center everywhere**: large targets lose them close up (§3).
- **A dither between colors**: noise where a mix is smooth.
- **Mixing in the fragment stage**: two colors to carry through every kind.

## Tensions

- A canvas twice as high hands over twice as far out: more copies drawn fine, slower. It is what pixels mean, and what
  detail levels do already.
- Elements by the atom do not change exactly with a layer that hands over by the copy: across a large copy they differ
  by its reach.
- A geometry export writes the last level's colors, as it leaves out the element colors now.
- `slice-12`'s sticks: a stick has an atom at each end, so the element level has to read a group an end.

## Stages proposed

1. **PROBE**: done, below.
2. **METRIC**: the view's scale, `lod`'s unit, overlaps by share, images and rays, the mirror; switches in the
   test action, the author looks and times.
3. **GROUP**: levels by group in spheres, surfaces and cartoons: element, and for structures any group theme; a pack's
   cartoons by secondary structure.
4. **THEMES**: a list theme by target, then one by copy, in every kind.
5. **RESIDUE**: residue names in packs, through the converter.
6. **TESTBED**: the Visual Effect action set by it; images of each hand-over for the author.

## Probe

A trial in the built viewer's vertex stage for surfaces made on the GPU: the scale at the vertex, a branch, a word read
at the target's own place in a large buffer (a byte a site), then a color read by type. Gaussian surface, close up, ms a
finished frame, at one camera; "all" reads for every vertex, "near" within 0.2 Å a pixel (43 % of the pixels changed).

| | none | near | all |
|---|---|---|---|
| `yeast_atoms_3x3x3`, off the store (one run) | 3.0 | 3.1 | 3.1 |
| `yeast_atoms_3x3x3`, on it (one run) | 1.8 | 1.8 | 1.9 |
| `yeast_cell_atoms`, off the store (two runs) | 6.3, 6.3 | | 6.4, 6.4 |
| `yeast_cell_atoms`, on it (two runs) | 3.6, 3.5 | | 3.7, 3.7 |

So 0.1 to 0.2 ms with every vertex reading: the vertex stage can take a level. Not in it: a binding more, a second level,
cartoons, WebGL. Spheres have paid for their element colors all along.

## GATE 0, answered by the author

1. The metric: "Move the metric": layers hand over by Å a pixel, images at the canvas's scale (§1).
2. Orthographic views by the corresponding perspective view for layers and colors, detail by the true size (§1): "Yes but
   at some point I need to evaluate speed and look in the browser myself".
3. Levels by group, by target, one by copy. Residues in packs: "names enough for now. Still have original bcif files"
   (§2).
4. Levels by group by the atom, themes by the copy (§3): "Otherwise ok".
5. The plan's "a color level looks the same in spacefill, cartoon and surfaces" becomes "the same in every kind that has
   its part, and the next level in the others" (§2): "Otherwise ok".

## METRIC, built and measured

Banded on `yeast_atoms_3x3x3`, 1200 x 800, ms a finished frame, a run each (`scripts/frame-times.mjs --unit --ortho`):

| View  | Store | Å, the build before | Å   | Size on screen | Orthographic, detail by true size | Orthographic, detail as perspective |
| ----- | ----- | ------------------- | --- | -------------- | --------------------------------- | ----------------------------------- |
| close | off   | 4.1                 | 4.1 | 4.1            | 5.4                               | 27.3                                |
| close | on    | 3.4                 | 3.4 | 3.5            | 3.7                               | 27.1                                |
| whole | off   | 1.8                 | 1.7 | 1.7            | 1.6                               | 1.8                                 |
| whole | on    | 2.6                 | 2.7 | 2.7            | 2.6                               | 2.6                                 |

- The unit costs nothing measured; by Å the pictures are the build's before (at most 17 pixels differ).
- Orthographic detail as perspective is not the faster way close up, as expected before: copies in front of the target
  are drawn finer than their size on screen needs, and more of them are in view. Inferred from the draws (2,804 against
  612), not profiled. The author, having looked: "ortho by size on screen is good" (and of the switches: "Size on screen is ok"); the trial's option is gone.

Reviewed; each reproduced, then fixed with a test:

- **Nothing drawn after a resize with the camera still**: the draw table's visibility and the draw lists' snapshots were
  kept by the frustum, the same at another height; by the level scales too now.
- **An overlap below 0 by distance** read as a range by size on screen: none now. A share is kept within 0 and 1.
- **A ray off the view's axis picked a layer not drawn**, by either unit, older than the metric: distances were from the
  ray's plane; from the canvas camera's now (`RenderCamera.levelPlane`).

A second review ran by share 0 against the same ranges in Å, 280 copies, through the GPU's culls, the store, stereo, caps
and the clip ghost: no pixel differed. It found:

- **In XR a ray went by the canvas's camera**, which does not follow the head: by the drawn eyes' plane and scale now
  (`setShownLevels`; no device to try, tested by a turned eye).
- `freezeLevels` freezes the canvas, not its images and rays: said in the spec, an option for measurements.
- Older: on the store a pixel pick after a ray's in the same frame finds nothing (the graphics TODO).

## GROUP: built

- As designed, in [the spec](../../../../../packages/graphics/_spec/levels-of-detail.md) §10. Off by default; `siteColor`
  stays the default of spacefill.
- Cost, two levels (element to 0.5 Å a pixel, secondary structure to 2), ms a finished frame, one run each, of one build without
  and with levels, the draw calls the same:

| View | Store | Without | With levels |
| --- | --- | --- | --- |
| `yeast_atoms_3x3x3`, Gaussian surface, close | off | 3.0 | 3.1 |
| same | on | 2.1 | 2.0 |
| `yeast_atoms_3x3x3`, Banded, close | off | 4.1 | 4.3 |
| same | on | 3.5 | 4.0 |
| `yeast_cell_atoms`, Gaussian surface, close | off | 6.4 | 6.5 |
| same | on | 3.6 | 3.7 |

- Reviewed; fixed after it:
  - Lists of several kinds of targets on the store, or of targets with and without elements: one storage for all (two
    bytes a group, 41 MB for the full cell's surfaces; the design's byte was 20 MB and could not hold a structure's
    colors).
  - A surface made on demand waited a turn even with no levels, and missed its batch on the GPU.
  - A store's empty records each held the first target's table.
  - The count of levels stayed when they were removed, so objects did not merge.
- Its finding on overpaint does not hold: a particle's is whole or none (tested).
- Not covered: exports (a store's export has a color a copy, not the levels), the sphere raster and marking with levels.
- Left: a CPU mesh's far octahedron takes its first group's color where a level reaches that far; `siteColor` and levels
  are two measures, one in place of the other.
- The Visual Effect test action sets the levels of all its layers at once, their ends as distances like its hand-overs:
  element to 60 Å, secondary structure to 1,000 (where the cartoon hands over), hydrophobicity to 2,500, then the list's
  theme. Cost on `yeast_cell_atoms`, Banded, one run each: 0.2 to
  0.3 ms a finished frame of 8 to 17, close and whole, on and off the store.

## RESIDUE: built

- As designed: a site's name in its type, a trace point's a value more ([the pack's
  spec](../../../../../packages/model/_spec/formats.md)). The mmCIF reader reads them, so the converter writes them.
- The benchmark packs were named in place of being converted again (their particles, positions and levels byte for byte
  the same): each site matched to its atom in the source by place and element, a trace point to its residue's CA. All
  sites found. Types: 5 to 7 before, 83 to 170 now. Sites without a name: the yeast's 0.02 %, `isg_mature` 0.6 %,
  `MG_1184` 8 %, `hiv1` 84 % (`UNK` in the source).
- Cost on `yeast_cell_atoms`, Banded, the default levels, one run each: 0.2 to 0.4 ms a finished frame, as before names.
- Left: a target's size table is by type, one each (170 entries, not 7), as are its colors where merged; about 4 bytes
  an entry and level a target. Nucleotides and lipids have no hydrophobicity: at 0 on its scale, as in a structure.
- Colors scattered copy by copy about a level's end (seen on `hiv1`): not the mix, but the far octahedra, in their
  particles' color beside surfaces in the level's, each copy changing shape at a distance of its own. They take their
  groups' mean now (a table's first entry). One made on the CPU still has its first group's.
- Reviewed. Fixed: spheres drawn from sites read past their table where no level has a color of their types (an entry a
  type now, always; also with as many types as a site tells). Tests added: the refusal of an older trace, names read by
  range as whole. Left: an mmCIF file written of a list gives all atoms of a chain one sequence id, their names differ.

## LAYERS: built

- §6 as designed: `setParticleLayers` takes the levels once; the mirror is `VisualBands.colorShares`,
  `getParticleLayerColors` and `getParticleLayerColorJumps` beside it. Levels whose mixes reach each other are allowed:
  their shares still sum to one, unlike two layers'.
- The Visual Effect test action goes through it: `hiv1` at three distances, on the store and off it, the same pixels.
- Reviewed. What it told by targets was a yes or no a level: wrong for carbons, a cartoon without a trace (drawn as
  spheres), templates. Now the share of the groups a level colors, checked against the values made. A jump is looked
  for over the whole overlap, not at the boundary alone.

## THEMES: built

- The author, on list themes by target and by copy: "Do both kinds but make sure we only pay memory when we use it".
- A level may be any of the list's themes (entity, compartment, hierarchy, index, attribute), by its defaults, in every
  kind, a blob surface too; any number of the four, not one by copy at most. Measured at the copy's center.
- **By target wherever it can be, decided for the list**: where its theme tells a target's color, else, off the store,
  where the runs of a flat list are of one color a target. The compartment theme tells a target's color too now (where
  the pack stores the target's compartment), so on the store it is by target as the hierarchy is.
- **Memory**: `tTargetColor` a texel a target and level, `tCopyColor` 4 bytes a copy and level; both one texel without
  such levels and again when they are taken off (tested). Without levels by group no table of those.
- The pictures by a level equal those by the theme itself, pixel for pixel: spheres, cartoon, both surfaces, on the
  store and off it; nested and tiled lists on the store; WebGL.
- Cost, Banded, ms a finished frame, medians of three runs, one level over the whole view:

  | Pack, view | Store | No levels | By entity | By index |
  |---|---|---|---|---|
  | `yeast_slab_z600nm`, close | off | 6.4 | 6.6 | 6.6 |
  | | on | 5.4 | 5.4 | 5.6 |
  | `yeast_slab_z600nm`, whole | off | 10.8 | 11.3 | 11.6 |
  | | on | 9.9 | 10.6 | 10.7 |
  | `MG_1184_cellpack_atom_instances`, close | off | 5.1 | 5.2 | 5.3 |
  | | on | 6.5 | 6.7 | 6.7 |
  | `MG_1184_cellpack_atom_instances`, whole | off | 2.7 | 2.8 | 2.8 |
  | | on | 3.1 | 3.2 | 3.1 |

  On the store the runs spread more (close on the slab 5.0 to 6.1). MG close is 1.4 ms slower on the store without
  levels too: not looked into.
- **The full cell on the store could not be timed**: 15 to 63 ms a frame, the build before and this one alike, the
  card's memory at 11.0 of 12 GB, other programs included. Its best run is the 15.6 ms of before.
- **Reviewed**, held and fixed: a nested list moved its templates' entity and compartment ids but not those its targets'
  infos name, so by target its templates' copies took another entity's color on the store (by entity and hierarchy
  before this step too; by compartment since it tells a target's color). Volumes took no levels, now the list's; shapes
  no overlap. The tables by group stayed where only levels by the list were left. A representation without a theme
  shared its list with others. Members kept their levels' places where another list swapped which are by copy.
- Left: shapes of lines, points and text take no levels. The levels' themes take their defaults, no palette of one's
  own. A geometry export is by the theme alone, no levels.

## Carbons, secondary structure of sites, a cartoon's overlap: built

- **A carbon's color**: the next level's, its particle's own (the list's theme) or its element's. The testbed takes the
  particle's own: by hydrophobicity next, each residue's carbons differ and compete with the elements.
- **Secondary structure of sites**: a site's kind is its trace point's, kept in the pack's table of types (more types, no
  byte a site), so spheres and surfaces show it as cartoons do. Not where a target has no trace (lipids; nucleic acids of
  the packs traced by guess).
- **Cartoon levels on demand by default** (`lodOnDemand`), from 5,000 unique polymer residues
  (`MeshLevelsOnDemand.minResidues`); a geometry export holds every visible structure at its finest
  (`Canvas3D.holdFinestLevels`), else a far view's file would be coarse. Surfaces have no such option: always on demand. 3j3q in Chrome, 8 by 16 segments: added in 0.5 s, 2.5 M vertices (at load: 4.6 s, 69 M). At the quality by size (there 1 by 2 segments) the finest is a medium quality's (8 by 12), made up close alone (`refineOnDemand`): one chain near, 2.5 to 3.4 M vertices, 0.2 s. The nucleotides' own visuals keep the size's quality.
- **Structures' cartoons from control points by default** (`tryUseGpu`, the author's; WebGPU). 3j3q at automatic quality
  in Chrome, 1200x800, two runs, tubes and the mesh made on demand: added in 0.37 s and 1.0; whole 1.6–1.8 ms a frame
  and 1.5–1.8, by a chain 1.6–2.1 and 1.9, from inside 0.45 and 1.7–2.0. Tubes take automatic quality as the mesh does
  (finest up close). Whole, the far strips cover more than the mesh's coarsest level: denser, no holes.
- **`lodFade` of cartoons**: their levels overlapped by a constant 0.1, seen as dashed coils in a still view, whose two
  outlines differ by about a pixel. A setting now, as surfaces have. The author: structures by default at tolerance 4, no overlap; targets keep 0.1.
- **A camera reset by a structure surface's finer levels**: made near the view, a few units' bounds counted as new
  content (3j3q, zoomed in by small steps). Marked `partial` now, as a target's are.
- **Reviewed**, held and fixed: an update while an export held the finest left what it made again coarse; a
  representation made as a canvas was attached stayed without its context; flat or flipped faces were lost on tubes; marks
  were lost where a backend switch changed the kind; an export could not be given up while it prepared. A pack's sites
  tell fewer kinds than a structure's theme (every helix one, DNA as RNA), as its cartoon does.
- **A tube folded over itself in a tight turn** (the author's picture): its direction across, blended straight, passed by
  the curve's. Turned along with the curve there (`TubeTightTurn`): the most between two rings of 16 a span, over ten
  structures, 122 to 20 degrees. For every span it moved ordinary helices off the mesh's, so for those alone.
- Left: a representation updated after its canvas is detached keeps coarse levels and tubes (its context kept).
- **Tube and mesh cartoons in parity** (the author; `geometry.md` §5): the mesh turned along with the curve in tight
  turns too, tubes flat shaded and flipped, the inside of a cut tube the interior's color. Images against the mesh:
  clipped 5.8 to 2.9 % of the pixels apart, flat and flipped 2.1.
- **A pack's sites and trace tell the kinds of a structure's theme** (the author): each helix type, turns, bends, DNA
  apart from RNA (`ParticleSiteTrace.Kind`, the four bits a point had), drawn as the same shapes as before
  (`getShapes`). A structure's colors, residue by residue, held by a test. The packs written again.
- **Surfaces missing** (the author's structure of 12,732 copies): each level had its own bounding sphere, a coarser
  one's 2 Å larger, and a copy in between was drawn by neither: 5 of 24 views. One sphere for all levels
  (`levels-of-detail.md` §1).
- **Level spread a renderer setting** (`levelSpread`, 0 to 1): the author's, in place of one a representation.
- A fresh review of the three: a mesh's flat level gone flipped, a tube's strip blended twice, WebGL without flat
  levels; a pick between a new spread and the next frame, the spread out of its range. Fixed.
- **Teeth along flat ribbons** (nucleic strands, sheets) at a tube's coarser grids: a corner's vertex has one side's
  normal alone there, the triangle beside it mixed two. A side ends with a vertex of its own now (`geometry.md` §5), as
  the mesh. MG_1184 by a ribosome 4.6 to 4.7 ms. A fresh review: the first fix, a choice by the triangle in the fragment
  stage, cost 0.3 ms and shaded twisted strips worse; replaced.
- The packs' DNA and RNA have traces too (guessed by their sugars; the same as the files' on 1bna, 1tup, 4v5a).
- **Each hand-over in images** (TESTBED; the action's defaults, `isg_mature`, one camera from 40 to 2,500 Å, on and off the
  store; `MG_1184` on it): no hole or gap seen, colors change with the kinds. The action's setup unchanged: its layers and
  levels go through `setParticleLayers`.
- **A large target's finer surfaces had other atoms' colors on the store**: its levels are in two objects, one an arena, and
  the poses' front has one group offset a member, of one object's. A surface reads its object's (`segmentGroups`).
  Surfaces alone, no level spread, pixels apart on and off the store: 25.5 to 0.07 % at 500 Å, 13.3 to 0.06 at 800.
  With the action's layers 5.2 % are left at 800 Å, 3.5 without the spread (documented as not the same by copy): in the
  cartoon and its blend, not looked into.
- **What differed at 800 Å beyond the spread: the levels, fixed**: the store picked a level by a sphere about the
  particle, off it by the target's bounding sphere. Their centers are apart by 2 to 7 Å in the median target, up to 127
  (`postsynstubby_2`), so a level changed that much farther out. The store picks by the bounding sphere now, turned by
  the copy (`levelSphere`, `particle-store.md` §2; no buffer larger), spheres by its center (found by the review: the
  same spheres placed by another point were up to 1,393 of 40,000 pixels apart, now 3). `isg_mature`, no spread, pixels apart: a cartoon
  alone 1.8 to 0.02 % at 800 Å; the action's layers 3.2 to 1.8 % at 500 and 3.5 to 2.8 % at 800.
- **Surfaces seen from behind through the blend, fixed**: `doubleSided` is a quality setting, by a target's own quality;
  an object drew all its targets by the first's. The merge key and a store's object key hold it now, so targets of two
  qualities are two objects. The action's layers, pixels apart: 1.8 to 0.12 % at 500 Å, 2.8 to 0.10 at 800. A list with
  templates draws one object still, by its first target's.
- **Holes in a cartoon drawn alone, fixed**: the occluder grid is of all atoms' densities, and culled what is seen
  through a cartoon's gaps (3.5 % of pixels off the store at 800 Å; none after, against no occlusion culling). A cartoon
  has none now (`isTargetOccluder`). `isg_mature` close up, off the store: Banded as before (21.3 ms), Overlay 25.8 to
  29.2, a cartoon alone 23.5 to 25.3; whole views as before or 0.5 ms faster.
- **The group offset's read costs nothing measurable**: Gaussian surfaces on the store close up, 1.9 ms with and without.
- **The draw count test** (no caps where no copy is cut) compared two single frames; the empty records are drawn until a
  cull's are read back, at no set frame. It takes the least of eight now.

## The last gate

- **Every lane, every WebGPU file, the full visual suite** in installed Chrome, seven profiles. The visual suite found
  what no other test did, two of this slice's defaults:
  - **A small unit's surface empty at its coarsest level** (a grid of 8 Å at a quality set by hand): gone from afar, and
    near till a finer level is made. A unit's level is of a grid it holds now (`getUnitLevelProps`), two fifths of its
    thickness, measured on proteins, DNA, a ligand and ions.
  - **A tube's bounding sphere tighter than the built mesh's**: a camera fitted to a cartoon zoomed otherwise on WebGPU.
    The same sphere now, but for the pieces of long chains.
- The tiling cases of a protein in its surface draw the built cartoon on both backends: tubes differ from it at the edges, some 120 pixels.
- Three files past their size limit split: `culled-schema.ts`, `paged-colors.ts`, the canvas's frame helpers.
- Failing before the slice too: `particles/nested/far` (WebGPU core, 91 pixels), five composition cases of
  `webgl1-minimal` (no `EXT_frag_depth`), and bloom cases in other color spaces, others from run to run. Failing on
  Windows only: five quick tests of paths with `/`.
