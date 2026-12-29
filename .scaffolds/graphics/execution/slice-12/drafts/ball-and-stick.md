# Ball & stick targets: sticks beside the balls, one cull

A draft for GATE 0, revised after an independent review. What it says of the code is read, not run; its figures are a scratch script's over the packs and
the example structures.

## Intent

A particle target drawn as its atoms' balls and its bonds' sticks: near as the structure representation draws the same
molecule, far as fewer balls, with no jump where the sticks end. On and off the page store alike. Nothing paid where no
ball & stick is drawn, and sticks made for the targets a view is near alone.

## What there is

- **A target has one geometry a representation** (`createTargetGeometry`, `TargetVisual`, a store's member).
- **The store has several objects over one cull** (`PagedShare`): the cull puts a copy in one region, its member's and
  stage's; an object's record draws a region. A member may be of several objects (`StoreObject.extras`), but a stage's
  row names one, and only that one draws it.
- **Cylinders merge** (`MergedTypes`), but no store draws them, they have no colors by group and no levels.
- **Spheres' levels** follow the size factor by adjusting strides. At a ball's 0.15 that goes from balls 3 pixels
  across to one sphere for some 2,000 atoms, 38 pixels across: right for a size factor near 1, not here.
- **Neither packs nor sites have bonds.** Structure targets have their structure's.

## Decision

### 1. Bonds: found by distance, a target at a time, when its sticks are wanted

`getSitesBonds(sites)` in `@molstar/model`: pairs within the thresholds structures use (`getPairingThreshold`), by a
grid of cells; hydrogens never to each other, elements not known to none. A structure target takes its structure's bonds, those within a unit and
between units.

| Measured | |
|---|---|
| nine example structures against their own bonds | the same, but for bonds the file states (metals, base pairs: not found) and pairs of alternate locations (found) |
| the largest target, 1.7 M atoms | 0.74 s |
| every target of the yeast cell, 20.3 M atoms | 7.4 s, 0.98 bonds an atom |

Why not in the pack: found for the targets near alone, it is milliseconds for most; stored it is 8 bytes a bond of
every target, read or not. A search is in turns, bounded by atoms, so that the largest blocks no frame.

**Chains that clash** (packed models whose chains overlap) get bonds that are none: 0.7 % of the carbons of one pack
have more than four, in packs that say no chains. Left as they are: the atoms do overlap.

### 2. A stick: its two ends, as the pack holds them

Two texels of int16, each a quantized site (position, type): 16 bytes a bond, not a cylinder's 48. An end's type gives
its radius and its color, from the member's tables as a sphere's (`siteType`); the fragment picks its half's color, as
a stick has two. Structure targets, sites not quantized and WebGL1 keep `tCylinder`, its two free floats the other
end's group. The two encodings are two objects: the encoding is in the store's key and the merge key. A stick has no
group of its own: a pick is a copy's.

Radius: the smaller ball's times `sizeAspectRatio` (2/3); its ends within the balls. Defaults, and `sizeFactor` 0.15,
the structure representation's.

### 3. On the store: a companion object, no second cull

An object of cylinders with a role of its own, **`companionOf`** the spheres' object, not one more object of the store's
cull (`SharePart`): it is left out of the stage rows, the poses' front and the regions' shape, and takes its reach, its
records' prediction and its raster flag from its owner. Its records read the owner's regions, the same copies, at the
stage that has sticks (0). As a plain object with a reach it could be named a stage's drawer, or give the raster the
poses' front of sticks.

A copy at that stage is in one of three regions, and the companion draws each:

- **The member's**: a record a member, its sticks' first and count.
- **A class's**, from `AutoItemClass` members on: the member's own region is then not written. A record a class, sized
  by the most bonds of a member of that class; the vertex stage reads its member's first and count (`dItemClasses`).
- **The raster's**: small balls are drawn by compute, as most of this stage's are. A record a member of that region.

Why: the poses, the cull and the slots are paid once, and balls and sticks cannot disagree about a copy.

### 4. Off the store: a second visual of the target

`TargetVisual` holds two render objects, the balls and the sticks; the cells of the copies (transforms, colors, markers)
are shared. Merged objects compose their copies' data each, so there are two culls, and the poses twice, where sticks
are drawn. That is inherent to a path whose objects cull for themselves; it is measured, and a companion there is a
later work's.

A sphere picks its level by its own center here, not by its copy's. So a stick is tested by its midpoint: by the copy's
nearest point a large copy would show grown balls with sticks. Within a bond's length of the boundary the two can
still differ.

### 5. Levels: sticks while balls are seen, then spacefill's

| Level | Drawn | Ball radius | From, Å a pixel (carbon, 3 pixels) |
|---|---|---|---|
| 0 | every ball, every stick | `r · 0.15` | 0 |
| 1, 2, 3 | spacefill's levels, strides 7, 49, 343 | spacefill's | 1.13, 2.17, 4.15 |

- **Spacefill's far levels** (the author's word on the built version: no loose cloud of spheres). Fewer balls grown for
  the same area, by strides 1, 4, 36, 324, do not touch, so they read as loose dots; spacefill's do.
- **Sticks end where `sticksUntil` says** (Å a pixel; the author's call that it be a param), 1.15 by default, about as
  far as spacefill draws every atom, **never thinner than two pixels**
  (`LodLevelsValue.minPixels`, in `uLodOffset`): thickened they hide the balls and join up into the molecule's shape,
  close to the spacefill after them.
- **Until its sticks are made** a target's balls are drawn 1.5 times as large, for the sticks' area (`LodBallsGrowth`).
- **Four levels**: the sphere raster takes no more (`MaxSphereRasterLevels`). So with an end before 1.13 every atom at
  spacefill's size takes the place of level 1, to 2.17: finer than spacefill there, some 4 ms a frame in a far view.
- **`sticksUntil` at most 2**: at 3 a frame of `isg_mature` took 96 to 164 ms.
- **`lodPixelSize` 0**: no levels, sticks at every distance, as spacefill draws every atom.
- **Mesh balls** (no impostors): balls and sticks as meshes, no levels.
- **Sticks are culled on the GPU at any count** (`representation-sticks.ts`). A target of few copies has no grid, so the
  CPU's cull draws it whole and the vertex stage drops each stick: 32 ms a frame with every stick past its end. WebGL
  still does so.

**Cost**, off the store, `isg_mature`, WebGPU in Chrome, 1200x1000, ms a frame, by where balls and sticks give way to
solid spheres (0.25 and 0.5 a trial with a level of every atom at spacefill's size after them):

| Camera, Å a pixel | Spacefill | to 0.25 | to 0.5 | to 1.13 (built) |
|---|---|---|---|---|
| 0.12 | 6.3 | 5.9 | 8.9 | 16.4 |
| 0.6 | 6.3 | 5.4 | 6.7 | 21.3 |

**On and off the store**, sticks to 1.15, the same camera and build, ms a frame:

| Pack | Å a pixel | Off | On |
|---|---|---|---|
| `isg_mature` | 0.12 / 0.6 / 1.5 | 16.9 / 21.8 / 7.8 | 14.0 / 16.7 / 3.3 |
| `MG_1184` | 0.12 / 0.6 / 1.5 | 18.4 / 19.1 / 3.7 | 14.5 / 13.7 / 3.0 |
| `yeast_atoms_3x3x3` | 0.12 / 0.6 | 10.7 / 9.2 | 8.2 / 7.9 |

Pictures: up to 0.1 % of the pixels clearly other in the first two but for `MG_1184` at 1.5 (0.8 %, spacefill's the same
there), 0.5 to 1.2 % in the yeast: copies at the sticks' end, changed whole on the store. Draws of `MG_1184` on the store
1,130 to 1,430, spacefill's 265: a draw a member for sticks of balls the raster draws.

What is left is what is seen: through the gaps all copies up to the end are drawn. An earlier end costs less.

### 6. Sticks are made where a view wants them

On the store the cull's records tell which members have copies at level 0 (`paged.wants`), read of the raster's blocks
too: these hold most small balls. Off it the nearest copies tell. Let go by the budget finer surfaces have
(`lodMemory`).

Until its sticks are made a member draws **level 0 with its balls grown by `g`**, then at their own size with the sticks.
Why not level 1 meanwhile: its copies would be counted there, and level 0 never told as wanted. Members made in one
turn change together: a member's changed scale writes the stage rows again.

### 7. What a stick answers

Picking and marking are a copy's, as every target's; clipping, layers, opacity and interior as spacefill's. Export
writes the finest: balls and sticks. Hand-overs to other layers (`VisualBands`) are the representation's range, which
both objects have.

## Cases of their own

- **Beads** (a target without elements): no bonds, balls alone at spacefill's size, since a bead is its whole residue.
  The size factor is one value an object, so the ratio goes into the target's own sizes.
- **Coarse reads** (every n-th site, `siteStride`): no sticks, as neighbors are missing; balls grown by `g`.
- **Lists with templates**: the store draws these as spheres alone, so they get balls grown by `g` there and sticks
  where the list is drawn flattened. A companion for them is a later item, picked at a gate.

## Configuration

| Item | Default | Alternatives |
|---|---|---|
| `type` | — | `ball-and-stick` beside spacefill, surfaces, cartoon |
| `sizeFactor` | 0.15 for this type | one param shared with spacefill, its default by type |
| `sizeAspectRatio` | 2/3 | — |
| where sticks end | `lodPixelSize` | — |

## Rejected alternatives

- **One geometry of balls and sticks** (a program drawing both items): one object and one cull on every path, but the
  spheres' raster, classes and coarse levels written again, in three shading languages.
- **Sticks a member of the store of their own**: a second region of the same copies, two decisions a copy.
- **A level of all balls, grown, without sticks**: a fifth level, which turns the sphere raster off.
- **Bonds in the pack**: 8 bytes a bond of every target, a fifth to four fifths of a pack more. Its gain is accuracy
  (metals, alternate locations, overlapping atoms: the converter reads the source), not time: an optional field a pack
  may have later, used where present (the author agreed to bonds found on demand).
- **A template by residue** (bonds by atom name): sites have no atom names, and lie in an order made for levels.
- **Bonds found on the GPU**: WebGL has no compute, so the CPU's search stays needed; about 0.36 µs an atom there, once
  a target.

## Probe, before Stage 1 (done)

1. **The companion's cost**, thrown away: sticks drawn from the balls' regions, on a cell of more than 500 targets
   (classes, the raster on) and on `isg_mature` (a hundred, no classes), close up, against spacefill.
2. **The levels' look**: a protein and a cell just before and after each boundary, for both rows of strides.

**What it found** (thrown away, with copies hidden by their atoms' densities, which left holes and is off now: the
figures are too low, §5's hold; sticks as an object with a cull of its own, 48 bytes a stick, made for every target at
once: so its cost is above the companion's). Milliseconds a frame, WebGPU in Chrome, 1200x1000, one run a cell of the
table (three stretches of 80 frames, the median), levels 1, 4, 36, 343; every frame asked was drawn:

| Pack | Å a pixel | Store | Spacefill | Balls alone | Sticks to 0.17 | Sticks to 0.34 |
|---|---|---|---|---|---|---|
| `isg_mature` | 0.05 | off / on | 5.5 / 4.6 | 2.5 / 2.5 | 3.0 / 3.4 | 4.2 / 4.6 |
| | 0.15 | off / on | 5.9 / 4.7 | 2.4 / 2.4 | 2.9 / 3.1 | 3.7 / 4.0 |
| | 0.3 | off / on | 5.5 / 4.4 | 2.2 / 2.3 | 2.5 / 2.7 | 3.0 / 3.4 |
| `MG_1184` | 0.05 | off / on | 5.1 / 4.4 | 2.3 / 2.2 | 2.8 / 2.8 | 3.2 / 3.3 |
| | 0.15 | off / on | 4.4 / 3.8 | 2.3 / 2.2 | 2.6 / 2.6 | 3.3 / 3.3 |
| | 0.3 | off / on | 4.3 / 3.7 | 2.3 / 2.2 | 2.4 / 2.5 | 2.8 / 2.8 |

- **Cost** seemed no obstacle, by those too low figures. In `MG_1184` sticks without classes add some
  1,600 draws: classes are for the draws' number, not yet for time.
- **The look** seemed to favor 1, 4, 36, 343 and sticks to 0.34: overturned by the author's look at it built (§5).
- **Sticks and balls apart on the store** just before the boundary: a copy's balls coarser already, its sticks drawn. The
  companion (one level a copy) is what mends it.
- **Balls hide less than their atoms' densities**: off the store copies behind were culled, holes, as with a cartoon.
  Ball & stick is no occluder (`isTargetOccluder`).

- **Background through the balls**, once 1,000 to 1,900 pixels of `MG_1184` on the store: of the loose far levels, gone
  with them. 565 of 3,216 targets of `yeast_atoms_3x3x3` hold an atom a residue, no bonds: small balls alone, a cloud of
  specks. Spacefill's balls now (`LodBare` `whole`). A target of some bonds has its unbonded atoms as small balls still
  (4 there with less than one bond in two atoms).
- **What blocks as sticks are made** (all in view let go and made again, at the 1.7 M atom target of
  `yeast_atoms_3x3x3`): the bond search 750 ms in turns of 15, no long task; then its cylinders, sizes and colors in one
  piece, 175 ms (a frame gap of 230). 1.7 to 1.9 s till all are made. `MG_1184` (163,000 atoms at most): no long task.
  - Where it goes (a profile of all in view): the cylinders' loop 154 to 164 ms (two positions and two radii read a bond by
    calls), the element colors an atom 57 to 63, the sizes an atom 35. The last two were the balls' again, theirs a table
    by type.
  - Now: sizes and colors by type as the balls' (a stick tells its two ends' types in a float unused before), 8 bytes an
    atom less; the cylinders read straight from the pack's arrays, all in view in 64 ms where 160, in turns of 15. No long
    task on either path, the longest frame gap 54 to 74 ms where 208, made in 1.5 s where 1.75. Pictures the same to the pixel.
  - Left, larger: a cylinder as two atoms, its places read from the balls' data in the shader (8 bytes a bond, not 48; no
    loop, a sixth of the upload), all three backends' shaders.
  - Left, larger too: the bonds in the pack after all, not at 8 bytes. A pack's sites lie in Morton order, so bonded atoms
    are near each other in it: 88 % of the bonds within 128 places, 3 % or less past 2,048 (four packs). Per atom two bits
    of how many bonds go up, per bond the partner's offset (places further along) as a varint: 1.35 bytes a bond, 7 to 13 % of a pack (`isg_mature` 1.5 of
    18.7 MB, `MG_1184` 4.8 of 68.8, `yeast_atoms_3x3x3` 17.5 of 131), two thirds of that deflated. No search then, and the
    bonds the source's (metals, alternate locations). Proposed, not decided; packs without them searched as now.
  - Unpacked on the GPU, as a list's poses are (`culled-poses.ts`: the stored values uploaded, a kernel expands them);
    WebGPU alone (the author's word), WebGL keeps the cylinders made on the CPU. The home is there: a data array with a
    writer (`DataArray.gpu`), run again where its page moves, for a member's part of merged data too, and read back for
    the export alone (`readGpuDataArrays`). So no bond nor cylinder stays on the CPU but the pack's own bytes.
    - A varint is read from its start, so the pack has a start a block of 64 atoms (its first bond, its first byte: 8
      bytes, 0.13 an atom): a thread a block, no prefix sum. A count of 3 says "3 or more", the rest a varint before the
      atom's offsets.
    - The kernel writes two atoms a bond (8 bytes), the vertex stage reads their sites; or whole cylinders (48), the
      shader as it is. The first needs the balls' sites beside the sticks (`tSite`, 8 bytes an atom where copied).
    - A writer's array on the CPU is shared zeros as long as the longest: not made for these.
    - Nothing else reads a pack's bonds on the CPU: picks and marks are a copy's, bounds and the cull the atoms'.
    - Built so, with two atoms a bond and a copy of the sites. The bonds by distance as the search finds them, not the
      source's. `site.bonds`, MB: `isg_mature` 1.7, `MG_1184` 5.3, `yeast_atoms_3x3x3` 19.3 (1.47 to 1.50 bytes a bond).
    - Sticks in view made next to yeast's largest molecule: 1.58 to 0.63 s off the store, 1.50 to 0.79 s on it.
    - A frame, ms, before and after: `isg_mature` close 17.3/18.1 off, 14.5/14.9 on; 0.6 A a pixel 21.6/22.6 off,
      16.9/17.3 on; yeast 13.3/14.0 and 13.0/13.8 off, 8.3/8.4 and 8.0/8.2 on. The pictures the same but for edge pixels.
  - A worker for the search and the cylinders: the 0.8 s off the page's thread, but no package ships one yet (a bundle's
    URL, content policies, a way without it).

## Tensions

- **How long sticks last**: to 1.13 Å a pixel about three times spacefill's time in a dense pack, to 0.5 about one and a
  half (§5).
- **Off the store the cost is higher** where sticks are drawn; if the measured gap is large, the companion there comes
  into this work.

## In the specs

| Decision | Where |
|---|---|
| bonds of sites | `model/_spec` |
| a companion object over an object's regions | particle-store › 2 |
| sticks to the end of the finest level, at least two pixels wide; spacefill's levels after | levels-of-detail |

## What a frame of sticks costs

`isg_mature` close, off the store, 18.1 ms (17.3 before the packed bonds); trials of the built viewer, sticks sent off
screen after the vertex stage, or their reads left out:

- Without sticks 5.1. Their vertices and triangles alone, a point given back at once: 5.1. The rest of the vertex stage: 4. Their
  pixels 3.2 (7.6 at 0.6 Å a pixel).
- The packed bonds' 0.8 to 1.0: the thinner of the two sizes read about 0.5, the two sites the rest. A kernel that has the sites
  too could start each stick at its thinner atom: one size read.
- A cylinder out of view left out early in the vertex stage: 0.5.
- **The box is twice the cylinder's length** (`mapping.x * dir` from the middle): at its length 1.1 less.
- **A quad in place of the box** (4 vertices and 2 triangles, not 6 and 4; facing the camera, before the cylinder, as
  wide and long as it is seen; the ray finds the cylinder as before), ms before and after:

  | Pack | Off, 0.12 Å a pixel | Off, 0.6 | On, 0.12 | On, 0.6 |
  |---|---|---|---|---|
  | `isg_mature` | 18.1, 12.9 | 22.5, 15.7 | 14.6, 10.4 | 16.3, 11.5 |
  | `yeast_atoms_3x3x3` | 13.9, 10.4 | 13.7, 10.3 | 11.2, 8.4 | 10.3, 7.9 |
  | `MG_1184` | 19.1, 13.5 | 19.7, 13.8 | 15.2, 10.7 | 14.3, 10.1 |

  The lookups cost 0.4 then. 1 % of the pixels another by more than 8 of 255, as many brighter as darker, no gaps seen: a
  ray from elsewhere.

**Built** (`geometry.md` §6), ms before and after, and against the box in new cases (`renderer/cylinder-near`,
`renderer/cylinder-colors`): within the grid of cylinders, one around the camera, cut by the near plane and clip objects,
solid and open, seen end on, orthographic, on all three backends: 2 pixels another at most, but for cylinders end on in an
orthographic view, which the box never drew.

| Pack | Off, 0.12 Å a pixel | Off, 0.6 | On, 0.12 | On, 0.6 |
|---|---|---|---|---|
| `isg_mature` | 18.1, 13.2 | 22.6, 16.1 | 14.9, 10.8 | 17.2, 12.3 |
| `yeast_atoms_3x3x3` | 14.0, 10.7 | 13.7, 10.6 | 11.5, 8.5 | 10.2, 8.0 |
| `MG_1184` | 19.2, 13.9 | 19.8, 14.1 | 15.2, 10.8 | 14.2, 10.2 |

Off the store cylinders of 500 targets on are drawn by class too now, as balls and tubes. Left: the thinner atom's
size read (0.2 ms), an ordinary structure's cylinders not timed.

## The testbed on more packs

The default action, pictures from 40 to 3,000 Å, both paths alike: `MG_1184` and `yeast_atoms_3x3x3` on and off the
store, the slab and the yeast cell on it, `MG_1184` orthographic too. No holes, no missing sticks, no gap at the switch
at 300 Å.

- **Fixed**: a residue without a hydrophobicity took the scale's 0 (beige), so `MG_1184`'s membrane went blue, olive,
  blue with distance. It is the next level's now, its particle's own; a modified amino acid (MSE) keeps the scale's 0.
- **Kept, the author's choice**: a target without a trace (a lipid) is spheres as a cartoon, so a membrane goes from
  sticks to solid spheres at 300 Å; they read better as a membrane from further away.
- ms a finished frame, close and whole, the default colors, one run, off / on the store: `MG_1184` 7.4 / 8.2 and 3.0 /
  3.2; `yeast_atoms_3x3x3` 4.2 / 3.7 and 2.3 / 3.4; on it only, the slab 4.9 and 11.1, the yeast cell 9.5 and 16.8.

## What blocked in the full yeast cell

Off the store (`auto`), 31 M copies, six places inside it one after another; ms the page was blocked at each, a free GPU:

| | 1 | 2 | 3 | 4 | 5 | 6 | longest |
|---|---|---|---|---|---|---|---|
| Before | 4157 | 185 | 2167 | 3173 | 446 | 262 | 2644 |
| Now | 377 | 52 | 249 | 173 | 61 | 57 | 116 |

- **Each turn of sticks merged all of a chunk's copies again** (3.4 M in one): chunks by copies too
  (`createSticksChunks`).
- **The first close view searched every copy on the CPU** for the balls that want sticks: told by the GPU's cull.
- **A matrix and a grid cell a copy of sticks and tubes**: placed by poses, as balls and surfaces were. The sticks'
  sizes were made a copy and an atom, then overwritten: made once.
- **A full GPU makes every upload wait**: next to another tab with the cell (11.5 of 12 GB) the same flight blocked up to
  11 s a place, the longest 7 s, and lost the device. Measured with the card free only.
- **Tubes by poses were slower at first** (`isg_mature`, off the store, whole: 13.7 -> 15.0 ms): not the 456,000 copies
  culled on the GPU but two objects of 3,400 culled on the CPU, one of them 66 M triangles (1,783 copies of an
  18,000-residue target at its far level), which built a pose's rows a vertex. Few instances are packed as rows now
  (`InstanceStorageLimits`), as on WebGL: 13.7 again.

What the cell holds after one close view (`auto`), MB:

| | Before | Now |
|---|---|---|
| Arrays on the CPU (737 the pack's own) | 2778 | 1411 |
| Copies' data on the GPU | 4032 | 3312 |
| All on the GPU | 7536 | 5541 |
| The lists of the copies drawn | 1406 | 491 |
| The copies' cells | 720 | 360 |

- **Tubes by poses**: no matrix a copy (1085 on the CPU).
- **No slot words nor `aInstance`** where a list's copies are in their own order (8 bytes a copy).
- **Smaller lists for every kind with levels**, grown by the counts of every cull, an image's too: tubes and surfaces fading by the fragment had room for all copies at
  every level (7 and 5 times the copies).
- **The segment once a copy**: the cells had it again.
- **Cost**: close up 0.4 ms of 25 (cartoon), 0.5 of 23 (Banded); whole views the same.
- **What stays**: the copies' poses once a layer (32 bytes; no sharing between representations; poses of 16 and 24 bytes
  were slower); the coarsest level's list and one for the raster with room for all, so that no copy goes missing.
- **The flight's crashes after the sixth place**: only in runs cut off by a time limit or with another tab on the card;
  runs without either reach all six.
- **Reviewed twice**: a copy without room was drawn nowhere for a frame where its coarsest level has no triangles (a
  finer level's surfaces): such an object keeps room for all (`drawsCoarsest`; the cell's do not need it, 5540 MB
  still). One at a level of no triangles was listed all the same, so drawn at the coarsest where nothing should be: not
  listed. A still stereo view was drawn without end by the counts read of each eye's cull (any read back is pending
  work): a view's are read a few times only, and each eye's before the other's cull clears them.
- **Open**: `representation-support.ts` predicts the programs of a type's instances together, the renderables decide each
  by its own (`InstanceStorageLimits`): a wrong prediction compiles at the first draw.

## The last gate

- **Every lane, every WebGPU file, the visual suite on seven profiles** in installed Chrome. The visual suite found two
  defects no other test did ([findings](../findings.md)): the glow of thin sticks, and glow dimmed by an object that is
  gone. The second failed from run to run, and was called a one-off twice before it was looked into.
- **A limit is not raised before its cause is named**: the glow light's, one pixel over on the default profiles, was
  1104 pixels on the reduced ones, which the first run left out.
- Three files past their size limit split: `paged.ts`, `representation.ts` (`representation-wants.ts`), `canvas3d.ts`.
- Failing before the slice too, their tests mended: `particles/nested/far` on WebGPU core (no indirect first instances:
  the list flattened, a known difference) and five composition cases of `webgl1-minimal` (no fragment depth: skipped).
- Eight quick tests fail on Windows alone; the one in code this work touches holds with its paths made alike.
