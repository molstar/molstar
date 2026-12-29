# Plan: slice-15 (draft, for the author)

The loop is `loop.md`, filled from the method's [template](../../../_method/loop.md) as this plan's first item; the
items are [checklist.md](checklist.md).

Work id `slice-15`, after `slice-14`. **Less memory for a list's layers**: what several representations of a particle
list hold alike is held once. "Next slice should be about reducing memory, probably mostly gpu. Currently we use many
multiples of the original full yeast pack size. Probably biggest issue is duplicated poses across representations" (the
author). It lifts "No sharing yet". Need G43 ([sources](../../sources/README.md#levels-of-detail)).

## Where the memory is

The full yeast cell (`yeast_cell_atoms`: 31.5 M copies, 737 MB as a file), the viewer's default effect (ball & stick,
cartoon, surface), WebGPU in Chrome, one run a case, MB:

| | off the store, whole | off, close up | on the store, whole | on, close up |
|---|---|---|---|---|
| On the GPU | 5197 | 5540 | 9165 | 9504 |
| Times the file | 7.1 | 7.5 | 12.4 | 12.9 |
| Copies' data: poses (with segments off the store) | 3241 | 3242 | 3772 | 3772 |
| The store's values as stored, tables, regions | | | 3674 | 3674 |
| Data pages (atoms, tubes' points, colors, markers) | 574 | 574 | 1376 | 1442 |
| Lists of the copies drawn | 491 | 491 | with the tables | with the tables |
| Cells and their boxes | 500 | 500 | | |
| Geometry (surfaces, atoms, sticks) | about 250 | about 500 | about 200 | not split |
| Arrays on the CPU, the file's 737 in them | 1409 | 1411 | 2601 | 2622 |

- **94.4 M entries for 31.5 M copies**: three layers, each a pose of 32 bytes and a segment of 4 a copy.
- **A pose is 16 bytes in the file**, 32 as drawn. Drawn from 16 or 24 bytes the sphere raster was 31 to 34 % slower
  (`plans/gl/instance-poses.md`), so sharing comes before packing.
- **On the store each layer has a whole store**: the values as stored and the poses composed from them. Buffers grown by
  half left room nothing used: 1.3 GB over three layers (ROOM, built). Values are 705 where 480 are held: the last page of
  each tile is held whole.
- The peak while loading is 1 to 11 % over it; three more packs are in the [draft](drafts/shared-poses.md). Not measured: WebGL.

## What it could save

The estimates are in the [draft](drafts/shared-poses.md): about 3.0 GB off the store with poses held once, 2.8 with cells
too; on it 7.7 with ROOM (measured), 4.2 with one store's data, 3.8 with the marks once too.

## Gate 0

1. **The goal**. **Recommended**: the full cell, whole, under 3 GB off the store and under 4 GB on it (four and six times
   the file), then lower where it costs no time.
2. **What is shared**: the poses alone, each layer culling as now; or one cull for all layers too. **Recommended**: the
   poses first. One cull saves the lists and time as well, but ties the layers' levels and ranges together: decided
   again with figures. On the store the two come together, as its objects share one cull already.
3. **The order**: off the store first (what `auto` takes for the cell), or the store (the larger waste).
   **Recommended**: the store's spare room at once, it is small; then off the store; then one store for all layers.
4. **What may be slower**: **recommended** no view more than 3 % by the kept script; poses of 16 bytes a trial with its
   figures and picture, taken only at the author's word.
5. **Who holds the shared data**: held by the list and freed with its last representation, found by itself, or asked
   for through the layers' API. **Recommended**: by itself, so that any two representations of a list gain; no new API.

## Stages

- **Stage 0**: `loop.md`; a table of every buffer by its use, the peak while loading too, on two more packs; a kept script
  for it beside `scripts/frame-times.mjs`; the design draft (what a shared pose set is, its order, who frees it, the
  binding limits of small devices) and its review; GATE 0.
- **Stage 1**, off the store but for ROOM: ROOM, the store's buffers sized to what they hold; IDLE, the surfaces' density
  texture let go once unused; SLOTS, an object's instances and their poses' slots two numbers; SHARE, a set of poses for
  a list's layers; CELLS, a copy's cell once a list; LARGE, a surface too large for a batch made in bricks (its peak).
  PACK (a pose naming its part), picked at GATE 0, is out by the second review: its decode was measured a third slower
  before.
- **Stage 2**, picked at GATE 1. Expected: STORE, one store for a list's layers; MARKS, once where they are alike.
- **Last stage**: GATE: last; FINALIZE.

## Done when

- The goal of question 1 holds, by the kept script.
- Pictures as before on and off the store, no copy missing for a frame as layers come, go or change.
- A list with one representation holds no more than now, and a representation removed gives its memory back.

## Known risks

- Layers order their copies differently (by kind, merge and levels): a shared buffer needs one order all can read.
- One buffer of about 1 GB must fit a device's binding limit: phones may need it in parts.
- A layer moved, clipped or updated alone must not change the others.

## Out of scope

Structure representations; WebGL's own instance data; the pack format.
