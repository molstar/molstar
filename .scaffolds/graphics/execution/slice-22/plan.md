# Plan: slice-22 (draft, for the author)

The loop is `loop.md`, filled from the method's [template](../../../_method/loop.md) as this plan's first item; the
items are [checklist.md](checklist.md).

Work id `slice-22`. **One cull for a list's layers** (G43): which copies are in view is found once a frame, not once a
layer. Its aim is time a frame on large packs, then memory (the lists of copies to draw).

## What earlier works taught this plan

- **Each layer culls the list by itself** on both paths: its own ranges, members, levels and lists. What it reads is
  shared already (`slice-15`): poses, values, a page's members, the copies' cells.
- **A layer's objects share one cull on the store** (`PagedShare`): balls and sticks, a cartoon and its fallbacks. A
  fourth cull taken away gave the whole yeast cell 4 ms a frame (20.2 to 16.3), so three may cost up to 12.
- **The lists** took 1,110 MB of the cell's memory on the store and 491 off it, before the last savings.
- **Off the store who culls is by the object**: from 50,000 copies the GPU, below the CPU by a grid's cell; sticks, GPU
  surfaces and tubes the GPU always. An object more on the GPU costs 0.1 to 0.3 ms.
- **Coupling is the risk**: what may stand of a still view took 13 rounds of review until one number answered it. A
  design in which one layer's levels or ranges decide another's is not wanted.

## Ways, from least to most

1. **Skip**: a layer whose range nothing in the view can reach does not cull at all: seen whole, a cell has nothing
   nearer than 300 Å, yet the cartoon and ball & stick cull it. Decided on the CPU, no state kept.
2. **See once, pick apart**: one pass finds the copies in view (frustum, clipping, what is hidden) and writes them once;
   each layer then picks from those by its own range and levels. The layers stay strangers to each other. Costs a list
   more, of the copies in view.
3. **One cull of all**: the layers' levels as levels of one member, as balls and sticks are now. The least work a frame,
   and the layers' ranges, rows and lists tied together.

**Recommended**: 1 at once; 2 where the figures of Stage 0 say it pays; 3 not.

## Done when

- The cell, the slab and `MG_1184` at five distances, on and off the store: faster where the cull was the cost, nowhere
  more than 3 % slower.
- No copy missing for a frame: the first frame after a jump on a page just loaded, both paths.
- No layer's setting changes another layer's picture. No new public setting.
- Memory no higher at rest or at its peak.

## Gate 0

Stage 0's figures ([drafts/figures.md](drafts/figures.md)) speak for another way than those above: the layers' distances
tested by group of copies, on both paths; way 2 would save at most 1.2 ms after it. **Taken** (the author): that, each
layer with its own groups; no cull shared. The questions as they were put:

1. **Which way**: with Stage 0's figures. **Recommended** as above.
2. **Which path first**: **recommended** the store, where the cost is known; then off it, as parity asks.
3. **When to stop**: **recommended** where a rough version of 2 saves under 2 ms on the cell, only 1 is kept.

## Stages and lanes

- **Stage 0**: `loop.md`; FIGURES (each cull's time on the GPU, by layer, path and distance; what it reads and
  writes); TRIAL (1 built; 2 roughly, thrown away, on the store); GATE 0.
- **Stage 1**: by the gate's choice.
- **Last stage**: LOOK (four packs, both paths; the author); GATE: last; FINALIZE.

## Testing strategy

What each layer draws compared with a list that has that layer alone, copy by copy, on Dawn; random views and changes
of ranges, those never and always drawn too; first frames after a jump; frame times by `scripts/frame-times.mjs`, memory
by `scripts/memory-use.mjs`.

## Known risks

- The second pass, which finds copies hidden in the frame before, needs its own share of the same design.
- A layer made or removed while the others draw; one of another list of values (sized by radius).
- Lists with templates are one object of spheres and stay as they are.

## Out of scope

The store's pose kept once; presets for other lists.
