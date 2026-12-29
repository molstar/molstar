# Plan: slice-11 (draft, for the author)

The loop is `loop.md`, filled from the method's [template](../../../_method/loop.md) as this plan's first item; the
items are [checklist.md](checklist.md).

Work id `slice-11`. **Levels of color**: a copy's coloring changes with the view as its geometry does (by element near,
then by residue or chain, then the list's), blended across, the same in every kind of visual, on and off the page
store. One metric controls both which visual shows and how it is colored (the author: "we need to be able to control
visual and color changes with the same metric"), so a color change can be set before, at or after a hand-over and stays
there on any canvas, field of view and zoom.

## What `slice-10` taught this plan

- **Three metrics today**: a layer's range (`lod`) in Å from the camera plane; a visual's own levels (`lodTolerance`) in
  pixels of error; the element colors (`SiteColorParams`) in pixels of an atom's radius, so by the canvas's height and
  the atom's size too. The element colors were whole at Banded's near hand-over, and jumped to the list's there.
- **One distance a copy**: visuals of a copy fade together only since they read one point of it, its target's boundary
  sphere's center. A color level reads the same.
- **Both paths, both backends**: a color level is built and compared on and off the store.
- **Element colors are the first case**, for spheres alone.
- **The testbed's action stays** in the viewer for this work (the author), what a pack opens with; FINALIZE here removes
  it or keeps it. Frame times by `scripts/frame-times.mjs`, which sets its scenes through that action.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| `slice-9` | one ladder | each stage at its own distance |
| `slice-10` | a copy's visual effects | layers by distance, on and off the store alike |
| `slice-11` | levels of color | a copy's coloring by the metric its visuals change by |
| `slice-12` | ball & stick targets | a copy's balls and sticks over one cull, colored by these levels |

## Done when

- One metric sets layers' hand-overs and color levels; a color change set at a hand-over stays at it on another canvas
  height, field of view and zoom (a test on Dawn and on GL).
- A color level looks the same in every kind that has its part, the next level shown in the others, on and off the store.
- The testbed's Banded with element colors near shows no jump of color at its hand-overs (images, the author).
- With no color levels set, nothing drawn changes.
- CAPS: the caps of cut surfaces (`solidInterior`) cost about the same on and off the page store, or what is left is
  explained and inherent; the full yeast cell measured again with and without them.

## Gate 0

1. **The metric.** Distance (Å) is what hand-overs have now, and keeps a view's look on any canvas, but says nothing in
   an orthographic view and does not follow a change of the field of view. Size on screen (pixels an Å covers) follows
   zoom, canvas and an orthographic camera, and layers' ranges need converting to it. Open, the author's, decided here (the
   author: "should decided in next slice"). **Recommended**: size on screen, one value a copy; `lod` in Å kept for
   structure representations.
2. **What a level's coloring is**: another color theme, or a coarser grouping of the same one. **Recommended**: a
   theme a level, so any two can be combined.
3. **Where colors are kept**: a color a copy, a group and an element have different sizes; how many levels a copy may
   hold, and their memory at tens of millions of copies. Settled by the draft design, measured.
4. **Where it is set**: on the layers (`setParticleLayers`), on each representation, or both. **Recommended**: a
   representation's param, the layers writing it as they write `lod`.
5. **The present element colors**: replaced by the first color level, or kept beside. **Recommended**: replaced.

## Stages and lanes

- **Stage 0**: `loop.md`; a design draft (the metric, a level's coloring, its storage, both paths) and its review; GATE 0.
- **CAPS**, beside Stage 0 (it waits for nothing of the design and touches none of its files): the cost of caps
  profiled, then cut. Known: off the store a Gaussian surface close up in `yeast_atoms_3x3x3` goes from 4.5 to about
  25 ms a frame, 5 to 6 of it the CPU's; on the store within 0.3 ms
  ([figures](../slice-10/drafts/parity-features.md)). The full cell's 25 to 29 frames/s and its one block of 2.9 s are
  from before the store drew caps: measured again first. Diagnosis before any fix; the cap images unchanged.
- **Stage 1 and after**: picked at GATE 0 from the draft. Expected: the metric for layers' ranges; element colors by it
  in every kind; further levels; the testbed's presets with them.
- **Last stage**: GATE: last; FINALIZE.

## Testing strategy

The metric and its conversion quick, against a mirror of the shaders; each kind's colors across a change on Dawn, on and
off the store, and on GL in the fewest cases; looks by images at the default level; frame times by the
kept script.

## Known risks

- A change of the layers' metric reaches a public param (`lod`): asked at Gate 0.
- `slice-12` adds sticks: a color level that holds only for spheres, tubes and surfaces is built again there. The design
  says what a new kind of visual has to give.
- Colors a copy and a level multiply memory on the largest packs.

## Out of scope

Sharing poses and one cull between representations; levels of color for structure representations, unless Gate 0 takes
them in; the open items of `packages/graphics/TODO.md`.
