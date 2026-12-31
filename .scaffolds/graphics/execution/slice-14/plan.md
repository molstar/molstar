# Plan: slice-14 (draft, for the author)

The loop is `loop.md`, filled from the method's [template](../../../_method/loop.md) as this plan's first item; the
items are [checklist.md](checklist.md).

Work id `slice-14`, after `slice-12`. **Levels for structures' ball & stick**: a structure drawn as ball & stick scales with
distance, as its spacefill, surfaces and cartoons do ("It would be nice to have something similar to allow scaling for
ball and stick", the author).

## What earlier works taught this plan

- **What stands**: a structure's balls thin by `lodPixelSize`; its bonds are all made at once, within units and between
  them, and drawn at any distance.
- **The parts to share** (`slice-12`): spacefill's levels after the sticks (`getLodBallsLevelsValue`), sticks at least two
  pixels wide (`minPixels`), an end by `sticksUntil`, sticks made in turns (`sticks-on-demand.ts`), cylinders as quads.
- **Fewer balls without their sticks read as loose dots** (the author's look): solid spheres after the sticks.
- **An atom and a stick are each measured by themselves off the store**: a large unit at the end shows both kinds.
- **What differs from targets**: bonds have orders, aromatic rings, links between units and chosen subsets; a pick or a
  mark is of a bond, not a copy; a structure can change by frame.

## Done when

- A capsid or a ribosome as ball & stick, whole, takes about what its spacefill takes; close up it looks as now.
- No holes and no loose dots where the sticks end (images, the author).
- Picks, marks, clipping, layers of a loci and exports as now, at every distance.
- A small structure looks and costs as now.

## Gate 0

1. **The default**: levels on for every structure, or an option. **Recommended**: on, as for the other kinds; the end by
   the size on screen, so a small structure keeps its sticks until it is small on screen.
2. **Bond orders and aromatic rings with distance**: **recommended** single sticks from where their gaps are under two
   pixels.
3. **Bonds between units**: **recommended** the same end, measured at the bond.
4. **Bonds made as a view wants them**, or all at once as now. **Recommended**: measured first; all at once where a
   structure's bonds take under a second.
5. **WebGL**: the levels there too. **Recommended**: yes, its sticks culled on the CPU.

## Stages and lanes

- **Stage 0**: `loop.md`; an ordinary structure's cylinders timed (not done in `slice-12`); a design draft and its review;
  GATE 0.
- **Stage 1 and after**: picked at GATE 0. Expected: the balls' levels; the sticks' end and least width; orders; on demand if
  its measurement asks for it.
- **Last stage**: GATE: last; FINALIZE.

## Testing strategy

Levels' ranges quick; the hand-over on Dawn and as visual cases on every backend; ball & stick cases of the visual suite at each
step that changes a default; frame times by `scripts/frame-times.mjs`.

## Known risks

- A changed default reaches every app that shows ball & stick, its ligands and focus views first.
- Marks of a bond past the sticks' end have nothing to be drawn on.

## Out of scope

Lines and other bond visuals; the page store; sharing between representations.
