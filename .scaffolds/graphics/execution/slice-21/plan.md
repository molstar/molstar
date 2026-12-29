# Plan: slice-21 (draft, for the author)

The loop is `loop.md`, filled from the method's [template](../../../_method/loop.md) as this plan's first item; the
items are [checklist.md](checklist.md).

Work id `slice-21`, after `slice-15` (16 to 20 are other branches'). **What a particle pack opens with**: a preset in
place of the viewer's test action. The author's words: "ball and stick should start closer, around 100 and cartoon
around 300 and stay on. Simple coloring: particle hierarchy and element colors close up for ball and stick. See if we
can afford more than a lod tolerance of 8." and "Spacefill as fallback for lipids or so is fine. Maybe with a scale
of 0.7", then "Maybe fallback to ball and stick that is the next layer".

## What earlier works taught this plan

- **The parts stand**: layers by size on screen with a cross-fade and overlays (`setParticleLayers`), colors by the
  same measure, one set of poses for all layers, both paths.
- **The test action carries more than a preset needs** (`apps/viewer/src/visual-effect-test.ts`): effects to compare,
  six distances, four color levels. It opens packs in the classic viewer alone.
- **A cartoon layer draws a target without a trace as spacefill**, element colors close up by default (`siteColor`).
- **Tried with this work's setup** ([trials](drafts/trials.md)): figures and what the pictures showed.

## The preset

Coming closer: a surface; from 300 Å the cartoon instead, down to the camera; from 100 Å ball & stick over the cartoon.
Distances are of a 1,000 px high canvas, by size on screen as now. Everything has the list's hierarchy theme; ball &
stick has element colors, its carbons the particle's own, so that nothing changes color as the sticks appear.

### Stand-ins

- **A layer's stand-in for a target shows where no other layer draws that target itself**: its range is the layer's less
  the others', found once as the layers are set, not by frame. The two cross-fade as layers do: where one's end is the
  other's start with the same overlap, each pixel is drawn by one of them.
- **Alone, it shows over its layer's whole range**: nothing goes missing for want of another layer.
- **Two layers with a stand-in each** (beads without atoms, in the cartoon and in ball & stick): the nearer layer's alone.
- **A see-through layer does not count** (a ligand within a glass surface stays visible).
- **One range each**: where another layer is active in the middle only, the stand-in shows over its whole range.
- Why: the cartoon stays on under ball & stick, so its spheres hid the sticks of 99% of `MG_1184`'s copies, drawn for
  nothing.

## Done when

- A pack opens with it in every app that opens packs, read whole or by range, on and off the store.
- One call or one action sets it on a list; its few settings are the distances, the tolerance and the far layer's type.
- The four packs look right from 60 Å to whole (images, the author), no gaps, no jump of color.
- Frame times and memory no worse than the trials' at the tolerance chosen.
- The test action, its pack provider and its entry are gone.

## Gate 0

1. **Targets a layer has no picture of** (lipids and ligands in a cartoon): spheres at 0.7 as its stand-in, by the
   author's rule: "fallbacks only show if there is not another layer active". So a lipid is a surface, spheres from
   300 Å, ball & stick alone from 100 Å. The rule in full, below, is **recommended** as written.
2. **The tolerance**: **recommended** 4 pixels, the packs' own default: rounder shapes than 8 for 0 to 2.5 ms a frame.
   Within a dense pack (`isg_mature`) it is 4 to 12 ms, 22 at most; 2 there takes 25 to 37.
3. **Where it lives**: **recommended** the engine: a function beside `setParticleLayers` and an action on a list; no
   registry of particle presets until there is a second one.
4. **What opens with it**: **recommended** packs whose targets have atoms, in every app; mmCIF assemblies and
   Simularium lists by the action.
5. **The canvas** (multi-scale occlusion, no far clipping): **recommended** set by the viewer as a pack opens, not by
   the preset: a list's look does not change a scene's.
6. **Gaps seen through dense layers**: the optical depth an occluder hides from, 5 by default. **Recommended**: 12 for
   what opens with the preset. None of the gaps left in the view tried, 0 to 0.6 ms.
7. **Multi-sampling**: off as the author set it, or temporal: the hand-over's dots are smooth once the view rests, and
   nothing is added while it moves. **Recommended**: temporal.

## Stages and lanes

- **Stage 0**: `loop.md`; GATE 0.
- **Stage 1**: FALLBACK (stand-ins by the rule above, their scale a setting, both paths); PRESET (the
  function, its params, the action, its tests); OPEN (packs open with it, by range too; the canvas; the test action
  removed).
- **Last stage**: LOOK (four packs, on and off the store, WebGL too; the author); GATE: last; FINALIZE.

## Testing strategy

The preset's layers and params quick; a pack opened with it, whole and by range, on Dawn; a visual case on each backend;
frame times by `scripts/frame-times.mjs`, memory by `scripts/memory-use.mjs`.

## Known risks

- A pack without atoms, with fibers or with particles that have no target must still show all it holds.
- WebGL has no page store and reads no packed bonds: what the preset costs there is not measured.

## Out of scope

Presets for other lists; one cull for a list's layers; the store's pose kept once; quality that follows the frame time.
