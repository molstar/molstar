# State: slice-4   (updated 2026-12-12, by the orchestrator)

Branch: `claude/upstream-needs-179c8b`   Head: the scaffold's commit

## Where it stands

GATE 0 as recommended (question 4 by the author's words); ZOOM, PICKS, FRAME, their review's fixes and PLACE merged
(`32176db82`). Left: PLACE's review, GATE 1 and the look by hand, the close.

## In progress

Nothing.

## Owners

None yet.

## Next

1. GATE 0: the author answers the plan's questions 1–5 and agrees the draft.
2. `loop.md` filled; ZOOM and PICKS started; PLACE after slice-3 has merged.

## Blockers and open questions

The plan's Gate 0.

## Verify

`node .scaffolds/_method/_checks/links.ts`; the instance's checks (`../../AGENTS.md`), green on 2026-12-12.

## Followups

- WebGL `spheres.vert` radii ignore `uObjectTransform`'s scale (a placed store or a scaled preview on WebGL).
- `getCullGrid` moves grids by the whole `uObjectTransform` (no paged object takes that CPU path).
- The core slice-5's `PinchInput.centerX/Y` (element pixels) and `WheelInput.pixelSpinX/Y` are on the integration
  branch now: a pinch may zoom about its live centre, and a trackpad's wheel at its size (the design's consequence, a
  notch an event), each a small change with a case.
- The FRAME case on WebGL (native GL) where `gl` is installed.
