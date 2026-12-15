# State: slice-7   (updated 2026-12-14, by the orchestrator)

Branch: `common-library-updates-2026-12-14`   Head: `80a1d5b69` and the state's commits

## Where it stands

Stage 1 built, reviewed and merged on the integration branch; Stage 2 agreed, its first items under way.

## In progress

Nothing. CANVAS's first stage is merged (`c61b25d1f`), its changelog and breaking entries written.
Checked on the branch with Dawn: type check passes; graphics and plugin quick, 2 fail of 3377 passing; canvas3d and
headless medium, 22 fail of 264 passing. By name, every one is in the lane's run of the base (2 quick, 24 medium): the
GPU's surfaces, on this machine.

The volumes' draft (G22–G24) is written: `drafts/volumes.md`, no code. Two of its claims were read in the code here and
hold: the plane mode's quad sized in cells (`slice.ts`, `createPlaneImage`), grid mode half a cell off.

CANVAS built `briefs/volumes.md` items 1 to 3 (`2b3edf47d..aa3d0c9cb` on `shared/canvas`): a fresh agent's review of that
range found a frame slice of a one-cell-thick grid gone, periodic volumes with an origin still misplaced, and requests to
the worker that never settle; its fix round is done (`761c8910d..79ac19c30`,
each test shown failing without its fix; read here: the periodic cells and the frame's centre). Item 4 (`9367057a3`)
landed before the round and is unreviewed, so the first items merge with 4 to 6, after one review of those and of
this round.

Items 5 and 6 built (`cd3e98603`, `1c5b1c565`): a moved plane 0.04 to 0.06 ms at 256³ (the CPU image 6 to 48 ms); the slab
at 63 samples within 3 ms at 1600 × 1000 on Dawn. A fresh agent reviews `aa3d0c9cb..1c5b1c565`; the lane builds what
the draft asks and they left out (the count of marks, layers by instance past a bound, a saved state's test, periodic
volumes from the texture). Its second round (`9d2e7319b`, `4e8efc470`): the count of marks, layers by instance past 2^24 cell-instances, a
saved state's test; periodic volumes stay on the CPU image, a rule with its reason. The WebGL2 shaders run by hand in
headless Chrome (ANGLE on Metal) found a 3D texture's `TEXTURE_WRAP_R` left at REPEAT, fixed; it is in the base too, so
a line in the root `CHANGELOG.md` at the merge (direct volumes at their faces, not looked at). The review of
`aa3d0c9cb..1c5b1c565` ran the GLSL in WebGL2 (it draws in every variant) and found the same wrap, and the CPU and
GPU images apart under a slab with a cubic and in frame and plane modes with `nearest`: its fix round is done
(`02a83b60b`, `aa7ca5016`: CPU and GPU within a level under a slab and `nearest`). Its review found a live change of
`interpolation` leaving the CPU image's values stale, the CPU image's level cut not following `nearest`, and layers
left in their old layout when an update crosses the layer bound: a last fix round, then the merge. Nothing of it is merged. Its report: type check, lint and format pass; 2 quick
and 28 medium fail, all said to fail on the base too, four of them only after the GPU surfaces' files in one worker (the
order of files). For the changelogs at the merge: item 1's bugs and the marks by instance are in 5.x too.

Followups: `Sphere3D.fromDimensionsAndTransform` too small for skewed cells; a periodic volume's range and mapping assume
orthogonal cells and count an origin twice.

## Owners

None yet.

## Next

1. CANVAS builds `briefs/volumes.md`: items 1 to 3 now, 4 to 6 after a fresh agent's review of the draft.

## Blockers and open questions

None of the author's. With the volumes' first part goes a bug found on the way: `repr/volume/visual.ts`,
`eachInstance` marks by the loop's index where a loci's instances are not an interval (isosurfaces and whole volumes).

The WebGL image shader's edit was never drawn: no native GL here; look at it in a browser at the gate. Followup: a
structure representation's `setState({ pickOnly })` does not reach its render objects (a shape's does).

## Verify

`pnpm test:unit packages/graphics/src/canvas3d packages/graphics/src/geo packages/plugin/headless`; the instance's checks (`../../AGENTS.md`, Checks).
