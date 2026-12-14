# State: slice-7   (updated 2026-12-14, by the orchestrator)

Branch: `common-library-updates-2026-12-14`   Head: `80a1d5b69` and the state's commits

## Where it stands

Stage 1 built, reviewed and merged on the integration branch; Stage 2's draft not started.

## In progress

Nothing. CANVAS's first stage is merged (`c61b25d1f`), its changelog and breaking entries written.
Checked on the branch with Dawn: type check passes; graphics and plugin quick, 2 fail of 3377 passing; canvas3d and
headless medium, 22 fail of 264 passing. By name, every one is in the lane's run of the base (2 quick, 24 medium): the
GPU's surfaces, on this machine.

The volumes' draft (G22–G24) is written: `drafts/volumes.md`, no code. Two of its claims were read in the code here and
hold: the plane mode's quad sized in cells (`slice.ts`, `createPlaneImage`), grid mode half a cell off.

CANVAS builds the draft's first part, the fixes alone (the slices' placements, the marks by instance): in either answer to
GATE 2.

## Owners

None yet.

## Next

1. GATE 2: the author's answer to `drafts/volumes.md`'s eight questions; then its six parts, the placements first.

## Blockers and open questions

GATE 2 is open: `drafts/volumes.md`. The author on the thickness (2026-12-14): a mapped param, in slices or Å, by its radius; written into the draft with an aggregation (mean, max, min), the last proposed and not yet answered. With its first part goes a bug found on the way: `repr/volume/visual.ts`,
`eachInstance` marks by the loop's index where a loci's instances are not an interval (isosurfaces and whole volumes).

The WebGL image shader's edit was never drawn: no native GL here; look at it in a browser at the gate. Followup: a
structure representation's `setState({ pickOnly })` does not reach its render objects (a shape's does).

## Verify

`pnpm test:unit packages/graphics/src/canvas3d packages/graphics/src/geo packages/plugin/headless`; the instance's checks (`../../AGENTS.md`, Checks).
