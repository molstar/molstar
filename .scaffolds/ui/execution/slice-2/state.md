# State: slice-2   (updated 2026-12-06, by the orchestrator)

Branch: `ui/scaffold`

## Where it stands

Gate 0 agreed (2026-12-06, as recommended). MAIN and KEEPER merged; GATE 1 agreed (2026-12-06, as recommended).
slice-1 closed 2026-12-06; its carried items are in `fixes.md`.

## In progress

- CHROME (`ui/chrome`): its review's fixes; PLACEMENTS merged (`cf61f2432`)

## Next

1. PLACEMENTS and CHROME run together; each reviewed before its merge; the shell view's bound set at the first merge.
2. BANDS now (PLACEMENTS merged), merging CHROME's branch if still unmerged.

## Blockers and open questions

- `check:workspace`'s registry dump fails on `ui/scaffold` (an extension's image not copied by `tsc -b`): not a lane's.
- From `master`: `paths-check` flags machine paths in Struct\*'s scaffold briefs, and `no-design-citations` flags
  `packages/ui/src/dom/_spec/README.md:172` (`5ecef8705`); neither this scaffold's.

## Verify

`node .scaffolds/_method/_checks/links.ts`; the instance's checks in `../../AGENTS.md`.
