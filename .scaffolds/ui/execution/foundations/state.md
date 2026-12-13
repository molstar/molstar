# State: foundations   (updated 2026-12-05, by the orchestrator)

Branch: `ui/scaffold` (from `master` at `93c36e30c`)   Head: the gate 0b close

## Where it stands

Every mock lane is merged and played. **Gate 0b is closed** (the authors: "ok close this and write plan for next
slice"): the questions taken as recommended, the five designs in `design/`, one detail Provisional (the header's
end, shell D2, settled at slice-1's look). The slicing wrote slice-1's plan (`../slice-1/`). Closed: the fold-back not merged ("we can skip foldback for this").

## In progress

Nothing.

## Owners

- MOCKS-* lanes: closed; worktrees `.claude/worktrees/ui-mocks-*` to remove (their branches merged).

## Next

1. Slice-1 (`../slice-1/`).

## API changes the designs make (none a break: `@molstar/ui`, Struct\* and Seq\* were never released)

- `ShellLayout`'s version moves (edge containers, the fold's `by`, `places`); a layout stored by a development build
  is refused and the default taken.
- `ShellOptions` gains `moves`, `locked`, `layouts`, `bottomFold`; `ShellViewDef` gains `moves`, `placements`,
  `badge`; `ShellSection` gains `count`; `home` gains `left`, `bottom`.
- `Stage`'s `insets` from two corners to four edges; a `toolbar` slot; `CornerStack`.
- `Tree`'s `selected` replaced by `selection`; `Legend`'s entries gain `id` (required when acting).
- Commands gain `context`, `yields`; `parseChord`, `fieldKeepsChord` exported.
- Struct\*'s `view.*` duplicates replaced by `shellCommands`; Struct\* and Seq\* moved in the same lane as each change.

## Followups

- C9: reproduce jsdom's "Could not parse CSS stylesheet" in a consumer's run before fixing (not seen in `packages/ui`'s
  stage and legend tests, 2026-12-05).

## Verify

`node .scaffolds/_method/_checks/links.ts`; the instance's checks in `../../AGENTS.md`.

Closed 2026-12-05: records/foundations/2026-12-05-designs-agreed.md
