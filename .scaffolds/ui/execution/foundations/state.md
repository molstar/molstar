# State: foundations   (updated 2026-12-05, by the orchestrator)

Branch: `ui/scaffold` (from `master` at `93c36e30c`)   Head: `0d4ef3662`

## Where it stands

The first four mock lanes are merged (`4e3e6e971` keys, `64ec71c7d` selection, `f174cf8e0` docking, `4a7b6d829`
shell), and three second rounds that play the authors' remarks (`713c6eef1` selection, `b01b415cb` shell, `0dddeaf99`
docking), and the bands (`0d4ef3662`); the mocks' twins 116 passed. The work waits at **gate 0b**: the authors play the mocks and answer
`gate-0b.md`'s questions 1–65.

## In progress

Nothing: every mock lane is merged.

## Owners

- MOCKS-* lanes: closed; worktrees `.claude/worktrees/ui-mocks-*` (to remove after the gate).

## Next

Gate 0b; then the drafts take the answers into `design/`, and the slicing (slice-1: docking, the shell's split, the two
bugs on `master` the docking mock found).

## API changes the drafts make (none a break: `@molstar/ui`, Struct\* and Seq\* were never released; agreed with the designs)

- `ShellLayout`'s version moves (edge containers, the fold's `by`, `places`); a layout stored by a development build
  is refused and the default taken.
- `ShellViewDef` gains `moves`, `placements`, `badge`; `ShellSection` gains `count`; `home` gains `left`, `bottom`.
- `Stage`'s `insets` from two corners to four edges; a `toolbar` slot.
- `Tree`'s `selected` replaced by `selection` (one key is a selection of one); `Legend`'s entries gain `id` (required when acting).
- Commands gain `context`, `yields`; `parseChord`, `fieldKeepsChord` exported.
- Struct\*'s `view.*` duplicates replaced by `shellCommands`; Struct\* and Seq\* moved in the same lane as each change.

## Followups

- C9: reproduce jsdom's "Could not parse CSS stylesheet" in a consumer's run before fixing (not seen in `packages/ui`'s
  stage and legend tests, 2026-12-05).

## Verify

`node .scaffolds/_method/_checks/links.ts`; the instance's checks in `../../AGENTS.md`.
