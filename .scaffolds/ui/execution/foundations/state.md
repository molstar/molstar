# State: foundations   (updated 2026-12-05, by the orchestrator)

Branch: `ui/scaffold` (from `master` at `93c36e30c`)   Head: `bb344154c`

## Where it stands

The four mock lanes are merged (`4e3e6e971` keys, `64ec71c7d` selection, `f174cf8e0` docking, `4a7b6d829` shell):
20 stories under `UI/Design/Mocks/`, 79 twin tests; `packages/ui`'s quick lane 1563 passed, the Storybook type check
and lint green. The authors played the docking mock first (five remarks, folded into the docking draft; MOCKS-DOCKING-2 runs).
The work waits at **gate 0b**: the authors play the mocks and answer `gate-0b.md`'s 25 questions.

## In progress

- 2026-12-05: MOCKS-DOCKING-2 (strong), worktree `.claude/worktrees/ui-mocks-docking-2`, the authors' first play of
  the docking mock folded into the draft and played again.
- 2026-12-05: MOCKS-SELECTION-2 (fast), worktree `.claude/worktrees/ui-mocks-selection-2`, the selection's look.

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
