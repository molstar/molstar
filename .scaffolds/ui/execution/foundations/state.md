# State: foundations   (updated 2026-12-05, by the orchestrator)

Branch: `ui/scaffold` (from `master` at `93c36e30c`)   Head: `bb344154c`

## Where it stands

Gate 0a agreed (2026-12-05): the scaffold, the sources and the five drafts' text; questions 1–6 as recommended, 7
settled (no API change of `@molstar/ui`, Struct\* or Seq\* is a break). The four mock briefs are written
(`briefs/`, shared rules in `briefs/README.md`). The scaffold is committed (`bb344154c`); the four mock lanes run.

## In progress

- 2026-12-05: MOCKS-DOCKING (strong), MOCKS-SHELL (strong), MOCKS-SELECTION (fast), MOCKS-KEYS (fast), each in a
  worktree of its own branched from `ui/scaffold`.

## Owners

- sources, drafts, briefs: the orchestrator.

## Next

MOCKS-DOCKING and MOCKS-SHELL (strong) beside MOCKS-SELECTION and
MOCKS-KEYS (fast), each in its own worktree; merge each after its look; gate 0b plays them.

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
