# State: slice-1   (updated 2026-11-25, by the orchestrator)

Branch: `struct-viewer`   Head: `403328f9e`

## Where it stands

GATE 0 answered ("As recommended", `c13c7f48c`): answers 1–4 in commands.md, the rest in the briefs and the plan's
Re-plan line.

## In progress

- CORE (`struct/core`, strong), launched naming `ddc5dff60`; told to merge `struct-viewer` in (ENGINE's package files).
- SCENE (`struct/scene`, strong), launched naming `403328f9e`; merges after CORE.
- SECSTORE (`struct/secstore`): fix round done (`65db02df2`); merges after CORE, with its core changes
  (`checkLocation`'s `relative`, exported helpers) and changelog line.
- Merged: SIZES (`b9ac59285`), GROUP (`2b94aef06`), ENGINE (`b9168361d`, hot files `403328f9e`).

## Next

1. CORE's review and merge; then SECSTORE's and SCENE's merges.
2. Stage A's fix point: `fixes.md` (three tests red by order at the base); GATE 1.
3. After CORE merges: `struct/spike` and its worktree deleted (Gate 0, 6).

## Followups

- `@molstar/ui`: a `check` refusal cannot name a `field` (`CommandRefusal` has none), so `storage.clear` without
  `confirm` is `invalid` without `field: 'confirm'` (SECSTORE): a small ui addition, slice-1's fix point.

`packages/struct/TODO.md` does not exist until CORE; carried from slice-0 with their owners:

| Followup | Taken by |
|---|---|
| the seq viewer's size check red (1,592.8 kB against < 1,592.0 kB) | SIZES (B5) |
| `@molstar/ui` has no size command | SIZES (B4) |
| `run`'s `checkArgs` skips `mapped`, `conditioned`, colors, vectors, lists | GROUP (Gate 0, 4) |
| region-view's axe flake not reproduced | watched by every ui quick run |
| `visual-language.stories.tsx` past the module-size bound; the mocks' dark stage canvas | slice-2's view lanes |

## Blockers and open questions

- GATE 0 ([plan.md](plan.md), Gate 0).

## Verify

The scaffold's checks ([../../AGENTS.md](../../AGENTS.md), Checks), after `git add .scaffolds`. The base's red check:
`node packages/seq/_measure/sizes.mjs --only viewer.ts` (1,592.8 kB at `a4f622693`).
