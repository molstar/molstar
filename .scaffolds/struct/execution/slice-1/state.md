# State: slice-1   (updated 2026-11-25, by the orchestrator)

Branch: `struct-viewer`   Head: `8df5665ef`

## Where it stands

GATE 0 answered ("As recommended", `c13c7f48c`): answers 1–4 in commands.md, the rest in the briefs and the plan's
Re-plan line.

## In progress

- SECSTORE (`struct/secstore`): wiring onto CORE's hooks (merging `struct-viewer` in; the seam replaced).
- SCENE (`struct/scene`, strong), launched naming `403328f9e`; merges after CORE (done).
- MOCK-CORE (`struct/mock-core`, fast): CORE's code-mock amendments.
- Merged: SIZES (`b9ac59285`), GROUP (`2b94aef06`), ENGINE (`b9168361d`), CORE (`99fb43995`, hot files `8df5665ef`).
  `struct/spike` and its worktree deleted (Gate 0, 6).

## Next

1. SECSTORE's and SCENE's merges; MOCK-CORE's.
2. Stage A's fix point (`fixes.md`: three tests red by order at the base, the tooltip hand-off, the refusal's
   `field`); GATE 1.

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
