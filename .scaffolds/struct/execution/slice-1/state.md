# State: slice-1   (updated 2026-11-25, by the orchestrator)

Branch: `struct-viewer`   Head: `a4f622693`

## Where it stands

The plan, loop, checklist and briefs are written (slice-0's Finalize, step 5). Nothing started: GATE 0 waits for the
author.

## In progress

- none

## Next

1. GATE 0: the plan's eleven questions, answered in a line; the answers into the files its last section names.
2. Wave 1: GROUP (strong), ENGINE (strong), SIZES (fast), each launched naming `struct-viewer`'s head. SIZES merges
   before GROUP (GROUP's size row needs ui's command).
3. Wave 2 as seats open: CORE after GROUP's merge; SCENE after ENGINE's; SECSTORE.
4. After SIZES and CORE merge: `struct/spike` and its worktree deleted (Gate 0, 6).

## Followups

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
