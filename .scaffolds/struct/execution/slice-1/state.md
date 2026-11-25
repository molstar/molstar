# State: slice-1   (updated 2026-11-25, by the orchestrator)

Branch: `struct-viewer`   Head: `67b8f5376`

## Where it stands

GATE 0 answered ("As recommended", `c13c7f48c`): answers 1–4 in commands.md, the rest in the briefs and the plan's
Re-plan line.

## In progress

- GROUP (`struct/group`, strong) and ENGINE (`struct/engine`, strong), launched naming `c13c7f48c`.
- SECSTORE (`struct/secstore`, strong), launched naming `67b8f5376`; merges after CORE.
- SIZES merged (`b9ac59285`).

## Next

1. GROUP's and ENGINE's reviews and merges.
2. CORE after GROUP's merge; SCENE after ENGINE's.
3. After SIZES and CORE merge: `struct/spike` and its worktree deleted (Gate 0, 6).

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
