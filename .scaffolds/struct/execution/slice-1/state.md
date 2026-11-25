# State: slice-1   (updated 2026-11-25, by the orchestrator)

Branch: `struct-viewer`   Head: `06eb07c91`

## Where it stands

GATE 0 answered ("As recommended", `c13c7f48c`): answers 1–4 in commands.md, the rest in the briefs and the plan's
Re-plan line.

## In progress

- CORE (`struct/core`, strong), launched naming `ddc5dff60`.
- ENGINE (`struct/engine`): under strong review.
- SECSTORE (`struct/secstore`): its fix round (a control character or tab bypassed the read policy: blocking); merges
  after CORE.
- Merged: SIZES (`b9ac59285`), GROUP (`2b94aef06`).

## Next

1. ENGINE's fix round and merge, with its hot-file lines (inventory, root tsconfig, lockfile, biome's rxjs rule) and
   changelog; then SCENE.
2. CORE's review and merge; then SECSTORE's merge.
3. Stage A's fix point: `fixes.md` (three tests red by order at the base); GATE 1.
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
