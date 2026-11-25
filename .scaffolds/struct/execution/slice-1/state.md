# State: slice-1   (updated 2026-11-25, by the orchestrator)

Branch: `struct-viewer`   Head: `0aa247c54`

## Where it stands

GATE 0 answered ("As recommended", `c13c7f48c`): answers 1–4 in commands.md, the rest in the briefs and the plan's
Re-plan line.

## In progress

- FIX (`struct/fix-a`, fast): `fixes.md`'s seven open items (four order failures, tooltip groups, the refusal's
  `field`, the scoped properties read's test).
- MOCK-A (`struct/mock-a`, fast): SCENE's and SECSTORE's code-mock amendments.
- Stage A merged: SIZES, GROUP, ENGINE, CORE (+ MOCK-CORE), SCENE, SECSTORE (`a99989201`).

## Next

1. FIX's and MOCK-A's merges; the tooltip stories looked at in a visible pane, light and dark.
2. GATE 1: the sheet (the minimal plugin's headless run by its tests' names; ui's growth; startup, heap, checkpoint
   heavy and alone; the quick lane's times).
3. Wave 3: SESS, LOOK, SEL.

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
