# State: slice-1   (updated 2026-11-25, by the orchestrator)

Branch: `struct-viewer`   Head: `f6536ebc1`

## Where it stands

GATE 0 answered ("As recommended", `c13c7f48c`): answers 1–4 in commands.md, the rest in the briefs and the plan's
Re-plan line.

## In progress

- Wave 3, launched naming `f6536ebc1`: SESS (`struct/sess`), LOOK (`struct/look`), SEL (`struct/sel`), all strong.
- BEHAVIORS (`struct/behaviors`, strong, design), launched naming `780805b12` (the author's word: a fourth lane).
- Stage A closed: GATE 1 answered "As recommended" ([gate-1.md](gate-1.md)).

## Next

1. Wave 3's reviews and merges (shared files: `spec.ts`, `reporting/codes.ts`, the `_spec`, `api-types.ts`: the second
   and third to merge take `struct-viewer` in first).
2. BEHAVIORS' review and merge; then a lane turning the built code's reactions into behaviors.
3. Wave 4: HOVER, DATA, CANVAS on the behaviors design (CANVAS carries the camera's `cubic-in-out`).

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
