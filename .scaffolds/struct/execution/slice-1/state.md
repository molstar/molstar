# State: slice-1   (updated 2026-11-25, by the orchestrator)

Branch: `struct-viewer`   Head: `74973beb8`

## Where it stands

GATE 0 answered ("As recommended", `c13c7f48c`): answers 1–4 in commands.md, the rest in the briefs and the plan's
Re-plan line.

## In progress

- LOOK (`struct/look`, fix round done at `db03465d3`): merges `struct-viewer` in (SESS's `runner.narrow` beside its `runs.finish`), then merges.
- Merged: stage A; BEHAVIORS (design, `8293ae605`; the sheet answered "As recommended"); SEL (`145653331`); SESS (`74973beb8`, minimal +80.8 kB with SEL).

## Next

1. LOOK's merge; then one code-mock lane for SEL's, SESS's and LOOK's amendments. Wave 3's merges, one at a time (each takes `struct-viewer` in first); the minimal bundle kept under
   +120 kB (SEL's lazy languages, LOOK's lazy wrapped presets).
2. BEHAVIORS-CODE (strong): the registry and the built reactions as behaviors.
3. Wave 4: HOVER (bindings as a behavior), DATA (frame-on-load), CANVAS (the camera's `cubic-in-out`).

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
