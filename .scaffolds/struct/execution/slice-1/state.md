# State: slice-1   (updated 2026-11-25, by the orchestrator)

Branch: `struct-viewer`   Head: `599c9ef03`

## Where it stands

GATE 0 answered ("As recommended", `c13c7f48c`): answers 1–4 in commands.md, the rest in the briefs and the plan's
Re-plan line.

## In progress

- Wave 4: HOVER and DATA merged; CANVAS merging `struct-viewer` in, then a WebGPU variant of its image tests on Dawn (installed, the author: GL left to CI). Then ADAPTER with the MolViewSpec stories.
- Test runs: only the touched folders, particle and Prism tests excluded (the author, 2026-11-25).
- Merged: stage A; BEHAVIORS (design, `8293ae605`; the sheet answered "As recommended"); SEL (`145653331`); SESS (`74973beb8`); LOOK (`28e6504c9`); MOCK-B (`1d5f8204e`); BEHAVIORS-CODE (`649e1c0b3`): minimal +113.0 kB (≤ +120: 7 kB left).

## Next

1. Wave 4: HOVER (bindings as a behavior), DATA (frame-on-load), CANVAS (the camera's `cubic-in-out`).

## Followups

- None new: the open ones are in `packages/struct/TODO.md` and `fixes.md`.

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
