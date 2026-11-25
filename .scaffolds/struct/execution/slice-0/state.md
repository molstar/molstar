# State: slice-0   (updated 2026-11-25, by the orchestrator)

Branch: `struct-viewer`   Head: `09beec547`

## Where it stands

Gate 0 answered (the API's high-level shape frozen at GATE 1; small amendments as needs arise). Merged: QUERIES
(`5aeebb554`), NAMES round 1 (`0afc514a6`), CORE-POLICY (`90f9ef153`), UI-NOW (`5f5d2a01c`, closed in `6b22a77ec`), UI-FLAKE (`e03b20339`), NAMES round 2
(`4e4c614e9`).
SPIKE reported ([measurements.md](measurements.md)); its branch `struct/spike` kept, never merged.

## In progress

- Nothing running. GATE1-APPLY merged (`6bfd20bee`), FIX merged (`09beec547`).

## Next

1. GATE 1 gains NAMES round 2's review questions: `run`'s result (ui's `RunOutcome` or
   `StructResult`, and how origin, gesture, confirm and progress reach a run); the pairs `toolbar`/`canvas-toolbar`,
   `cards`/`card`, `tabs`/`rail-tab`; `scene-row`/`scene-row-part`; the places the lane added.
2. GATE 1, one sheet: the budgets with their fallback triggers; the history bounds (confirmed); the non-JSON params; the
   unused managers (not worth an engine change); the API's shape frozen; `drift/command-group.md`.
3. FIX at the fix point, then FINALIZE: packages.md's slice column, the spike's lists into the designs, the fold-back,
   the record, slice-1's plan.

## Blockers and open questions

- GATE 1's sheet, waiting for the author: [gate-1.md](gate-1.md). SPIKE's timings re-run alone (load 2.1–3.2, spread under 5 %): [measurements.md](measurements.md).

## Followups

Checked at FINALIZE (2026-11-25, at `8ddbc427f`); `packages/struct/TODO.md` does not exist yet, so they stay here for
slice-1's plan, each with the lane that takes it:

| Followup | Still true | Taken by |
|---|---|---|
| `@molstar/ui`: region-view's axe flake not reproduced after FIX's guard; if it returns, keep the failing run's text | yes: no region-view change since; the guard is in `tooltip.ts` | watched by every lane that runs the ui quick lane |
| Validating `mapped`, `conditioned`, color, vector and list params in `@molstar/ui`'s params form | yes: `ParamsFormModel` has `setError` only, no check per type | slice-2, FORMS (one owner of the params form) |
| The seq viewer's size check | yes: "the viewer, default" 1,592.8 kB against < 1,592.0 kB (`packages/seq/_measure/sizes.mjs`) | the orchestrator before slice-1, or a Seq\* lane: trim or lazy-load first, then raise the bound |
| `visual-language.stories.tsx` past the module-size bound (1,286 lines) | yes | slice-2, the first view lane that edits it |
| The mocks' dark stage canvas stays white | yes: no mock changed in slice-0 | slice-2's view lanes (each mock retired by its view) |

## Verify

The scaffold's checks ([../../AGENTS.md](../../AGENTS.md), Checks), after `git add .scaffolds`; green 2026-11-25 at
`6b22a77ec`. The code mocks: `npx tsc -p packages/struct/storybook/tsconfig.json`.
