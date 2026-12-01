# State: slice-0   (updated 2026-11-25, by the orchestrator)

Branch: `struct-viewer`   Head: `f80241481`

## Where it stands

Every lane merged: QUERIES (`815e4d976`), NAMES (`03d6368d6`, `dfa92a045`), CORE-POLICY (`3000012dc`), UI-NOW
(`7466a572d`), UI-FLAKE (`7bd086581`), FIX (`1d5cec711`), GATE1-APPLY (`e847d7b9f`), FINALIZE (`10ff31085`). SPIKE
reported ([measurements.md](measurements.md)); `struct/spike` parked. GATE 1 answered "As recommended"; the fold-back
merged ("Merge all", `f80241481`).

## Next

slice-1's plan (the next work): its first lane `group` and `run`'s additions on `@molstar/ui`'s manager; the seq size
check given an owner at its fix point (B5); a size command for `@molstar/ui` (B4).

## Followups

Checked at FINALIZE (2026-11-25, at `f8dabcd5c`); `packages/struct/TODO.md` does not exist yet, so they stay here for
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
`f80241481`. The code mocks: `npx tsc -p packages/struct/storybook/tsconfig.json`.

Closed 2026-11-25: [records/slice-0/2026-11-25-slice-0.md](../../records/slice-0/2026-11-25-slice-0.md)
