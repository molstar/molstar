# State: slice-0   (updated 2026-11-25, by the orchestrator)

Branch: `struct-viewer`   Head: `6b22a77ec`

## Where it stands

Gate 0 answered (the API's high-level shape frozen at GATE 1; small amendments as needs arise). Merged: QUERIES
(`5aeebb554`), NAMES round 1 (`0afc514a6`), CORE-POLICY (`90f9ef153`), UI-NOW (`5f5d2a01c`, closed in `6b22a77ec`).
SPIKE reported ([measurements.md](measurements.md)); its branch `struct/spike` kept, never merged.

## In progress

- NAMES round 2 (`struct/names-2`, strong): the author's "As recommended" applied to the designs, the code mocks and
  `code.mdx`; drift note 1 (`group`) left for GATE 1.
- NAMES round 2's fix round: the strong review's blocking item (the typed `run` never picked) and six should-fix.
  UI-FLAKE merged (`e03b20339`).

## Next

1. Merge NAMES round 2 after its fix round. GATE 1 gains the review's questions: `run`'s result (ui's `RunOutcome` or
   `StructResult`, and how origin, gesture, confirm and progress reach a run); the pairs `toolbar`/`canvas-toolbar`,
   `cards`/`card`, `tabs`/`rail-tab`; `scene-row`/`scene-row-part`; the places the lane added.
2. SPIKE's timings re-run alone on a quiet machine (load under 2); [measurements.md](measurements.md) updated.
3. GATE 1, one sheet: the budgets with their fallback triggers; the history bounds (confirmed); the non-JSON params; the
   unused managers (not worth an engine change); the API's shape frozen; `drift/command-group.md`.
4. FIX at the fix point, then FINALIZE: packages.md's slice column, the spike's lists into the designs, the fold-back,
   the record, slice-1's plan.

## Blockers and open questions

- GATE 1's sheet (after NAMES round 2 and the quiet re-run).

## Followups

- `@molstar/ui`: region-view's axe test fails on `aria-tooltip-name` under load (the shell's tooltip shown during a
  slow axe run, suspected); a dismiss layer whose element is gone still claims keys (the app too).
- Validating `mapped`, `conditioned`, color, vector and list params in `@molstar/ui`'s params form.
- The seq viewer's size check (1 kB over at CORE-POLICY's base).
- `visual-language.stories.tsx` past the module-size bound (1,286 lines).
- The mocks' dark stage canvas stays white.

## Verify

The scaffold's checks ([../../AGENTS.md](../../AGENTS.md), Checks), after `git add .scaffolds`; green 2026-11-25 at
`6b22a77ec`. The code mocks: `npx tsc -p packages/struct/storybook/tsconfig.json`.
