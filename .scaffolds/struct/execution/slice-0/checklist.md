# Checklist: slice-0

<!-- Stage 0: the plan -->
- [x] GATE 0: the plan agreed, its seven questions answered (the author's words in the tick's commit) (this commit)

<!-- Stage 1: the spike and the now rows (wave 1) -->
- [x] **SPIKE** (report; timings re-run `b4e0af7ba`) (`briefs/spike.md`, strong) the engine wrapped headless and measured; the params, settle sources, bypassing reads and unused managers listed; nothing kept but the report
- [x] **UI-NOW** (`7466a572d`) (`briefs/ui-now.md`, strong) `@molstar/ui`'s **now** rows: `run` with concurrency by effect, the field error, Back, a reactive view title, `ActionFooter`'s disabled reason, the safe inline-HTML parser
- [x] **NAMES** (`03d6368d6`, `dfa92a045`) (`briefs/names.md`, strong, review) the sheet of invented names with a recommendation each, the author's answer, applied to the designs, the code mocks and the Design pages

<!-- Stage 2: what slice-1 imports (wave 2) -->
- [x] **CORE-POLICY** (`briefs/core-policy.md`, fast) `policyAssets`, `AssetPolicy`, `ArchiveLimits` and the zip bounds into `@molstar/core`; Seq\* imports them (3000012dc)
- [x] **QUERIES** (`briefs/queries.md`, fast) Seq\*'s `queries` module into the shared principles package; both manifests (815e4d976)

<!-- The measurements and the gate -->
- [x] **the measurements** (`measurements.md`, `gate-1.md`): the bare engine's startup, heap and bundle recorded in `measurements.md`; `run`'s quick tests; `@molstar/ui`'s, core's and Seq\*'s sizes against the plan
- [x] GATE 1 ("As recommended", `gate-1.md`): the budgets fixed with their fallback triggers; the history bounds; the non-JSON params; skipping managers; the API frozen (`code/api/` and its examples compile)
- [x] **GATE1-APPLY** (`e847d7b9f`) (`briefs/gate1-apply.md`, strong) G1-3 to G1-9 into the designs and the code mocks
- [x] **FIX** (`1d5cec711`) (`briefs/fix.md`, fast) G1-10: the engine's expression default, ui's stale dismiss layer, region-view's axe flake

<!-- Finalize -->
- [x] FINALIZE (`10ff31085`, `f80241481`; slice-1's plan: the next work): the unticked items run, cut or carried; reconcile (packages.md's slice column, the designs' Built notes, the spike branch named); `foldback.md` with the author's decision; the gate; the record; `state.md`'s closing line; slice-1's plan
