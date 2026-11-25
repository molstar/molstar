# Findings: slice-1

| Lane or gate | Merged | Model | Items | Bug | Missing design | Look | Who looked | Notes |
|---|---|---|---|---|---|---|---|---|
| SIZES | 2026-11-25 (`b9ac59285`) | fast | 3 | — | — | — | the orchestrator (the three size commands on the branch; check:workspace) | 1 ✓ seq default viewer under its bound (1,600 kB, raised with its cause: core's policy and utf8; no trim found); 2 ✓ `packages/ui/_measure/sizes.mjs` (`size` script added by the orchestrator); 3 ✓ `packages/struct/_measure/sizes.mjs` (engine rows 1,031 / 1,266 kB gz; plugin rows wait for CORE, which places its `size` script). Followups: `param-definition` pulls linear algebra, color and zip into every headless host (72 kB); no `_measure` test or tsconfig for the two new folders |
