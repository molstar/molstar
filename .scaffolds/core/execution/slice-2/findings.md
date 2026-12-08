# Findings: slice-2

| Lane or gate | Date (commit) | Model; review | Items and their proof | Found | Missing design | Look | Found by | Measured |
|---|---|---|---|---|---|---|---|---|
| SPLIT | 2026-12-08 (9b01a17f0) | strong (Opus); review strong (Opus) | `patch/refs.ts` (983) as `refs.ts` 138, `ref-pass.ts` 397, `ref-index.ts` 483; all 49 declarations moved verbatim (by the compiler's declarations), no cycle, the public entry unchanged, the tests changed in their imports only; the workspace's quick lane, `tsc -b`, lint, `file-size` with no note | 0 must-fix, 0 should-fix, 1 nit (atoms.md's path, fixed) | 0 | — | the review | |
