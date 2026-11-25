# Findings: slice-0

| Lane or gate | Merged | Model | Items | Bug | Missing design | Look | Who looked | Notes |
|---|---|---|---|---|---|---|---|---|
| QUERIES | 2026-11-25 (`5aeebb554`) | fast | 4 | — | — | — | review (fast), the orchestrator's checks | 1 ✓ moved with history (`git mv`), links green; 2 ✓ the package's Modules row; 3 ✓ both manifests; 4 ✓ upstream proposal (in the merge's lane report). Review: 3 should-fix (the patterns' status: directional until hardened; provenance in the manifests only; two stale AGENTS lines), fixed. Beyond the brief: `sketch-patterns/` → `bootstrap-patterns/` (the package's check requires it) |
| NAMES (round 1) | 2026-11-25 (`0afc514a6`) | strong (review) | 1 | — | 4 design questions | — | the author ("As recommended") | 677 names checked, 125 invented exports listed, 13 renames; round 2 after UI-NOW |
