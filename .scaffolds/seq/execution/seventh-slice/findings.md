# Findings: seventh-slice

| Lane or gate | Merged | Model | Items | Bug | Missing design | Look | Who looked | Notes |
|---|---|---|---|---|---|---|---|---|
| GATE 1 | 2026-12-10 (`f37cd0894`) | | | 0 | 1 (FOLD's field clashed with `section.collapsed`: renamed `section.folded`, plan Re-plan) | 0 | no mocks (the author) | the drafts folded into structure-syncing, track-groups, layouts |
| LINK | 2026-12-10 (`54c6b2e62`) | strong | 1 ✓ `link-structure.test.ts` and the structure-link stories unchanged, `link-structure.quick.ts` 11,539 B a step before and after; 2 ✓ `link-host.test.ts` (10 tests, each guarantee shown failing by a mutation, EC-141, 167, 169); 3 ✓ viewer spec › Host link and Structure link, the headless entry's test; 4 ✓ `host-link-stories.test.ts` (the twin), `host-link-root.test.ts` | 0 | 0 | at GATE 2 | the orchestrator read the diff | one expectation: Struct*'s headless-entry key list gains `linkHost`; `check:workspace` red in the lane's worktree for an unbuilt asset (not Seq*'s), run at GATE 2 |
