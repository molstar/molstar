# Findings: slice-7

| Lane or gate | Merged | Model | Items | Bug | Missing design | Look | Who looked | Notes |
|---|---|---|---|---|---|---|---|---|
| CANVAS, stage 1 | `c61b25d1f` | strong | G12–G17 | 4 | 0 | not looked at (WebGL: no native GL here) | a fresh strong agent | The review found two regressions of G12 (a pick-only object culled on the GPU; a frame's draws skipped), a caller's marking overwritten and old pick depths: fixed in one round, each with a test that fails without its fix. Two of those tests first passed without it and were corrected |
