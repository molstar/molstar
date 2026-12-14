# Findings: slice-1

| Lane or gate | Merged | Model | Items | Bug | Missing design | Look | Who looked | Notes |
|---|---|---|---|---|---|---|---|---|
| READERS | `2ac6ad8ec` | strong | I1, I2, I3 | 2 | 0 | none (no view) | a fresh strong agent | Each test fails on the item's parent. Beside the plan: big-endian maps flipped over their own bytes; the volume server sent 16-bit values as signed bytes. Reviewed whole: nothing serious, six points fixed in one round |
