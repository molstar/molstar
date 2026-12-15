# Findings: slice-6

| Lane or gate | Merged | Model | Items | Bug | Missing design | Look | Who looked | Notes |
|---|---|---|---|---|---|---|---|---|
| READERS | `2ac6ad8ec` | strong | C8 | 1 | 0 | none (no view) | a fresh strong agent | A mistake in the call was told as a network failure: found by the review, fixed |
| MATH | `d444bcbb5` | strong | C3–C7 | 1 | 0 | none (no view) | a fresh strong agent | The review found a loop without end from 1e17 cells away, two guards no test held and a slow quick test; fixed in one round. At the merge `SphereGrid` takes a capacity of 0 again, which the round had refused |
