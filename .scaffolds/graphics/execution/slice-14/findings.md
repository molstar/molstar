# Findings: slice-14

| Source | At | Finding | Done |
|---|---|---|---|
| The timings | the first version | Close up slower than before the levels (1M4X 2.3 → 5.0 ms): thickened sticks drawn far | Until 0.7 and a pixel wide (the author) |
| The first review | the bounds | The CPU cull's grid and `sticksUntil` alone missed the solid spheres | The geometry's own bounds hold them |
| The second review | the bounds | A size theme's change left bounds and grid behind, spacefill's too | Both again with it; a test |
| The author | the least width | Lines are never under a pixel of the target, sticks were (`pixelScale` under 1) | The same limit in both shaders; a test |
| The third review | the second's fixes | Exploded units put back by the bounds' change; mesh and complex spheres left out; a test that passed with a limit too large | The grid alone made again (`updateGrid`); all four visuals; the tests |
| The fourth review | the third's fixes | Bounds kept as a filter let larger atoms in | Compared by the filter too; a test |

## The last gate

- **Pictures**: every scene on the seven profiles, none failed.
- **Medium**: 1,904 passed. **WebGPU**: 1,033 passed; in a run before it, with the workspace's checks at the same time,
  a Struct\* camera test waited over 30 s for the sequence viewer's first load; alone it passed three of three.
- **Quick**: 25,314 passed, 14 failed: the thirteen of Windows and `page-leftovers` (`ui`), by timing: the announcer's
  frame after the last root's end makes its region again (every time with the frame made to come after, never before).
- Types and lint pass but for an untracked file; the workspace's check stops at old files in `lib/`, its other steps
  pass.
