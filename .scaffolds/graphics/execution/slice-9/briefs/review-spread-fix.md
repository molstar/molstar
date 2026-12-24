# Lane REVIEW-SPREAD-FIX: a fresh review of SPREAD-FIX

**Model**: strong. **Base**: the branch `lane/slice-9-spread-fix` against its parent `321925043`
(`git diff 321925043 lane/slice-9-spread-fix`). Read only: no worktree, no branch, no commit, no edit. Beside you:
REVIEW-STRIDES (read only).

**Why**: every lane is reviewed by a fresh strong agent before it merges, given the diff and the design, not the
lane's conclusions. SPREAD-FIX answers an earlier review of the spread (findings.md, the REVIEW-AHEAD row: read the row's
findings, not SPREAD-FIX's own row).

**Read first**: [design/levels-of-detail.md](../../../design/levels-of-detail.md) §2 and §6;
`packages/graphics/_spec/levels-of-detail.md` §1; [findings.md](../findings.md), the REVIEW-AHEAD row; the diff.

**Items**:

1. **Each earlier finding closed**: for each of REVIEW-AHEAD's bugs and risks the branch claims to fix, whether it does,
   in every path (WebGPU and WebGL2, merged and store, raster and impostors, posed and plain, instance storage).
2. **New holes**: an instance drawn by neither level or by both at full strength; the CPU record predictions
   (`merged-culler.ts`, `merged-paged-culler.ts`) against the kernels; the entry cap's rollback (lists restored
   exactly); the split keyed by the copy against `copyLevel`; the raster's size clamps; the near shift under
   `freezeLevels` (`getPlanesApart`, the group's view taken as the identity).
3. **The tests**: each new test fails at the parent (say how you checked); each changed expectation justified, not
   loosened past the change; the metric's control tolerance.
4. **Cost**: the per-instance hashing from written rows (chunks of 256) at every transform change; the entry cap's
   work; anything on a frame's path.
5. **What the design says and the code does not**, or the reverse.

**Where**: read the repository with `git show` and `git diff`; no checkout. Never touch the network. Never edit.

**Report** (under 900 words): findings most severe first, each: severity (bug / risk / nit), file:line on the branch,
the failure (inputs → wrong output), a suggested fix; then what you checked and found sound.
