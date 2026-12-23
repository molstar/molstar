# Lane REVIEW-LADDER: a fresh review of LADDER

**Model**: strong. **Base**: the branch `lane/slice-9-ladder` at `2ea6e43e7`, against its parent `d3c34281f`
(`git diff d3c34281f lane/slice-9-ladder`). Read only: no worktree, no branch, no commit, no edit. Nothing beside you.

**Why**: every lane is reviewed by a fresh strong agent before it merges, given the diff and the design, not the
lane's conclusions.

**Read first**: [design/levels-of-detail.md](../../../design/levels-of-detail.md) §1, §2 (units, bands, the fine bands
under `y₀`, the constants, a level picked once a copy, the spread), §3's "The map by error", §7 (off the store),
Defaults; `packages/graphics/_spec/levels-of-detail.md` as the branch changes it
(`git show lane/slice-9-ladder:packages/graphics/_spec/levels-of-detail.md`); [ladder.md](ladder.md) with its section
"After the author's answers"; the diff.

**Items**:

1. **The ladder**: the CPU function and its WGSL and GLSL twins agree at every boundary (± one ulp), in perspective and
   orthographic views, with the spread and without (WebGL1); `F` and `L` one source each, never written into a buffer
   layout; level counted from the fine bands' start in every place that reads one (both cullers, `copyLevel`, the CPU
   cull, the vertex stages, the raster, the budget's bias `uCoarseBias`, the tint).
2. **Spheres**: each sphere level starts on the first boundary past its error; the fine bands draw stride 1 and nothing
   changes in image there; template copies' coarse levels; the accepted field cost (level 1 at 7.98/D) is the only
   change past the parent's on the sphere paths.
3. **Meshes, tubes, surfaces**: not on this branch (item 4 waits on the author, on another branch): that the branch
   leaves their levels as at the parent, and the assembly scene (a cartoon and surface of one large assembly, no page
   store) measures them as it claims.
4. **Off the store**: an object's at most four ranges from the ladder; a member's map clamped to its fourth stage, the
   last range open, so a copy draws at every distance; the ranges in the merge key (members of other ranges another
   object); a store object taking its first member's ranges until MAP (where that draws wrong, and how much).
5. **The tests**: each new test fails at the parent (say how you checked, or that you did not); the changed
   expectations justified, not loosened past the change; the Dawn case's bounds (frame time from the best of runs; the
   field's popping bound relaxed only by the accepted amount); the four scenes measure what they claim.
6. **What the design says and the code does not**, or the reverse; the spec's numbering and citations.

**Where**: read the repository; run tests only to prove a finding (use `git show` and reason, or say a test is
needed). Never touch the network. Never edit.

**Report** (under 900 words): findings most severe first, each: severity (bug / risk / nit), file:line on the branch,
the failure (inputs → wrong output), a suggested fix; then what you checked and found sound.
