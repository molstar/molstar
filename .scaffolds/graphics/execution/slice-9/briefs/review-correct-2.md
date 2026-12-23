# Lane REVIEW-CORRECT-2: a fresh review of CORRECT as merged

**Model**: strong. **Base**: the merge `45a45f37a` against `6b6efbc90` (`git diff 6b6efbc90 45a45f37a`), the fix round
`53095751d..124891868` first. Read only. The author asked for a second review ("Review correct again"). Bugs and
blocking risks first; nits in one closing line.

**Read**: [review-correct.md](review-correct.md) and the REVIEW-CORRECT row in [../findings.md](../findings.md) (what
the first review found); [design/levels-of-detail.md](../../../design/levels-of-detail.md) §3; the diff.

**Items**:

1. **The fix round**: each of the first review's findings 1, 2, 3, 5 and 6 fixed as it says, and its test failing
   without the fix; nothing new broken by it (the offset's clamp and closed-mesh test, `coversSurface` after the
   offset, `getPredictedRadius`, the view rows' reach and its cache version).
2. **The whole of CORRECT again**, as a reader who has not seen the first review: the corrected reach, the surface
   offset, the tube scale, the restated tests, what changes off the store.
3. **What the design (§3) now says** against the code.

**Where**: `git show`, `git diff`, `grep`; no edit, no tests, no network.

**Report** (under 500 words): findings most severe first (severity, file:line, inputs → wrong output, a fix); then
what is sound.
