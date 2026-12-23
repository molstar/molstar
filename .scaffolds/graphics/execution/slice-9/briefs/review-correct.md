# Lane REVIEW-CORRECT: a fresh review of CORRECT

**Model**: strong. **Base**: `lane/slice-9-correct` against `6b6efbc90` (`git diff 6b6efbc90 lane/slice-9-correct`).
Read only. The lighter loop applies ([loop.md](../loop.md)): bugs and blocking risks only; nits in one closing line.

**Read**: [design/levels-of-detail.md](../../../design/levels-of-detail.md) §3 (size corrections, the corrected
reach), §5; [correct.md](correct.md); the diff.

**Items**:

1. **The corrected reach**: the stage picked by the member's reach, then the frustum, clips and raster size test by
   the stage's; pages padded by the largest stage reach; the CPU's predictions agree with the GPU; nothing culled that
   draws, nothing drawn that the reach excludes.
2. **Surfaces**: the offset `(V_finest − V_level) / A_level` along normals: sign, normals' orientation, bounds grown,
   thin parts (no self-intersection drawn wrong), memory and load time.
3. **Tubes**: the mean-width scale against the finest drawn; caps, strips, the far level untouched.
4. **The three restated expectations**: justified, not loosened past the change.
5. **What changes for a non-managed structure** (a cartoon or surface off the store).

**Where**: `git show`, `git diff`, `grep`; no edit, no network.

**Report** (under 500 words): findings most severe first (severity, file:line, inputs → wrong output, a fix); then
what is sound.
