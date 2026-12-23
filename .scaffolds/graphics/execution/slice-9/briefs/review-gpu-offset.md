# Lane REVIEW-GPU-OFFSET: a fresh review of GPU-SURFACE-OFFSET

**Model**: strong. **Base**: `lane/slice-9-gpu-offset` against `47e7c8731` (`git diff 47e7c8731
lane/slice-9-gpu-offset`). Read only. Bugs and blocking risks first; nits in one closing line.

**Read**: [gpu-surface-offset.md](gpu-surface-offset.md); the diff; `_spec/levels-of-detail.md` §8.

**Items**:

1. **The offset in the extraction**: applied after the transform, along the right normal's sign, on every path
   (arena alone and batched, WebGL atlas); bounds and quantization boxes grown; the finest never moved.
2. **The value**: `lodFinest` set wherever levels are made; the molecular fit capped at half a cell; Gaussian and blob
   none; a hidden param that cannot leak into saved state or merge keys wrongly.
3. **The restated far-target check** in `webgpu-particle-target-levels`: still pins the level drawn, or loosened.
4. **The helpers moved** to `structure/visual/util/surface-levels.ts`: imports one way, the re-exports, the bounds kept
   when vertices move.

**Where**: `git show`, `git diff`, `grep`; no edit, no tests, no network.

**Report** (under 400 words): findings most severe first (severity, file:line, inputs → wrong output, a fix); then
what is sound.
