# Lane REVIEW-MAP: a fresh review of MAP

**Model**: strong. **Base**: `lane/slice-9-map` at `0bfd9cd8f` against `3345ce924` (`git diff 3345ce924
lane/slice-9-map`). Read only: no edit, no commit, no checkout. The lighter loop applies (`../loop.md`): bugs and
blocking risks only; nits go in one closing line.

**Read first**: [design/levels-of-detail.md](../../../design/levels-of-detail.md) §5 (the row, range kinds, the stage
table, regions, draws, merges) and §6's fallback; the two specs as the branch changes them; the diff.

**Items**:

1. **The pick**: the WGSL cull and the CPU model (`getPickedStage`) agree for map members and range members, with the
   spread, the split, template copies' three bits and the budget's bias; each copy in exactly one stage's region.
2. **The fallback**: coarser if it may stand in, else finer made, else the anchor; never nothing; the anchor always
   made.
3. **Store objects no longer split by range**: an object's draw lists from `levelsMember`; what a member with fewer or
   other levels draws at each distance; the two changed expectations justified.
4. **The default rows** (none set): the coarser of overlapping ranges where the parent took the finer: where that
   changes an image.
5. **The two Dawn failures** the lane reports as also failing at the parent ("draws targets of several kinds…" 64 >
   48 in `webgpu-particle-slots`, `sphere-raster-split` timing out): from the files at `d3c34281f`, `3345ce924` and the
   branch, say which change made each fail, or that you cannot tell.
6. **Cost**: the member row always two map words, `PagedTableStages` 4, the range members' +7–8 % cull time; anything
   that grows per copy.

**Where**: read the repository (`git show`, `git diff`, `grep`). Never touch the network. Never edit.

**Report** (under 600 words): findings most severe first (severity, file:line, inputs → wrong output, a fix); then
what you found sound.
