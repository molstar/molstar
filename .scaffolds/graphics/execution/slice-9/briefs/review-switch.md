# Lane REVIEW-SWITCH: a fresh review of the SWITCH thread as committed

**Model**: strong. **Base**: seven commits, each by `git show`: `924174484` and `072a10764`, `d94dc7d9d` (the sphere
raster's chunks: room for the first frame, a copy short of it drawn coarser), `8b3235bf1` (spheres' lists sized by what
views draw), `73a795193` (spheres made in turns, replaced surfaces kept till not drawn), `d1f968f6d` (arenas grown once),
`660633dc9` (culling's records drawn one by one). Judged by how the code stands at `6bb577a4f`. Read only, by committed
content: another lane edits the checkout. Bugs and blocking risks first; nits in one closing line.

**Read**: [threads/switch.md](../threads/switch.md), its "Built" parts as claims to test;
`packages/graphics/_spec/particle-store.md` (turns, the regions' room) and `sphere-raster.md`.

**Items**:

1. **No copy missing, not for a frame**: the chunks' kept room and the regions' (the first frame, a jump, the second
   phase, the ghost, several views in one frame, a resize); an overflow of the counters; a shortage read back by a view
   that then stops. The gap the thread names: many copies drawn at two levels at once in a first frame, and chunks past
   the device's largest buffer: what is drawn then, and how large a scene meets it.
2. **Turns**: a list updated, its target or type changed, hidden or destroyed between turns; a turn failing; what was
   replaced returned once, after its last draw, also when the canvas draws no more frames.
3. **The arena grown once** (`expectVertexArenaSurfaces`): an announced surface never made leaves no demand behind; past
   the buffer limit; memory refused.
4. **Records one by one**: the same draws as before, the recorded bundles and statistics too.
5. **The tests**: each proves its name (fails without its change), no limit left changed when one fails, no open-ended
   loop, nothing slow in the quick lane.

**Where**: `git show`, `git grep`; no edit, no tests, no network.

**Report** (under 600 words): findings most severe first (severity, file:line, inputs → wrong output, a fix), each
confirmed by its whole path or only suspected; then what is sound.
