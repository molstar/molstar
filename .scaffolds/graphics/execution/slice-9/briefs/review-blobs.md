# Lane REVIEW-BLOBS: a fresh review of the BLOBS thread as committed

**Model**: strong. **Base**: `git diff f8501ef1e 6bb577a4f` (blob surfaces read packed atoms; those of particle targets
made on the GPU in levels; blob, molecular and Gaussian levels past the GPU's limits). Read only, by committed content
(`git show 6bb577a4f:<path>`): another lane edits the checkout. Bugs and blocking risks first; nits in one closing line.

**Read**: [threads/blobs.md](../threads/blobs.md)'s Question, Steps and Decisions, as claims to test;
`packages/graphics/_spec/particle-store.md` and `levels-of-detail.md` on targets' surfaces; the diff.

**Items**:

1. **No copy missing, not for a frame**: a level empty, too small for its grid, past a limit, incomplete or failing; a
   level that never becomes ready (`LevelsOnDemandKind.isWhole`): asked for again without end, its memory held, the
   finer ones with it; the octahedron in its place, off the store and on it, a structure's units too.
2. **Past the limits**: the fit told before (`getBlobSurfaceGpuResolution`, its bound on the radius) against what is
   made; the retry at coarser grids, alone and in a batch; what is kept as unfit and when it is told again; surfaces
   made and then leaked; the CPU taking over in an update, the octahedra meanwhile.
3. **Packed atoms**: origin, scale, radii and group indices of a segment in a stack; a batch's kinds never mixed; the
   atoms' store let go and made again, a context lost.
4. **The grids of the levels**: one count and order for every target of a list, so that they merge; a prop changed
   (`blobSize`, resolution, quality) makes again what it reaches and nothing else.
5. **The tests**: each proves its name (fails without its change), no limit left changed when one fails, no open-ended
   loop, nothing slow in the quick lane.

**Where**: `git show`, `git diff`, `grep`; no edit, no tests, no network.

**Report** (under 600 words): findings most severe first (severity, file:line, inputs → wrong output, a fix); then what
is sound.
