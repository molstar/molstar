# Lane CLOSE-BLOBS: the BLOBS thread's close but its review and records

**Model**: strong. **Base**: `6bb577a4f`, in the branch's own checkout. Beside you: REVIEW-BLOBS, which reads only. The
thread is `f8501ef1e..6bb577a4f`: blob surfaces of particle targets made on the GPU, the limits of blob, molecular and
Gaussian levels.

**Read first**: [threads/blobs.md](../threads/blobs.md); [loop.md](../loop.md), Checks; the repository's `AGENTS.md`
(tests, headers, docs); `packages/graphics/_spec/levels-of-detail.md` and `particle-store.md`, the bullets on targets'
surfaces.

**Items**:

1. **The options across their range**, for a list's blob surfaces made on the GPU: the clustering (`clustering`,
   `emeans`, `grid`), ellipsoids and spherical harmonics (past the degree and unregularized: the CPU's), `blobSize` small
   to large, the resolution adjusted and not, quality lowest to high, `lodTolerance` 0 and up, off the page store and on
   it, a structure target and a sites one. What no test holds gets a compact case: every copy drawn, the choice of GPU or
   CPU as expected, no error. One medium sweep, its scene made once, with a quick representative only where a pure rule
   is tested. A bug found: a fix with a test that fails without it, if small and local; else reported.
2. **The specs true**: rules and reasons only, no figure, no history, no scaffold named. What the code now does that
   they do not say or say otherwise: blob targets on the GPU, their grids by the blobs' size, past the limits a coarser
   grid, an incomplete surface not drawn in levels. Stale comments in the files the thread changed too.
3. **The tests the thread reaches**: the files importing a changed module, found by search; at their lanes (quick,
   medium, WebGPU), with counts and exit codes. Then `tsc -b`, `check:workspace`, Biome on changed files.

**How**: at most two test runs at once and no timing beside them; each run under 250 s, split by files. Format only the
files changed. No limit of a device left changed when a test fails. No source names a plan or the scaffold.

**Where**: `packages/graphics`, `packages/plugin/headless`. Not this work folder, `.v6`, the untracked files at the root.
No commit, stage or stash; no network; no process stopped but your own.

**Stop and report** at a copy missing, a public API, a loosened check.

**Report** (under 500 words): by item what was done, the cases and which are new, each bug with the test's failure
without its fix, tests by lane with counts, every file changed, what is not tested.
