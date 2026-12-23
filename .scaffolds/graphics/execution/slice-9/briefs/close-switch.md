# Lane CLOSE-SWITCH: the SWITCH thread's close but its records

**Model**: strong. **Base**: the branch's own checkout after CLOSE-ATOMS, whose changes may be uncommitted there: kept,
never reverted. The thread's commits are listed in [its review's brief](review-switch.md).

**Read first**: [threads/switch.md](../threads/switch.md); [loop.md](../loop.md), Checks; the repository's `AGENTS.md`;
`packages/graphics/_spec/particle-store.md` (turns, the regions' room) and `sphere-raster.md`.

**Items**:

1. **The review's findings** (REVIEW-SWITCH, given with this brief): bugs and blocking risks fixed, each with a test that
   fails without its fix; what does not hold answered with why; the rest left for the followups.
2. **The switch across its range**: spheres to and from each surface (Gaussian, molecular, blob), between surfaces, off
   the page store and on it, a list of structures and one of sites, a switch made during another's turns. Every copy
   drawn in each frame between, nothing held after. What no test holds gets a compact case in the switch's test file.
3. **The specs true**: rules and reasons only, no figure, no history, no scaffold named; stale comments in the files the
   thread changed.
4. **The tests the thread reaches**: the files importing a changed module, found by search; at their lanes (quick,
   medium, WebGPU), with counts and exit codes. Then `tsc -b`, `check:workspace`, Biome on changed files.

**Not**: poses, colors or atoms shared between representations; a representation a copy (both put off by the author).

**How**: at most two test runs at once and no timing beside them; each run under 250 s, split by files. Format only the
files changed. No source names a plan or the scaffold.

**Where**: `packages/graphics`, `packages/plugin/headless`. Not this work folder, `.v6`, the untracked files at the root.
No commit, stage or stash; no network.

**Stop and report** at a copy missing that a small local fix does not cure, a public API, a loosened check.

**Report** (under 500 words): by item what was done, each fix with its test's failure without it, tests by lane with
counts, every file changed, what is not tested.
