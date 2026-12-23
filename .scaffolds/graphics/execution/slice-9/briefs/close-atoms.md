# Lane CLOSE-ATOMS: the ATOMS thread's close but its records

**Model**: strong. **Base**: the branch's own checkout after CLOSE-BLOBS, whose changes may be uncommitted there: kept,
never reverted. The thread is `1560d19ec`, `d1f29734f` and `6867e158c`: a pack's atoms read on the GPU by surfaces, a
target's points measured once, a layout's dimension kept in packs.

**Read first**: [threads/atoms.md](../threads/atoms.md); [loop.md](../loop.md), Checks; the repository's `AGENTS.md`;
`packages/graphics/_spec/particle-store.md`'s bullets on a pack's atoms.

**Items**:

1. **The review's findings** (REVIEW-ATOMS, given with this brief): bugs and blocking risks fixed, each with a test that
   fails without its fix; what does not hold answered with why; the rest left for the followups.
2. **The options across their range**, for targets read from a pack: molecular surfaces by probe radius (small to
   large), resolution and quality lowest to high, `lodTolerance` 0 and up, off the page store and on it; a target of one
   atom, of two, of many types. Packed against gathered on the CPU: the same counts. What no test holds gets a compact
   case; blob and Gaussian surfaces only where CLOSE-BLOBS' sweep leaves a gap.
3. **The specs true**: rules and reasons only, no figure, no history, no scaffold named; stale comments in the files the
   thread changed.
4. **The tests the thread reaches**: the files importing a changed module, found by search; at their lanes (quick,
   medium, WebGPU), with counts and exit codes. Then `tsc -b`, `check:workspace`, Biome on changed files.

**Not**: one copy of the atoms for several representations (put off by the author); sites not quantized.

**How**: at most two test runs at once and no timing beside them; each run under 250 s, split by files. Format only the
files changed. No source names a plan or the scaffold.

**Where**: `packages/graphics`, `packages/model`, `packages/plugin/headless`, `packages/core` where a finding needs it.
Not this work folder, `.v6`, the untracked files at the root. No commit, stage or stash; no network.

**Stop and report** at a copy missing, a public API, a loosened check.

**Report** (under 500 words): by item what was done, each fix with its test's failure without it, tests by lane with
counts, every file changed, what is not tested.
