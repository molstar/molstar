# Lane CORESMALL: the small steps of core and the build

**Size**: normal. **Base**: the head the orchestrator gives, on `upstream/coresmall`, in a worktree of its own.

**Goal and design**: `reports/core.md`, steps 1, 6, 7, 8 and 9, each as written there, its claims confirmed by a red test or a
run first. A commit each.

1. **No dependency cycle of any kind**, and `version:check` refuses one. Proof: a planted dev-only cycle; the moved WebGPU
   tests are found by the `webgpu` mode's file search and pass (or skip for the stated reason) here.
2. **An assembly read without its targets skips their sites.** Proof: equal poses and radii; no site arrays made; the time
   on the largest fixture before and after.
3. **A bad NDJSON line is an error with its line number.**
4. **Sheets kept for a DOM test file**: measure one large file first; no gain of a tenth, no change, and say the numbers.
5. **The rule for prebuilt WebAssembly** in the contributing guide, a paragraph.

**Files**: not yours: `packages/core/src/repr`, `packages/seq`, `packages/graphics`. The lock file is yours for item 1 only.
**Checks**: the touched test files, `tsc -b`, `pnpm check:workspace`, `pnpm version:check`, lint and format.
**Report**, under 250 words: commits, proofs, numbers, the changelog text (item 3 is published in v5: how a caller sees it).
