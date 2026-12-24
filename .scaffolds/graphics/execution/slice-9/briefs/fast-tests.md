# Lane FAST-TESTS: the WebGPU tests faster

**Model**: strong. **Base**: `claude/great-swartz-0a87de` at `6b6efbc90` or later (`git checkout -B
lane/slice-9-fast-tests claude/great-swartz-0a87de`, then `git log --oneline -1`). The lighter loop applies
([loop.md](../loop.md)).

**Why**: the author: "Test need to be faster". The WebGPU lane (126 files) takes about 2 minutes on the GPU, 84 % of
it in the tests; lanes wait on these files.

**Read**: `vitest.config.ts` (lanes, workers, `isolate`), `packages/plugin/headless/src/_test/webgpu-module.ts`,
`webgpu-plugin.ts` (the shared context), the repository's AGENTS.md on test lanes.

**Items**:

1. **Measure once**: one run of `pnpm test:native -- webgpu` with a JSON reporter: time a file and a test; where it
   goes (device creation, pipeline compiles, scene builds, read-backs, waits). This is the only whole-lane run.
2. **Fix the slowest** files and helpers, by what wastes time: a device or plugin made again per test, pipelines
   compiled again, fixtures rebuilt per `describe`, frames rendered beyond what a check needs, real waits, large
   canvases. Never drop a check: a test slow by nature keeps a quick representative and moves to medium or heavy
   (AGENTS.md's lanes). A commit each.
3. **Leave alone** the files another lane is changing: those in `git diff 6b6efbc90 lane/slice-9-correct --stat`
   and `lane/slice-9-gpu-offset` (list them at your start and again before each commit); report what they would gain.
4. **Measure again** the files you changed, by path: before and after, a file.

**Where**: a worktree on `lane/slice-9-fast-tests`; test files and test helpers, `vitest.config.ts` if needed. No
library code unless a helper there is the waste (say so). Headers: `@author Alexander Rose
<alexander.rose@weirdbyte.de>` if missing, year 2026. Never stage `pnpm-lock.yaml`, `packages/*/package.json`, `.v6/`,
`.scaffolds/`. No network.

**Stop only** for a loosened or dropped check, or a refused step.

**Report** (under 500 words): the time before and after (the lane, the top files); commits; what each saved; files
left to other lanes and their expected gain.
