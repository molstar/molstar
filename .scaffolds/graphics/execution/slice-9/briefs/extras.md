# Lane EXTRAS: a member's stages in several objects, one cull

**Model**: strong. **Base**: `claude/great-swartz-0a87de` at `45a45f37a` or later (`git checkout -B lane/slice-9-extras
claude/great-swartz-0a87de`, then `git log --oneline -1`). The lighter loop applies ([loop.md](../loop.md)). Beside
you: GPU-SURFACE-OFFSET (surfaces' extraction), ORDER (site order, the model), FAST-TESTS (test files): you own the
cull's shaders and the store's culler; do not edit their files.

**Why**: a membrane drawn as spheres near and as a surface far, or a copy's several visuals, must come from one pick
per copy: two objects deciding one boundary draw a copy by neither or by both. Stages are made where wanted and let go,
with the anchor so nothing is ever a hole. This is what `slice-10` (several visuals of a copy) builds on.

**Read**: [design/levels-of-detail.md](../../../design/levels-of-detail.md) §2 ("A level picked once a copy"), §5
(regions, records, a member's record in each object its stages are of), §6 (the anchor, the fallback, stages by wants,
settled); `followups.md`'s "A stage's fallback, really unmade" and the Hi-Z line of REVIEW-CORRECT in `findings.md`.

**First, CORRECT's leftovers** (REVIEW-CORRECT-2), a commit each: `_spec/levels-of-detail.md` §8 states the
offset's clamp (half a cell), closed meshes only and coverage checked after it; `paged-cull.ts`'s `reachesVersion`
bumped only when the reaches change (not every sync); a test pinning coverage after the offset (a level that fails
coverage only before its offset); `getPredictedRadius` scales the member's own reach by the instance scale too.

**Items**, a commit each with a test that fails without it:

1. **Stages in several objects**: a member's stage rows name their object; a copy's pick, once in the cull, writes its
   record in that stage's object; no second cull for a second kind. Dawn: a member with a sphere stage near and a
   surface (or mesh) stage far, each copy drawn by exactly one object at every distance.
2. **The Hi-Z test by the stage's corrected reach**, the occluders as now. Dawn: a coarse sphere poking out from
   behind an occluder is drawn.
3. **The anchor and the fallback, really unmade**: stages made by wants, the nearest level first, let go after the
   1 s cooldown; the anchor made first and never let go; `predictRecords` and `stageRanges` follow `drawnStage`. Dawn:
   no frame with a copy in no region across a make and a let-go.
4. **The measurement**: the cull's time on the GPU with members of two kinds against one; popping on the six
   `webgpu-ladder` scenes against the base; images tinted and not.
5. **The specs**: `levels-of-detail.md` and `particle-store.md`, rules and reasons.

**Where**: a worktree on `lane/slice-9-extras`. Headers: `@author Alexander Rose <alexander.rose@weirdbyte.de>` if
missing, year 2026. Never stage `pnpm-lock.yaml`, `packages/*/package.json`, `.v6/`, `packages/graphics/TODO.md`,
`.scaffolds/`. No network. A file over its size you must grow: split it first, a move-only commit.

**Checks**: only the test files your change reaches, by path; never a whole lane.

**Stop only** for a copy missing at a distance, a public API, a loosened check, or a refused step.

**Report** (under 500 words): commits; proofs and failures without; test files run with exit codes; figures before
and after; images' folder; trade-offs with a recommendation.
