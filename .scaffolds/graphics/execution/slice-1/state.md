# State: slice-1   (updated 2026-12-12, by the orchestrator)

Branch: `claude/upstream-needs-179c8b`   Head: the slice's records commit, after `a6d25efeb`

## Where it stands

Closed. RELEASE built, reviewed and merged on the integration branch; every gate ticked; no fold-back (the author's
word for this run); the followups in `packages/graphics/TODO.md`.

## In progress

Nothing.

## Owners

- page store, sphere raster: the orchestrator (RELEASE), last commit `a6d25efeb`, 2026-12-12.

## Next

None in this folder: `slice-2` is next.

## Followups

- An update interrupted after a reset (a member that fails to build, a cancelled task) keeps `list` and
  `currentProps` of the list before it, so the next update diffs against pages the empty store no longer has
  (`target/paged.ts`, `update`): predates this slice; the store should take the new list's identity at the reset, or
  reset again on the next update.
- The CI WebGPU job runs `webgpu-paged-reset.test.ts` once pushed; whether its software device has 64-bit atomics
  (else the case shows skipped) is unknown here.

## Blockers and open questions

None.

## Verify

`pnpm test:unit packages/graphics/src/repr/particles packages/graphics/src/gl/compute`; the Dawn case with `NODE_PATH`
to a native cache (`loop.md`, Checks); the instance's checks. Green on 2026-12-12.

Closed 2026-12-12: records/slice-1/2026-12-12-the-leak.md
