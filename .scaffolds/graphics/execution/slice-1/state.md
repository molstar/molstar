# State: slice-1   (updated 2026-12-12, by the orchestrator)

Branch: `claude/upstream-needs-179c8b`   Head: the slice's records commit, after `a6d25efeb`

## Where it stands

GATE 0 agreed; RELEASE built, reviewed and merged on the integration branch (no lane branch: the loop runs it in
place); GATE 1 and the measurements ticked. Left: GATE last and FINALIZE (the fold-back needs the author's decision).

## In progress

Nothing.

## Owners

- page store, sphere raster: the orchestrator (RELEASE), last commit `a6d25efeb`, 2026-12-12.

## Next

1. GATE last: the author reads the slice (the changelog entry `.v6/changelogs/graphics-page-store-release.md`).
2. FINALIZE: `foldback.md` with the author's decision; the record; this file's closing line; the followups into
   `packages/graphics/TODO.md`.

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
