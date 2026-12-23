# Loop: slice-9

Governs [plan.md](plan.md), item by item of [checklist.md](checklist.md). It is [the method's loop](../../../_method/loop.md),
with no fold-back this run; only what differs or must not be missed is here. Read this file and [state.md](state.md)
before every step.

## Before anything

- **A cold pickup**: read `state.md`, `checklist.md`, `plan.md`, [drafts/lod-ladder.md](drafts/lod-ladder.md),
  `packages/graphics/_spec/levels-of-detail.md`, `particle-store.md` and `sphere-raster.md`; `git log --oneline -20` on
  the integration branch.
- **The integration branch** is the orchestrator's own (its worktree's); lanes branch from it and merge back into it.
- **Built ahead of Gate 0**: REPRO's colour half, METRIC and SPREAD ran before this loop, in the orchestrator's session
  (`findings.md`). They are reviewed with Stage 1 at GATE 1 as any lane: a fresh agent, the diff and the draft.

## Lanes at once

**Four lanes at once** (the author, at Gate 0: "Accept all, 4 lanes"; §parallelism), and the author alone changes it.
Never two lanes in one file; one lane at a time owns the cull's shaders (`paged-cull.wgsl.ts`, `cell-cull.wgsl.ts`,
the CPU cull in `renderable.ts`).

- **Models**: the strong one for the draft, its reviews, the survey and every lane but METRIC; the fast one for
  METRIC.
- **The survey** before any revision of the draft: what draws today at each level, by path (the page store, the merged
  objects, the CPU cull), a sheet beside compact targets, near and whole; what the draft reuses, adapts or writes.
- **The draft is foundational**: lane → fresh review → revision → fresh re-review of the revision only → a final round
  with no review. A reviewer reads the draft and the survey, never a verdict or this session's reasoning.

## A lighter loop (local, from Stage 2's fix rounds on)

The author: "Overall the method is slow and tends to be too detail oriented at the wrong time. We should at least
ourselves tweak it locally." These override the rules below where they differ:

- **Gates decide direction, not numbers**: constants, layouts and sizes are a lane's to pick and measure against the
  design's rule and bound; the author sees the choice and its figures at the gate.
- **A lane does not stop on a trade-off**: it finishes the rest, puts the contested part on a side branch with its
  figures and a recommendation, and reports. A path within 5 % of the parent's proceeds, flagged. It stops only for a
  copy missing at a distance, a public API, a loosened check, or a step the permission system refuses.
- **One review a lane**, before its merge: bugs fixed in one round, risks and nits to `followups.md` unless the
  reviewer marks them blocking; the fix round is not reviewed again.
- **Questions batched at the gate** unless one blocks a lane; images and figures at the gate, not a lane's end.
- **Short records**: a findings row a lane, a phrase a cell; `state.md` at a merge and a gate; a brief under 400 words,
  pointing at the design's sections, never restating them.
- **Narrow checks, lanes in turn overlapping**: below (Checks; the rule on a lane starting from the one before it).

## Rules for this work

- **A lane in turn may start from the one before it**: its worktree from that lane's branch, rebased on the merge
  (the author: "Both"); its review against that branch.
- **Each lane is reviewed** by a fresh strong agent before its tick, given the diff and the draft, not the lane's
  conclusions; its findings fixed with a test that fails on the fix's parent.
- **A proof is shown against its regression**: each new test is run with its fix reverted, the failure recorded in the
  findings row.
- **A look where something drawn changes**: an image from a Dawn or native GL case, or the viewer with the levels' tint
  (`debugLevels`), read by the orchestrator and named in the findings; the author looks at GATE 1 on.
- **The popping metric** (`getLevelChange`) on a camera path at every lane that draws, beside the image.
- **The spec in the lane, rules and reasons only**: the sections the draft's `## In the specs` rows name; no figure, no
  history, no host.
- **No network**: tests never reach it. **No host** named in the scaffold.

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `packages/*/package.json`, `.v6/changelogs/`, `.v6/plans/gl/lod-ladder.md`,
`packages/graphics/TODO.md`, this work folder.

## Checks

A lane, and its fix round, runs only what its changes reach: `tsc -b`, the quick lane of the packages it touched, the
Dawn and GL suites its change exercises, lint and format on its files (the author: "Make run only what changes reach a
general rule. We can run full tests at the end"). A gate runs what its stage's changes reach, on the merged branch;
the full set below runs once, at the work's end, before the record (the author: "Why run the whole suite so much? It
is overkill."):

```sh
pnpm test:unit packages/graphics packages/plugin/headless
pnpm test:native -- medium packages/graphics/src/gl/_test
pnpm test:native -- webgpu <the lane's level, sphere and store suites>
npx tsc -b
pnpm lint
pnpm format:check
```

The instance's checks as `../../AGENTS.md` lists them, on a temporary index.

## Gates

Each gate: the checks above; the reviews closed; the images and the metric's figures to the author.

## Stop and ask the author

- a public API the draft does not name (Gate 0's question 8);
- a level or a stage drawn where no design says, or a copy missing at any distance;
- a check loosened, a test deleted without its equivalent;
- a decision Gate 0 carried, when a lane reaches it.

## Finalize

As the method's: the work folder stays; `records/slice-9/` gets the record only.
