# Loop: slice-1

Governs [plan.md](plan.md), item by item of [checklist.md](checklist.md). It is [the method's loop](../../../_method/loop.md),
the first of this scaffold (no fold-back before it); only what differs or must not be missed is here. Read this file
and [state.md](state.md) before every step.

## Before anything

- **A cold pickup**: read `state.md`, `checklist.md`, `plan.md`, the designs the plan names, `packages/graphics/_spec/`;
  `git log --oneline -20` on the integration branch.
- **The integration branch** is `claude/upstream-needs-179c8b`.

## Lanes at once

One lane, RELEASE. It is small and touches one source file, so the orchestrator runs it itself in the integration
branch's worktree, a commit an item; nothing runs beside it in `packages/graphics`.

## Rules for this slice

- **The lane is reviewed** by a fresh strong agent before its tick, given the diff and the draft, not the lane's
  conclusions; its findings fixed with a test that fails on the fix's parent.
- **A proof is shown against its regression**: each new test is run with the fix reverted, and the failure is recorded
  in the findings row.
- **Dawn is read from the main checkout's native cache** (`NODE_PATH` to its `.cache/native/node_modules`) where this
  worktree has none; whether the Dawn case ran is in the findings row. Nothing is downloaded.
- **The spec in the lane, rules and reasons only**: the sections the designs' `## In the specs` rows name; no figure, no
  history, no host.
- **No look, no mock, no novice pass**: nothing drawn changes.
- **No network**: tests never reach it.

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `packages/*/package.json`, `.v6/changelogs/`, `packages/graphics/TODO.md`, this work folder.

## Checks

At the lane's end and at each gate, from the repository root (`npx tsc -b --force` once at the lane's start):

```sh
pnpm test:unit                     # the whole workspace: graphics' composers
npx tsc -b
pnpm lint
pnpm format:check
pnpm check:workspace
```

The Dawn case: `NODE_PATH=<main checkout>/.cache/native/node_modules pnpm test:medium packages/plugin/headless/src/_test/webgpu-paged-reset.test.ts`.
The instance's checks as `../../AGENTS.md` lists them, on a temporary index.

## Gates

Each gate: the checks above; the review closed; the Dawn count read.

## Stop and ask the author

- a public API the draft does not name;
- a composer's behaviour that changes where no design says;
- a check loosened, a test deleted without its equivalent.

## Finalize

As the method's: the work folder stays; `records/slice-1/` gets the record only.
