# Loop: slice-10

Governs [plan.md](plan.md), item by item of [checklist.md](checklist.md). It is [the method's loop](../../../_method/loop.md)
with the graphics instance's rules ([principles](../../principles/README.md): the lighter loop, the checks' scope,
fold-backs on); only what differs or must not be missed is here. Read this file and [state.md](state.md) before every
step.

## Before anything

- **A cold pickup**: read `state.md`, `checklist.md`, `plan.md`; `packages/graphics/_spec/levels-of-detail.md` and
  `particle-store.md`; `git log --oneline -20` on the integration branch.
- **The integration branch** is `graphics/slice-8`, the orchestrator's worktree's; lanes, when a gate picks some,
  branch from it and merge back into it.
- **The content is refined as the work goes** (the author): a gate picks the next items from the plan's candidates and
  adds their lines to the checklist then; the plan's stages after the first are not a commitment.

## Stage 0

- **COMPOSE and TESTBED are the orchestrator's**, in this session, one after the other: COMPOSE's API and its frame
  check first, the testbed built on it. No lanes before GATE 0.
- **What the frame check finds** in today's bands (a hole, a double, a kind that ignores its band, on or off the store)
  is fixed in COMPOSE where it is the bands' own; else it goes to GATE 0 with its figures.
- **The testbed is temporary**: in `apps/viewer` only, nothing in a package's registry; FINALIZE removes it or keeps
  it by the author's word.

## Rules for this work

- **A proof is shown against its regression**: a fix's test run with the fix reverted, the failure named in the
  findings row.
- **A look where something drawn changes**: an image from a Dawn case or the viewer, read by the orchestrator and named
  in the findings; the author looks at each gate.
- **The spec in the change, rules and reasons only**: COMPOSE's into `levels-of-detail.md`; no figure, no history, no
  host.
- **No network**: tests never reach it.

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `packages/*/package.json`, `.v6/changelogs/`, `packages/graphics/TODO.md`, this work folder.

## Checks

A step runs only what shows its own result; an item's close runs what its changes reach: `tsc -b`, the quick lane of
the packages touched, the Dawn files the change exercises (each well short of CI's limit), lint and format on its
files. A gate runs what its stage reached; the full set runs once, at the work's end:

```sh
pnpm test:unit packages/graphics packages/plugin/headless
pnpm test:native -- medium packages/graphics/src/gl/_test
pnpm test:native -- webgpu
npx tsc -b
pnpm lint
pnpm format:check
```

The instance's checks as `../../AGENTS.md` lists them.

## Gates

Each gate: the checks above; the reviews closed; the images and figures to the author; the next items picked.

## Stop and ask the author

- a public API the plan does not name;
- a copy missing at any distance, or a band that leaves pixels undrawn;
- a check loosened, a test deleted without its equivalent;
- an item not on the plan's candidates.

## Finalize

As the method's, with the testbed's fate decided; the work folder stays; `records/slice-10/` gets the record only.
