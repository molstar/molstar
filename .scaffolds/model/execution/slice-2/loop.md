# Loop: slice-2

Governs [plan.md](plan.md), item by item of [checklist.md](checklist.md). It is [the method's loop](../../../_method/loop.md);
only what differs or must not be missed is here. Read this file and [state.md](state.md) before every step.

## Before anything

- **A cold pickup**: read `state.md`, `checklist.md`, `plan.md`, the designs the plan names, the package's `_spec/`;
  `git log --oneline -20` on the integration branch, which is `claude/upstream-shared-needs-d6b932`.
- **One orchestrator for five works**: io's `slice-1`, model's `slice-2`, core's `slice-6`, graphics' `slice-7`, ui's
  `slice-9`, one integration branch, one pull request. Its message is drafted for the author before anything is pushed.

## Lanes at once

**At most three** across the five works, each the owner of an area: READERS (io, model's formats, core's downloads),
CANVAS (the passes, the images, the headless screenshot), PARTS (ui), MATH (core's geometry, when a place is free). A
lane takes its items in the brief's order, a commit each, and is resumed for its area's next stage while warm; an area
is never split by item. Why: the items read the same code.

## Rules for this work

- **The lane is reviewed whole**, once, by a fresh strong agent given the diff and the plan, not the lane's
  conclusions; one fix round.
- **A proof is shown against its regression**: each new test is run on the item's parent, and the failure is recorded
  in the findings row.
- **Heavy commands one at a time on the machine**, through the orchestrator's lock: a test run, a type check, lint,
  a Dawn case. A lane runs its own folders' tests; the whole quick lane is the gate's.
- **The spec in the lane, rules and reasons only**: no figure, no history, no host.
- **No network**: no install but offline, no download, no push.

## Hot files (the orchestrator's only)

`pnpm-lock.yaml`, `packages/*/package.json`, `.v6/changelogs/`, `.v6/plans/breaking-v6-changes.md`, the packages'
`TODO.md`, the work folders.

## Checks

At a lane's end, its folders' quick and medium tests, `npx tsc -b`, `pnpm lint`, `pnpm format:check`. At each gate also
`pnpm test:unit` whole and `pnpm check:workspace`; the instance's checks as `../../AGENTS.md` lists them.

## Stop and ask the author

- a dependency; a public API the plan does not name; a v5 API broken;
- a composer's behaviour that changes where no design says;
- a check loosened, a test deleted without its equivalent.

## Finalize

As the method's: the work folder stays; `records/slice-2/` gets the record only.
