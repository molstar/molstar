# Loop: slice-5

Governs `plan.md`, item by item of `checklist.md`. It is [the method's loop](../../../_method/loop.md) (slice-4's
fold-back B1–B8 applied there and in the instance's adaptations), carried from [slice-4's loop](../slice-4/loop.md);
only what differs or must not be missed is here. Read this file and `state.md` before every step.

## Before anything

- **A cold pickup**: read `state.md`, `checklist.md`, `feedback.md` › Categories, `design-transactions.md`;
  `git log --oneline -20 struct-viewer`.
- **The input is `feedback.md`**: a new find goes there under its area, then into a bucket; a lane fixes only its
  buckets' entries.

## Rules carried from slice-4's loop

Two lanes at once; the excludes on every test run
(`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`); the orchestrator makes and
installs each worktree (`git worktree add -b struct/<lane> .claude/worktrees/<lane> struct-viewer`, then
`pnpm -C .claude/worktrees/<lane> install --prefer-offline --frozen-lockfile`); a conflicting merge aborted; no
`git stash`; fixes fit the architecture; one agent in the browser pane at a time; engine changes need the author's word;
v5's fidelity kept; a look bug fixed in its shared pattern; owners resumed while warm; nothing left running; the look
before the fix round, walking the core tasks and driving the gestures; layout in a browser; proven in the composition;
filters include consumers; green is exit 0; a new test red on its parent; mechanical checks before the review; the
review aimed; a lane commits as it goes. Slice-4's "headroom kept" is replaced by its fold-back's B2.

## What slice-4's fold-back adds (the author, 2026-11-30)

- **B1** the merge runs every package that imports a changed one (`packages/extensions` whole, `packages/io` included).
- **B2** mindful of size, not bytes: no trim rounds, no per-lane size reports; budgets are tripwires raised at the merge
  without asking; performance and allocations gate.
- **B3** a check asserts it measured what it claims (the RTL pass's guard is the model).
- **B4** strong reviews for shared patterns and the engine.
- **B5** the orchestrator runs a brief's commands before the lane starts.
- **B6** a flake carries its failing seed.
- **B7** the look reads every new person-facing string.
- **B8** an engine change found mid-slice goes to the agent that found it.

## What this slice adds

- **Bundled lanes**: a lane owns its buckets whole; an entry two lanes touch belongs to the bucket it is sorted in, the
  other lane uses the result after the merge.
- **Mocks before wiring**: a mocked entry is built only after Gate 1 approves its story; the story stays as the
  pattern's reference.
- **Transactions first**: after TX merges, a live edit that does not go through the manager is a review finding.
- **One full layout run per lane**: a lane checks its own stories with `--filter` while it works and runs the full check
  once, at its end; the merge's run is the other. Three lanes and a merge running it at once made a run 25–45 min (the
  author, 2026-11-30: "60m for a layout check?").

## Checks

**Scoped** (from 2026-12-01; the author: "Yes, from now on"; fold-back B1):
`node .scaffolds/struct/execution/merge-checks.mjs` (a lane: against its base; a merge: `--base HEAD^1`). The touched
packages and the viewer's packages that import them, the touched views' layout (a smoke for ui or the shell); the wide
run (`--full`: every package and the full layout sweep) once, at the slice's close. As slice-4's loop's otherwise, with
`--findings .scaffolds/struct/execution/slice-5/findings.md`; the ui `test:perf` (the transaction bench) at each merge
on TX's path, alone, on a quiet machine (`uptime` under 3).

## Finalize

As the method's: the work folder stays; `records/slice-5/` gets the record only; the next plan is slice-6's.
