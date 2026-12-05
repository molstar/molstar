# Loop: slice-6

Governs `plan.md`, item by item of `checklist.md`. It is [the method's loop](../../../_method/loop.md) (slice-5's
fold-back B1–B6 merged there and in the principles, 2026-12-01), carried from [slice-5's loop](../slice-5/loop.md); only
what differs or must not be missed is here. Read this file and `state.md` before every step.

## Before anything

- **A cold pickup**: read `state.md`, `checklist.md`, `plan.md`, slice-5's `review.md`; `git log --oneline -20
  struct-viewer`.
- **The input is slice-5's `review.md`**: each entry is owned by one lane (the plan's tables); a new find from the
  author goes into this folder's `review.md` (where, saw, expected, severity, a screenshot path), never fixed on the way.

## Rules carried from slice-5's loop

Two lanes at once (TESTS alone); the excludes on every test run
(`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`); the orchestrator makes and
installs each worktree (`git worktree add -b struct/<lane> .claude/worktrees/<lane> struct-viewer`, then
`pnpm -C .claude/worktrees/<lane> install --prefer-offline --frozen-lockfile`); a conflicting merge aborted; no
`git stash`; fixes fit the architecture; one agent in the browser pane at a time, each lane in its own tab; engine
changes need the author's word; v5's fidelity kept; a look bug fixed in its shared pattern; owners resumed while warm;
nothing left running; a lane commits as it goes; bundled lanes own their entries whole; transactions are the UI's source
of truth (a live edit outside the manager is a review finding).

## What slice-5's fold-back adds (merged 2026-12-01)

- **B1 tests replace, not pile up** (§tests-replace): a one-bug test extends its behaviour's contract test or goes at
  the merge; a lane's scaffold tests never outlive it; the quick lane's time is recorded at each merge.
- **B2 screenshots never committed**: shots go under this folder's `shots/` (ignored); never `git add -f`.
- **B3 the look uses the controls**: a look item names its controls, and the look uses each in a fresh tab of the built
  app; reading the code or the tests never proves one. Snapshots' row selection and Play were "done" in slice-5 and
  broken.
- **B4 settings as set** (§settings-as-set): a configured value is drawn as set; an adaptation is an option. A review
  finding when broken.
- **B5 late parts read now** (§late-parts-read-now): a lazily loaded view or form reads the current value first, then
  its changes; a picker lists the catalog.
- **B6 a review gate keeps a file** (Gate 1 and the close).

## What this slice adds

- **TESTS first, alone**: no other lane starts until TESTS merges, so every later lane runs under the budget.
- **The quick lane's budget**: Struct* and Seq* (next) under 30 s wall together, one package under 10 s, measured on the
  merged tree at each merge (`merge-checks.mjs` prints it); a lane over it moves or fixes its slow tests before review.
- **Extensions keep their Prism parts**: a lane porting a Prism-tied extension (anvil, model-export, kinemage, zenodo
  and any with a `prism-*` export) leaves the Prism part as it is; slice-7 deletes it.
- **No stand-in for the sequence loci**: unobserved residues get no hover, label or selection in this slice (the
  author: "this means no hover event for unobserved residues yet").
- **The state server stays out**: no lane adds a state server feature to the viewer (the author: "we don't support the
  "state server" for struct viewer for now").

## Checks

`node .scaffolds/struct/execution/merge-checks.mjs` (a lane: against its base; a merge: `--base HEAD^1`), with
`--findings .scaffolds/struct/execution/slice-6/findings.md` where the slice-4 checks take it; `--full` once, at the
slice's close. No layout check (TESTS removes it; the author, 2026-12-01: "the layout checks in the current form were an
overreaction and should have just been an one-off run to fix things"): a view's layout is proven by the look, at both
widths and themes, controls used (B3). The perf tiers (ui `test:perf`, struct-plugin `test:perf` and
`hover.quick`) when a lane touches their paths, alone, on a quiet machine (`uptime` under 3).

## Finalize

As the method's: the work folder stays; `records/slice-6/` gets the record only; the next plan is slice-7's (Prism, `packages/ai`
and `packages/sequences` removed).
