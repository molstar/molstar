# Fold-back: what slice-5 taught (draft, for the author)

Started during the author's review (`review.md`); completed at FINALIZE. Each proposed change is one item the author
decides: "Proposed: … Why: … Where: …". Where to: **P** principles, **D** a design, **S** a package `_spec`, **C** a
check, **L** the next loop file (and `_method/`).

## B. What this work taught

1. **Tests stay fast: checks scoped, time budgeted, tests replaced, pruned each slice.** (P, L, C)
   - The author, 2026-12-01: "what i am alluding to too are the 30m-1h test runs we had during the development of this.
     this just slows things down too much and it always happens... we always end up in this place where we just keep
     accumulating tests and then the development slows to a crawl"; "this should end up in foldback for this slice too."
   - Why: slice-5's merge checks ran every package's tests (core, plugin, io, ui, extensions, struct, the app), the
     medium lane, both tsc passes, the build and the full layout sweep (~21 min, 915 pages), once in each lane and again
     at the merge, with three lanes contending: 30–60 min a run. Every lane added failing-first and regression tests;
     none removed any. The filter `packages/seq` also ran the old Seq* (`packages/sequences`, ~3.7k tests), which the
     viewer doesn't use. Slice-4's B1 ("a merge runs every package that imports a changed one") widened the runs
     further; it stays right for correctness, but only with the scoping below.
   - Measured (2026-12-01): Struct* quick lane 2,243 tests, 29 s wall; Seq* 8.6k tests, 36 s wall (both trees); the
     layout sweep ~21 min.
   - Proposed:
     - **Scoped checks** (L, C) — **applied from 2026-12-01** (the author: "Yes, from now on";
       `execution/merge-checks.mjs`, `loop.md` › Checks): a lane runs its touched packages and their importers (slice-4
       B1) and `--filter`s the touched views; the merge reruns what the lane's diff touches; the wide run (every
       package, the full layout sweep) once, at a slice's close. The old Seq* only when touched.
     - **A time budget** (C): the quick lane's wall time for Struct* and Seq* (next) under 30 s, one package under 10 s;
       measured at each merge and recorded as the sizes are; a breach is a finding.
     - **Tests replace, not pile up** (P, L): a one-bug test extends its behaviour's contract test (citing the spec
       section) or is deleted at the merge's review; a lane's scaffold tests and debug files never outlive its merge.
     - **Dev-time tiers** (L): perf, heap, scaling and the full layout sweep run when their code is touched and at a
       slice's close, never every merge.
     - **A prune at every slice's close** (L): each test file classified (contract, folded regression, scaffold, slow by
       waste, slow by nature) and acted on; slice-5's own prune is `review.md` › The test suites.
   - Where: `_method/` and the next loop file; the merge-check script; `principles` (the tests' rule); memory
     `tests-stay-fast`.

2. **Development screenshots never become history.** (L, C)
   - The author, 2026-12-01: "we should purge .scaffolds/struct/execution/slice-5/shots and other screenshots from git.
     we don't want temp development screenshots to be permanent record for anyone who clones this."
   - Why: 133 screenshots (~10 MB) committed under `.scaffolds/` (slice-5's review and feedback, foundations'
     references), each kept by every clone once on master.
   - Proposed: screenshots live in an ignored folder (`.scaffolds/**/shots/` in `.gitignore`), referenced by path from
     the notes; removed from the branch before its squash merge; the branch never pushed while they are in its history
     (a PR's head ref keeps the commits). Where: `.gitignore`, the method's notes rule, the finalize step.
