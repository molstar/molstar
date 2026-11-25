# Lane FINALIZE: slice-0's reconcile and fold-back draft

**Model**: strong. **Base**: `struct-viewer` at the orchestrator's head (`git reset --hard struct-viewer` first). Branch
`struct/finalize`. Alone. Never stage or commit on the main checkout.

**Why**: the method's Finalize, steps 1 and 2 (`.scaffolds/_method/loop.md`, Finalize; `_method/foldback.md`). The
record, the closing line and slice-1's plan are the orchestrator's, after the author decides the fold-back.

**Read first**: this folder (`plan.md` with its Re-plan lines, `checklist.md`, `findings.md`, `state.md`,
`measurements.md`, `gate-1.md`, `names.md`, `drift/`); `../foundations/slicing.md` (the slices); the previous
fold-back `../foundations/foldback.md` (its form and its rules B1–B7, to check against this work); `git log
--first-parent 2d9f0e5ee~30..struct-viewer` for the merges; the designs in `../../design/`.

**Items**, a commit at each:

1. **Reconcile** (loop.md, Finalize 1):
   - `packages.md`'s slice column rewritten to `slicing.md`'s slices (`slice-0` … `slice-4`); each `@molstar/ui` row
     built in slice-0 marked built with its merge (UI-NOW `5f5d2a01c`; FIX `09beec547`).
   - The spike's lists into the designs where they belong, each cited by the design's words, not by this folder:
     settle sources (the counters needed: task manager, engine commands, focus representation, volume streaming,
     scheduled immediates and timers, a frame's draw request) and the reads that bypass the asset manager
     (`measurements.md`) into the design that owns settling and the one that owns the asset policy; the ref ↔ id
     bijection into session.md.
   - `drift/` emptied: `command-group.md` is resolved by GATE 1 (G1-5, designed in commands.md): delete it, and say in
     the report where its outcome lives.
   - The followups in `state.md` checked: each still true, kept for slice-1's plan or `packages/struct/TODO.md` if that
     exists (it does not yet: keep them in state.md).
2. **Fold-back draft**: `foldback.md` in this folder, the `_method/foldback.md` form: what each lane, review and gate
   found by kind (the findings table is the source); what this work taught, each item "Proposed / Why / Where" with
   its code (P, D, S, C, L); the earlier fold-back's rules checked against this work; not proposed; the self-check;
   the questions for the author. Candidates you must weigh (keep only what the evidence holds): lanes cut from a stale
   base (three lanes branched from `ff0e8670a` and reset by hand); test flakes by shared module state found only by
   repeated full runs; a strong review found a blocking type bug in each of three design or API lanes; the orchestrator
   measuring what a plan's table lists and no lane owned (`@molstar/ui`'s growth); a gate sheet that ends each item
   in a recommendation answered in one line again.

**How**: terse, a rule and its reason, tables over prose; never name the earlier Mol\* viewers; a rewrite keeps its
identifiers.

**Checks**: `git add` your paths, then `node .scaffolds/_method/_checks/links.ts` and, with `--instance
.scaffolds/struct`, `designs-in-specs.ts`, `no-design-citations.ts`, `defaults-designed.ts`, `file-size.ts`,
`closed-work.ts`; `npx tsc -p packages/struct/storybook/tsconfig.json` if a code mock changed.

**Report** (under 400 words): commits; what reconcile moved and where; the fold-back's items in a line each; the
questions for the author.
