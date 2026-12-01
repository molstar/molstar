# Plan: slice-8

Work id `slice-8`. Written at slice-7's close (draft, for the author). The author, 2026-12-01: "we can finalize this
slice and do the remove, and then we do slice 8 with one more review and final fixes"; earlier: "then we can do pollish
slice 8 if needed or we leave it for next PR".

The input: slice-7's record, Struct*'s TODO (`packages/struct/TODO.md`), `design/edge-cases.md` › Outcome (233 tested,
28 untested, 36 not built, 2 dropped), slice-6's and slice-7's `findings.md` Open columns. The loop is slice-7's.

## Where this is heading

| Work | Milestone | In one line |
|---|---|---|
| slice-1 … slice-7 | the plugin, the views, all 12 extensions, hosts, docs; Prism removed; Seq* renamed | built |
| **slice-8** (this) | the last review and fixes | the author's look and a fresh strong review over the whole viewer; the open items below sorted into fix, TODO or drop; the fixes; then the PR |

## Stages

1. **REVIEW** (two in parallel, read-only):
   - **The author's look** at the whole viewer (the built app, `pnpm deploy:local`'s `struct/`), collected as Gate 1
     was ("collect it, there will be more").
   - **A fresh strong review** of the whole of Struct* (`packages/struct/*`, `apps/struct-viewer`) against its specs and
     v5: correctness, v5 fidelity (every v5 action, param and default reachable), the shared `@molstar/ui` patterns,
     dead code, specs that no longer say what the code does. Findings ranked; each with how it was confirmed.
2. **SORT** (the orchestrator, then the author at Gate 1): every finding and every open item below goes to **fix**
   (this slice), **TODO** (named, later) or **drop**, one line each.
3. **FIX lanes**: by area, two at most at a time (the fold-back's rule), each with a fresh review and the
   orchestrator's look; the hot files in the lane's own commit; budgets raised in `budgets.json`.
4. **CLOSE**: the wide run on a quiet machine (`merge-checks.mjs --full`), MEASURE's numbers again (sizes, perf, the
   quick lane's time), the record; then the PR to `master` (the author's word for the push).

## Open items going into SORT

- **Edge cases** (MEASURE, slice-6): 36 not built with no owner (Struct*'s TODO lists them), 28 untested, and the
  doubtful ones (EC-332/333 swapped in `log.test.ts`, EC-327's numbering, EC-165 and EC-340 dropped against their rows,
  config read by nothing: EC-269, 316, 317, 325; `context-lost` never emitted: EC-247).
- **Tests**: the recurring single quick-lane failure under the full run, green on rerun (REMOVE's and RENAME's merges:
  find it, fix it); the ~40 counted waits left (`testing/rules.md`: wait on conditions).
- **`@molstar/ui`'s `typecheck:storybook`**: 16 errors from before slice-7, never in CI (fix, and add it to CI).
- **Struct*'s TODO, carried**: a lazy part's settings; stub-declared representations; Sequence's EC-349; SEL and
  BEHAVIORS-CODE followups. The author's calls already made stay: PDB model export later, no state server.
- **Not code**: the remote `seq-dev/struct-viewer` still holds the purged images (a force push: the author's word, "Not
  now"); the particle-tiles benchmark not run on a pack (none in `.benchmark/`).

## Fix lanes (proposed at SORT)

Two at a time, by the files they touch; each with a fresh review and the orchestrator's look.

| Stage | Lane | Model | What (`review.md` › Sort) |
|---|---|---|---|
| A | **UI-3** | strong | A4, A5, A7, A8, A9, R10: shared `@molstar/ui` patterns (the section row, the fixed split, a row's async state, a list's row actions, docs' code wrap, `rovingFocus`) and every view on them; the viewer spec's Inspector |
| A | **V5-3** | strong | R2, R3, R4, R5, R9: v5's params, queries and representations reachable |
| B | **PLUGIN-FIXES** | strong | R1, R6, R8, O1: the plugin's and the viewer's correctness, events, config read or dropped |
| B | **EXT-STORIES** | Sonnet | A3: an entry for each extension with a Struct* part, live on a local fixture |
| C | **DOCS-2** | Sonnet | A1, A2, A6, A10, R7, R11, O2: words, beta, specs, citations, dead code, the edge cases' rows |
| C | **TESTS-3** | Sonnet | O3, O4, O5, O6 |

Then CLOSE (the wide run, MEASURE, the record) and the PR.

## Gate 0 (the author)

1. The stages as listed: the author's look and a strong review in parallel, then SORT.
2. Whether the PR waits for every fix, or goes with the fixes and the rest as TODO.

## Not in slice-8

- SEQ-LOCI (a separate PR, the author).
- PDB model export (the author: "maybe later"); a state server (the author: none).
