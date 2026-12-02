# Checklist: slice-8

The loop is slice-7's (`../slice-6/loop.md` with slice-6's fold-back merged into the method).

- [x] `plan.md` written; GATE 0: "ok write the checklist etc, i will look after" (the stages as planned; the PR's
      timing still open)
- [x] **REVIEW-AUTHOR** (9 entries; the look at the fixes: the morning): the author's look at the whole viewer (the built app), collected in `review.md`
- [x] **REVIEW-STRONG** (strong, a fresh agent, read-only): Struct* against its specs and v5, `briefs/review.md`;
      findings in `review.md`
- [x] **SORT** proposed (`review.md` › Sort: every entry and open item, a decision and a lane); GATE 1: "ok, let's do a loop for overnight run for this"
- [x] **Stage A**
  - [x] **UI-3** (strong, `927cfdf1a`) A4, A5, A7, A8, A9, R10: the section row, the fixed split, a row's async state, a list's row
        actions (the cut's draw an option), docs' code wrap, `rovingFocus`; the viewer spec's Inspector
  - [x] **V5-3** (strong, `a00fcafc8`) R2, R3, R4, R5, R9: v5's canvas params, trajectory options, selection queries, BlobSurface and
        Polyhedron, streaming params, the camera's easing, Reset Axes, `checkExisting`, image quality
- [x] **CLEAN-ROOM** (strong, `04c98fe7d`; added 2026-12-01, the author: "let's schedule a lane for this right now") the 15
      files of its brief (test-harness, model-archive, model-export, kinemage) re-implemented, `briefs/clean-room.md`
- [x] **MEMORY** (`0005626d7`; added 2026-12-01, the author: "we need to figure out what tests take 15+GB of memory like currently
      running and fix these!"; "make the memory fix a lane after the measurement"): the quick lane's heap per file
      measured, then a lane fixes what holds the memory
- [x] **Stage B**
  - [x] **PLUGIN-FIXES** (strong, `44f98e5e3`) R1, R6, R8, O1: the second press, the events, the leaks, `group()` after dispose,
        `framePadding`, the suspected three, config read or dropped
  - [x] **EXT-STORIES** (Sonnet, `956cb7cda`) A3: an entry for each extension with a Struct* part
- [x] **Stage C**
  - [x] **DOCS-2** (Sonnet, `4bebdc2db`) A1, A2, A6, A10, R7, R11, O2: "aims to replace", beta, Download data, specs, citations, dead
        code, the edge cases' rows
  - [x] **TESTS-3** (Sonnet, `f4bc19bb7`) O3, O4, O5, O6: the recurring failure, the counted waits, `typecheck:storybook` into CI,
        the untested edge cases
- [x] **EXT-FAIL** (Sonnet, `705503ba6`; EXT-STORIES' find): PDBe's quality theme and RCSB's validation themes say a failed report
      fetch (the command fails with the service's error, the pill says it), not "Colored by …"
- [x] **CLOSE** (2026-12-02; the PR held for the author's word): the wide run on a quiet machine; MEASURE's numbers again; the record; the PR to `master` (the author's
      word for the push)
