# Fold-back: what slice-5 taught (draft, for the author)

Slice-5 fixed the author's walk in bundled lanes: stage 1 (TX, MOCKS, MOCKS-2), Gate 1, then stage 2 (STATE, SEQUENCE,
PATTERNS, LAYOUT-CHECK, COMMANDS, SHELL, SELECTION), every one merged with a fresh review and the orchestrator's look.
Then the author's second review (`review.md`, 2026-12-01), collected in one file and carried whole to slice-6. Each
proposed change is one item the author decides: "Proposed: … Why: … Where: …". Where to: **P** principles, **D** a
design, **S** a package `_spec`, **C** a check, **L** the next loop file (and `_method/`).

## A. What each gate, lane and use found, by kind

From `findings.md` and `review.md`.

| Gate, lane or use | Bug | Missing design | Look | Other |
|---|---|---|---|---|
| lane reviews (7, fresh, strong: TX, STATE, SEQUENCE, PATTERNS, COMMANDS, SHELL, SELECTION) | 23 (TX 4, STATE 5, SEQUENCE 1, PATTERNS 5, COMMANDS 2, SHELL 2, SELECTION 4) + 25 latent | — | — | 3 claims that didn't hold (STATE, SHELL, SELECTION) |
| the lanes' own looks | 4 (STATE, COMMANDS, SHELL, the session format in TX) | — | — | — |
| the orchestrator's looks and merges | 7 (TX 3, STATE 3, SELECTION's Shift hover cost) | — | 1 (Hide's toast under the bar) | 2 merge fixes (a TODO's format, ui's exports) |
| the author at Gate 1 and SEQUENCE's look | — | the mocks' questions answered | 2 (Text mode's height, one numbering) | — |
| the author's second review (`review.md`) | 2 failed fixes (Snapshots' row selection, Play's camera) and ~20 new | 4 (the sequence loci, the adaptive mark an option, Preset's preview off, the state server out) | ~15 | the test suites; the screenshots |
| the layout check | 1 (Help's list at 390 px) | — | — | its reloads cut, about 1,000 → 624–710 |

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

3. **"Done" means the control was used, as the author would.** (L)
   - Why: SHELL's item 5 ("a snapshot selectable", "the camera's transition on play") was reported done, reviewed and
     merged; the author found both broken ("FFS!"). The lane's look and mine read the code and the tests, and never
     clicked a real row or watched a real Play.
   - Proposed: a look item names the controls it exercises, and the look clicks each in a fresh tab of the built app
     (the same rule now in `review.md` › How the review checks a fix). Where: the loop's look step.
4. **A choice that overrides a person's setting goes to the author.** (P)
   - Why: SELECT-3 (slice-4) drew the selection in its own colors over the canvas's `selectColor`, from a comment's
     "green on green" that no walk entry or decision holds; the author: "why are we changing them like this?" Decided:
     an option, off by default.
   - Proposed: a lane never replaces a configured value at runtime without the author's word; when contrast or
     convenience suggests it, it proposes an option. Where: principles; the review checklist ("does it override a
     setting?").
5. **A part that loads late reads the state as it is, not only its changes.** (S, D)
   - Why: three of the review's bugs share it: the inspector's form keeps its first definition (Molecular surface
     missing from Type), the form's lists show only what is registered so far (Color theme, Type), and the State tree
     shows nothing on the first open (a lazy chunk, a likely cause, not yet proven).
   - Proposed: a lazily loaded view or form subscribes to the current value first (a reactive state's value, then its
     changes) and rebuilds when its definition changes; a picker's options come from the catalog, never from what has
     loaded. Where: ui's views spec, plugin › Themes, the slice-6 lane's tests.
6. **A review collected first, sorted after, keeps the author in the flow.** (L)
   - Why: the second review ran as a stream of screenshots and remarks; filing each in `review.md` as it came, with the
     diagnosis where cheap and no fixing, kept 40-odd entries in one place for the plan.
   - Proposed: keep it: a gate's review is a file; the next plan is written from it. Where: the method's gate step.

## C. The earlier fold-backs' rules, checked against this work

- Slice-4 B1 (a merge runs every package that imports a changed one): kept, scoped to the viewer's packages (B1 here).
- Slice-4 B2 (mindful of size, not bytes): held; one tripwire raised (SHELL, +2,347 B), no byte hunts.
- Fresh strong reviews before merges: held at every lane; they found real bugs each time, but not the two failed fixes
  (B3).

## D. Not proposed

- Fewer lanes: the bundling held (eight lanes for the walk's whole list).

## Self-check (§self-check), on the claim "these proposals make the loop truer to what was built"

- B1 and B2 are applied already (the scoped checks ran this close; the shots are out of the history), so they are
  checked by use. B3–B5 come from the review's entries, each with its screenshot; B5's State tree cause is not proven.

## Questions for the author left by this close

None.

## Decided by the author

- B1–B6: "merge the fold-back as recommended" (2026-12-01): B1 into `principles/testing` (§tests-replace) and the
  method loop (scoped merge checks, the prune at the close); B2 into the method's clean-up; B3 into the look step; B4
  into `principles/ui` (§settings-as-set) and the review's list; B5 into `principles/ui` (§late-parts-read-now), its
  specs with SCENE-FORMS; B6 into the gates (a review gate keeps a file).

- B1's scoped checks: "Yes, from now on" (2026-12-01).
- B2's screenshots out of git: "yes, ignore the shots folder now and we could remove it from the git history on this
  branch" (2026-12-01); the five old refs deleted ("Yes, delete them").
- The close: "i am thinking we close slice 5 and then write slice 6 plan which will fix things, add the missing
  extensions, and the other things we had planned for that slice. and then slice 7 will be removing packages/{ai,
  sequences, prism} (plus the prism-related extensions)" (2026-12-01).
