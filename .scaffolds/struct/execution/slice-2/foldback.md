# Fold-back: what slice-2 taught (draft, for the author)

<!-- Started early (the author, 2026-11-26: "make sure to include the agent reuse rule in the foldback.md (maybe start
     it now?)"): lessons are added as they are learned, with their evidence; A, C, the self-check and the questions
     are written at the close. Nothing here is applied outside this folder before the author's line at the end. -->

Slice-2 builds Struct*'s viewer views on the stage-A foundations (PUBLIC, CMDS, FORMS, SHELL, ENGINE2), then stage B's
view lanes (HOME, SCENE, MENU, FIDELITY, SELECTION, HOVER, LOOKS, LAYERS), a quality pass (QA-LAYOUT, QA-FIDELITY)
called by the author mid-slice, and the rest. The first slice to run lanes against v5's fidelity, and the first to
reuse lane agents: the loop's cost became a design input (which agent, when, in what order, so its context is still
cached), not only the work's correctness. It ended with 54 findings rows merged and every mock retired, the fake
plugin deleted (PLACES); its milestone gate (GATE 3, the author uses the app) went to slice-4 with GATE 2, NOVICE and
MEASURE by the re-plan of 2026-11-27 (extensions first, then fixing).

Each proposed change is one item the author decides: "Proposed: … Why: … Where: …". Codes: **P** principles, **D** a
design, **S** a package `_spec`, **C** a check, **L** the next loop file (and `_method/`).

## A. What each gate, lane and use found, by kind

From [findings.md](findings.md) (54 rows), [fixes.md](fixes.md), [gate-1.md](gate-1.md) and the commits. Counts with
"~" are read from cells that list items in prose.

| Gate, lane or use | Bug | Missing design | Look | Other |
|---|---|---|---|---|
| lane reviews (48 lanes: 16 strong, 32 fast) | ~298 (111 strong, ~187 fast; at least 3 in every lane reviewed); 4 reads past the read policy (QA-FIDELITY, EXPORT, PARTICLES, STATE-TREE, high), 3 of them by fast reviews; ~12 tests proving nothing; 9 files past 800 lines | 1 wrong spec claim (VOLUME-2) | — | — |
| the lanes' own records | ~6 found in their own runs (SUPERPOSE, HIST-LOG, SEQ-BAND, PARTICLES, LEGENDS, SETTINGS) | ~120 decisions recorded in the rows (each lane 0–4) | — | — |
| the orchestrator's looks (stories, the app, the core-task walk) | ~15 (1CBS without its look; Enter not committing a number; Escape leaving the focus; the periodic-table legend; a map refused by clipping; volume cells taking Hide) | ~3 | ~45, in 27 of the 48 reviewed lanes, after their review | 4 follow-up lanes (SUPERPOSE-2, SEQ-BAND-3, PROGRESS-2, SELECTION-ANY-2); 5 items still open |
| the author's looks and uses | ~18 (the hover not drawn, a click resolving nothing, the density download refused, Spacefill as dots, the atom menu's Color, the picker's swatches, the preview running hidden, no progress, scrubbing) | ~22 (v5's Download, the label's place, Focus in Scene, Prism's clipping and move, Export as a tab, a single file, Select additive, Clear focus, the band as agreed, a selection of any kind, the segmented rule, the security defaults) | ~40 | ~26 of the slice's lanes came from them (21 from the plan, 7 from the orchestrator); two re-plans (the quality pass, extensions first) |
| the orchestrator's merge checks | 3 (the app's `compose.test.ts`, FORMS-2; History's task 13 px past its row, PROGRESS-2; a quick-lane test failing each run, PLACES-2) | — | — | ~10 cross-file order failures (ORDER-FIX-2, -3, the canvas test, `story-card`, hover); exports missing at 3 merges (FORMS, CMDS, HIST-LOG); a run exiting 1 with every test passing (SEQ-LEAK) |
| the layout check (QA-LAYOUT, SUPERPOSE-2's rules) | — | — | 108 by three new rules in one lane; strips it missed (Selection's, FORMS-2) | 7–14 min a full run |
| gates | — | — | — | Gate 0's 5 and GATE 1's 9 answered in a line each; GATE 2, NOVICE, MEASURE and GATE 3 carried |
| measurements | — | — | — | the minimal bound raised twice (+140 → +145 → +147 kB; +145.9 now); the app's start five times (4.85 → 4.93 MB); trims PUBLIC −11.3 kB, the Selection panel lazy −34.7 kB; hover allocations at baseline, +4.2 kB a move found (TODO) |
| novice pass | — | — | — | carried to slice-4 |

The reviews found most bugs and every read past the policy; none found a look, and the orchestrator's look found one
after a green review in more than half the lanes. The author's looks set most of the slice's work: about half its lanes
began as a screenshot, not a plan row. The merge's full runs caught what the lanes' filtered runs left out.

## B. What this work taught

1. **Related work resumes the agent that built the area, while its cache is warm, back to back.** (L)
   - Proposed: a lane for an area someone built goes to that lane's agent, resumed with a new brief, a new worktree
     and branch, reset to the integration branch first, **only while warm**: its last turn within the cache's life
     (about an hour) or its context small. A cold owner with a large context gets a fresh agent briefed from the
     owner's records (its findings row, report, the files it touched): resending a long history uncached costs more
     than reading the few files a lane needs. To keep owners warm, the queue runs an owner's lanes back to back and an
     area's follow-ups right after it. A fresh agent also for an area nobody built or an owner too large to steer;
     reviews stay fresh. The state file keeps the owner map (area → agent, last active).
   - Why: the author, 2026-11-26, three steps: "we are not reusing subagent context effectively enough and rebuilding
     it too much. we should be able to reuse agent for related functionality to build stuff"; "preferably schedule
     related work after each other to keep the cache warm"; "reusing the agent lane prolly makes sense only if the
     cache is warm -- otherwise it could actually be worse on token usage". Before it, every stage-B lane began fresh
     and re-read what the lane before it had read (CLIPPING, MOVE, SUPERPOSE after SELECTION and LAYERS built the
     panel, `tool.set` and the picks list); after it, INTERACT resumed HOVER's agent hours cold, the case the third
     step rules out.
   - Where: `_method/loop.md` (lanes; the queue's order), `_method/state.md` (the owner map with last active);
     slice-2's `loop.md` › Lanes reuse their owner's context, Related work back to back (in force from 2026-11-26).
2. **Layout is checked in a browser; jsdom proves structure, not looks.** (C, L, D)
   - Proposed: a view's look items are proven by a layout check in a real browser over every story at two widths and
     both themes (clipped text, overflow, inset alignment, a lone wrapped segment), a gate at every merge; the layout
     rules written as rules in the visual-language design.
   - Why: the author's looks at the merged Selection panel ("broken UI on all (paddings, overflows, ...)", "show as
     also broken", "seems like we need better rules for these in general"); every lane's tests passed in jsdom, which
     has no layout.
   - Where: `_method/loop.md` (gates), the visual-language design; QA-LAYOUT's check.
3. **Fidelity is run, not tabled.** (C, L)
   - Proposed: a v5 action replaced is run from the new view with v5's defaults, the URL it builds compared with v5's
     own builder; a lane's "v5 → where now" table is a map, never the proof.
   - Why: Home's Download density lost v5's example id and was refused by the stories' security before any request
     (the author: "the download doesn't work afterwards", "seems like we have a lot of gaps in general"), behind a
     FIDELITY table that listed it reachable.
   - Where: `_method/loop.md` (gates); QA-FIDELITY's sweep.
4. **The orchestrator's look walks the core tasks, not the lane's gestures.** (L)
   - Proposed: at each merge the look runs the product's core tasks in the app with live data, beside the lane's
     stories.
   - Why: looks scoped to a lane's named gestures passed SELECTION while its other sections were broken.
   - Where: `_method/loop.md` (the look).
5. **A look bug is a shared pattern's.** (P, L)
   - Proposed: a layout or chrome bug is fixed once in the UI library's pattern and every view takes it; a brief
     names the pattern, not the view.
   - Why: the author, twice in one day ("a common pattern in the packages/ui and applied consistently", "again a
     'common' rule").
   - Where: principles (ui), `_method/brief.md`.
6. **A rebuilt view keeps the old one's details.** (P, D)
   - Proposed: a view that replaces a v5 control keeps every parameter, option, default and example reachable, and
     the more capable sibling (Prism's clipping and move) is the bar where one exists.
   - Why: the author: "we should not lose 'fidelity' of the details that already worked well in V5"; "clipping was
     also a lot more sophisticated in Prism"; "the move section also needs the same treatment".
   - Where: principles (ui), the design's view rules.
7. **Defaults allow; options restrict.** (D, S)
   - Proposed: a browser viewer reads any public host by default; restricting is an option a host sets; the private
     network and the server's reads stay strict.
   - Why: the author, 2026-11-26: "allow things by default, and leave options for people who care about these".
   - Where: the plugin's security spec.
8. **Nothing is left running.** (L)
   - Proposed: a server started for a look is stopped when the look is done, and a worktree's server before the
     worktree goes; one look server at a time, re-pointed rather than another started; at each merge, a sweep for
     stray dev servers and watchers (a lane's included). A tab of the author's left on a stopped server is the
     lesser cost.
   - Why: the author, 2026-11-26: "that's fine, stop it. the converse is we create too many processes in the
     background, which is even worse" (after the loader error a stopped LAYERS Storybook caused in the author's tab);
     the sweep found a Storybook from an old agent worktree running for four days.
   - Where: `_method/loop.md` (the look; the merge).
9. **A consumer is proven in the composition that ships it.** (L, C)
   - Proposed: a lane whose change the app composes (a reason, a guard, a default, a wiring) proves it in the app's
     tests or on the app's spec, not only in the viewer's jsdom tests over a spec the test made; its brief names the
     app's test file.
   - Why: SELECTION-ANY's reasons passed in the viewer's section tests while the app's selection bar ran Hide on volume
     cells and Color's Apply did nothing, silently (SELECTION-ANY-2, `b3a3b810b`, whose review still found "the app
     test asserting Hide only"); SHELL's look found 1CBS without its default look in the composed viewer.
   - Where: `_method/brief.md` (Checks), `_method/loop.md` (the merge). Amends B2: jsdom proves structure, the
     composition proves wiring.
10. **A filtered run includes the change's consumers.** (L)
    - Proposed: a lane's test and layout filters are its touched folders plus their consumers: the app's tests for what
      the app composes, the stories of every view that renders a changed ui part (found by its name in `_stories/`).
      The full runs stay the merge's.
    - Why: FORMS-2 ran ui and the viewer; the app's `compose.test.ts` still asserted Geometry's strip, found at the
      merge (`bba7c3031`). PROGRESS-2's filtered layout run missed History's running task, 13 px past its row on three
      pages; the merge's full run caught it.
    - Where: `_method/brief.md` (Checks). Amends slice-1's B6 (runs filtered by folder).
11. **The orchestrator's look comes before the fix round, not after the merge.** (L)
    - Proposed: the orchestrator looks at the lane's branch in the app and its stories when the review lands; the
      look's items join the review's fix round. A follow-up lane is for what the author finds later.
    - Why: after a green review the look found something in 27 of 48 lanes (SEQ-BAND-2's height, PROGRESS's pill
      under the scale bar, VOLUME-2's drag message, SELECTION-ANY's actions, MOVE's Enter, SUPERPOSE's four); four
      became lanes after the merge (SUPERPOSE-2, SEQ-BAND-3, PROGRESS-2, SELECTION-ANY-2), five stay open in
      `fixes.md` (VOLUME-2's message, Help's table, Snapshots' gap, Superpose's band, History's words).
    - Where: `_method/loop.md` (the look, before the merge). Amends B4 (when the look runs, not what it walks).
12. **Green is exit 0.** (L, C)
    - Proposed: a run is green when it exits 0; a report states the exit code beside the counts, and unhandled errors
      fail the lane, or get an owner before the merge, never "every test passes".
    - Why: Seq\*'s failed mount left a theme observer throwing 18 unhandled errors in ui's `stage.test.tsx`: every test
      passed, the run exited 1 (`fixes.md`, from LOOKS-3's runs). It was logged as an order leak for the next
      ORDER-FIX; about eight merges recorded their runs by test count before two lanes' full runs stopped on it
      (SEQ-LEAK, `0724eedd2`).
    - Where: `_method/brief.md` (Checks: the exit code), `_method/loop.md` (the merge's checks).
13. **Headroom is kept: a trim before the next raise.** (L, P)
    - Proposed: a raise keeps naming its bytes, cause and the trim tried; when a bound's headroom is under about 1 %
      (the app's start ~50 kB, the minimal ~1.5 kB), the next lane in the area that grows it trims before any further
      raise. An extension lane's start delta is 0 B (lazy), its chunk reported, checked at its merge.
    - Why: the app's start bound rose five times in a day (4.85 → 4.86 → 4.88 → 4.91 → 4.914 → 4.93 MB: HOME-2,
      HIST-LOG, SEQ-BAND, STATE-TREE, SELECTION-ANY-2); the minimal twice (+140 → +145, FOCUS; → +147, SELECT-3), at
      +145.9 now. PLACES' −34.7 kB (the Selection panel lazy) was spent in about ten lanes (4,882,379 →
      4,914,127 B). The named trims (the eager reporting catalog, 1,402 lines; `behaviors/registry.ts`) have no owner,
      and slice-3 adds four extensions against 1.1 kB of minimal headroom.
    - Where: the instance's Adaptations (sizes grow), `_method/loop.md` (the merge's sizes).
14. **A new test fails on its parent.** (L)
    - Proposed: a lane runs each new or changed test on the parent commit (or with its fix reverted) and records it
      red there in its Items cell; one that passes there is rewritten before the review.
    - Why: reviews found tests that proved nothing in about twelve lanes: PUBLIC (two vacuous origin rows),
      QA-FIDELITY (two passing on the parent), FOCUS and SELECTION-2 (weak tests), SETTINGS (claiming more), SNAPSHOTS
      (a vacuous assertion), STATE-TREE (a vacuous refusal), TOOLBAR (guarding, not proving), FORMS-2 (a fixture no
      longer exercising its rule), LOOKS-3 (a test on the wrong flag), SELECT-3 (the swatch untested in computed style),
      SELECTION-ANY-2 (Hide only). QA-LAYOUT's 39 fixtures, each failing on its parent, had none.
    - Where: `_method/brief.md` (Done when), the findings row's Items cell.
15. **A lane runs the mechanical checks before its review.** (L)
    - Proposed: before its review, a lane runs `file-size`, `check:workspace` and lint on its branch; the review is
      for what only a read finds.
    - Why: nine reviews spent a finding on a file past 800 lines (LOOKS, FOCUS, CLIPPING, MOVE, SEQ-BAND, VOLUME,
      STATE-TREE, EXPORT-2, SELECTION-ANY), which `file-size` reports; `check:workspace` found missing exports at three
      merges (FORMS, CMDS, HIST-LOG). `file-size` still lists `registry.ts` and `clipping/index.ts` (806 each) and
      `codes.ts` (1,402).
    - Where: `_method/brief.md` (Checks), `_method/loop.md` (the review step).
16. **The review stays fresh and fast, and is aimed.** (L)
    - Proposed: every lane keeps a fresh review, fast by default, strong where the lane designs a command or touches
      the read policy or the engine; its brief asks for what a read finds (the read policy and origins, races and
      stale state, undo steps, tests that prove nothing, a spec claim against the code) and leaves looks, the
      composition and sizes to the look and the checks. Its cost is recorded beside its findings.
    - Why: reviews found ~298 bugs in 48 lanes, at least three in each: 111 in 16 strong reviews, ~187 in 32 fast.
      Every read past the policy was a review's, three of four by a fast one (EXPORT's upload, PARTICLES' targets and
      a signed URL in the log, STATE-TREE's `state.run-action`, high); one found a spec claim the lane had followed
      wrong (VOLUME-2: "each level run is a request", served from the region cache). None found a look item or the
      app's wiring (B9, B11). What a review costs is not in the rows, so its worth can't be weighed yet.
    - Where: `_method/brief.md` (the review's brief), `findings.md`'s Model cell (the review's tokens).

## C. The earlier fold-backs' rules, checked against this work

Slice-1's B1–B10 (applied at Gate 0):

| Rule (slice-1) | Here | Evidence |
|---|---|---|
| B1 "zero alloc" a judgment | held | ENGINE2's hover at baseline; HOME's drag-over 0 B; INTERACT's +4.2 kB a move found and placed (TODO), not blocking |
| B2 a run's origin, one sweep test | held as a test; the review still the finder | PUBLIC's `origins.test.ts` (seven rows); EXPORT, PARTICLES and STATE-TREE's reads past the policy found by reviews, their rows not added by the lanes; aimed by B16 |
| B3 the orchestrator makes and installs worktrees | held | no lane stopped on a bare worktree |
| B4 dependencies before the lane | held; amended (exports count) | HIST-LOG wrote `jsx()` calls to avoid an exports edit, added by the orchestrator; FORMS' and CMDS' exports at the merge |
| B5 the scaffold's checks at every merge | held | every row lists them; SHELL's design citations rewritten at its merge (`767de4dcf`) |
| B6 runs filtered and bounded | held; amended by B10 | no runaway run; the filters missed the app's test (FORMS-2) and another view's story (PROGRESS-2) |
| B7 the lane merges the integration branch in | held | no merge resolved by the orchestrator in the rows |
| B8 a mock's swap checked before planning | held | each mock retired with its view; the fake plugin deleted with PLACES |
| B9 the public surface compiled from outside | held | `src/_test/api-root.ts` in `tsc -b`, the examples on the root (PUBLIC); a probe outside the program left in the TODO |
| B10 one lane in the browser pane | held | looks were the orchestrator's; slice-2's B8 added stopping what a look starts |

## D. Not proposed

- Specs holding wrong claims that lanes followed: one row (VOLUME-2), found by its review; the root `AGENTS.md`'s
  "Question the specs" covers it, and B16 names it in the review's brief.
- Agents ending their turn while their own background checks ran, resumed by the orchestrator: no findings row or
  commit records it. If it recurs in slice-3, a brief line: a lane's last turn waits for its checks.
- The author's looks as a scheduled step after each view lane: they set half the slice's lanes, but their pace is the
  author's; slice-4 is that pass.
- The layout check leaving the merge checks: decided (the author, 2026-11-27), applied at slice-4.
- A strong review for every lane: fast reviews found three of the four reads past the policy.

## Self-check (§self-check), on the claim "these proposals make the loop truer to what was built"

1. **Assume it holds.** B9 and B10 move into the lane what only the merge caught; B11 folds four follow-up lanes into
   fix rounds; B12, B14 and B15 make a lane's "green" mean the merge's; B13 keeps room for slice-3's extensions; B16
   keeps the review where it pays and records its cost.
2. **What it rests on, negated.** That the follow-ups were the loop's, not the pace's (the author's looks arriving
   faster than lanes); that a lane can run its consumers' tests and stories in its minutes; that bytes at start matter
   more than the features they buy.
3. **The negated world.** B11 moves the same work earlier and saves none; filters widened by consumers grow toward the
   full runs (the layout check is 7–14 min); a trim before each raise slows feature lanes where 0.3 % costs no person
   anything (the sizes rule: trim, then raise).
4. **Both held.** B11's look is the same look, earlier, so it costs nothing new; B10 adds the consumers' folders and
   stories, the full runs stay the merge's; B13 acts only under 1 % headroom and still raises without asking. Carried
   as a standing tension: the reviews and checks catch the code, the looks catch the product, and the looks, the
   author's most, set where the slice's work went.

## Questions for the author left by this close

1. Which of B1–B16 to merge, and where (B1 in force since 2026-11-26; B2–B8 written during the slice).
2. Carried as decided: `packages/sequences` deleted (TODO, 2026-11-27: Struct\* and Prism on seqx), and slice-4's
   list (slice-2's `fixes.md` Open, CLIPPING-3, HIST-LOG-2, GATE 2, NOVICE, MEASURE, GATE 3; slice-3's Gate 0). Do
   both stand, and which slice deletes `packages/sequences`?
3. Slice-2 closes without its milestone gate (GATE 3, the author uses the app): record the milestone as carried to
   slice-4?
4. Designs left drifting: CLIPPING-2's section ("kept as built, provisional"): into views.md and F-CLIP-2 now, or
   after the volume work? `models.session.summary` (G1-7 gave it to SNAPSHOTS, not built): slice-4, or out of
   session.md?
5. The features table marks no row built after every view merged (its statuses are scope: planned, new, deferred,
   dropped), and about 180 of 300 edge cases are named by no test, with no outcome column: add a built status and
   outcomes, or leave them as scope?
6. The brief check (`features-planned --brief`) fails every slice-2 brief: the rows keep proofs in Notes, and
   hyphenated lane ids (SEQ-BAND, QA-LAYOUT) don't parse. Fix the check, or the findings' shape?

## Decided by the author

Decided by the author, 2026-11-27: merged: "As recommended". So: B1–B16 merged where each names (the next loop file:
slice-3's `loop.md`, and `_method/` where marked); `packages/sequences` deleted in slice-4 with Prism, and slice-4's list stands;
slice-2 closes with GATE 3 carried to slice-4; CLIPPING-2's section folded into the designs after the volume work
(slice-4), `models.session.summary` to slice-4; the features table gains a built status at this reconcile, the edge
cases an outcome column in slice-4's measurements; the brief check fixed (hyphenated lane ids, proofs in Notes), not
the findings' shape.

Applied, one line each: B1, B8 in `_method/loop.md`'s Lanes at once and `_method/state.md` (Owners); B2, B4, B11 in
the loop's look; B3, B9, B13 in its merge; B12, B15 in its check; B16 in its review and `_method/findings.md`; B9, B10,
B12, B15 in `_method/brief.md`'s Checks, B5, B14 in its Items; B5, B6, B13 in the instance's Adaptations; B6 in
ux-principles.md › 5; B7 in security.md's defaults (the plugin spec already said so); every rule in slice-3's
`loop.md`. The features table's `built` status (257 rows); the brief check reads hyphenated ids, Notes cells and ranges
(33 of 48 slice-2 briefs pass; 14 rows keep a count without proofs, CLIPPING-3 has none, carried). Slice-4's items in
slice-3's plan › Where this is heading.
