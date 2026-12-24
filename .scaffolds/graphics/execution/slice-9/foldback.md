# Fold-back: what slice-9 taught (draft, for the author)

Levels of detail as one ladder of distances. It ran as four stages of lanes, then seven threads driven by the author's
use of the representative packs in the viewer, then the last stage:

- **Stage 1:** REPRO, METRIC, SPREAD, STRIDES.
- **Stage 2:** LADDER, MAP.
- **Stage 3:** CORRECT, ORDER, GPU-SURFACE-OFFSET, EXTRAS, FAST-TESTS. SPHERE-STEP and LADDER-RETIRE ran in the
  orchestrator's session.
- **Threads:** FADES, RESIDENT, ATOMS, BLOBS, SWITCH, FAR and the sparse targets' surfaces.
- **Last stage:** the novice pass, the full-size measurements and GATE: last.

From Stage 2's fix rounds on, it ran on a lighter loop of its own (`loop.md`, "A lighter loop"), at the author's word.

The run had decided to skip fold-backs (the author). This one is written on the author's word after the
close ("Let's try it here"; "lets do foldbacks from now on"), so it edits the closed folder by that word alone. The
record stays as written (question 3).

Each proposed change is one item the author decides: "Proposed: … Why: … Where: …". The codes say where it goes:
**P** principles, **D** a design, **S** a package `_spec`, **C** a check, **L** the next loop file and `_method/`.

## A. What each gate, lane and use found, by kind

From `findings.md`, the threads' Close sections and the record. Counts are approximate where a source lists items
without counting them.

| Gate, lane or use | Bug | Missing design | Look | Other |
|---|---|---|---|---|
| lane reviews (12, fresh, strong) | 9 (AHEAD 3, STRIDES 2, SPHERE-STEP 4) | about 20, in the records' missing-design column (MAP, CORRECT ×2, ORDER, GPU-OFFSET, EXTRAS, LADDER, SPREAD-FIX) | — | 3 stale comments (LADDER-RETIRE); 1 loosened check (GPU-OFFSET) |
| thread reviews (7) | about 25, most low; SWITCH's one high (ranges reused while drawn) | — | — | — |
| tests forcing a limit (BLOBS) | 2: a molecular level past the limits never drawn, a Gaussian one drawn with parts missing; "found by trying", no pack of the run reaches the limits | — | — | — |
| the author's use in the viewer | about 8: copies missing in the far level; a fade of 0 breaking levels for good; blob instances gone by distance; sparse targets never reaching their octahedron; surfaces slow on a CPU fallback; a stray octahedron near; a fix reported but not in the served build (twice) | 4: far levels a kind's own, GPU geometry resident, switches without a gap, a coarse model's radii | 3: the octahedra's start too near, surfaces' dither overlap, popping on spheres' steps | the cost scaling with models, not copies; GPU upload dominating a turn |
| gates | GATE 3: 1 (a store's GPU surface levels without their offset) | — | GATE 1: the moving instance's factor | GATE 2: a trade-off accepted (+7.8 % spheres); GATE 4: visual 1,390 of 1,391; GATE: last: 3 local paths |
| merges | 0 found; missed: REPRO grew two files past their size limits | — | — | — |
| novice pass | 0 reproduced | 2 missing helpers | — | 5 doc fixes |
| measurements (full size) | 1 (sparse targets held at 2 Å by a sampling step) | — | — | the plan's table met |

The counts say:

- **Reviews found the most by number**, the threads' as many as the lanes'.
- **The author's use found what the loop's Stop and ask names first**: a copy missing at a distance. Most of those were
  at the ends of an option's range or past a limit.
- **Where a test forced a limit, it found bugs no use would have.**
- **The merges' size reading missed a regression the work made itself.**

## B. What this work taught

Each item names the rule it rewrites. Where they pull apart, they settle toward fewer checks in a thread's steps (B8),
at the author's word.

1. **Limits and range ends are forced by tests, at a lane's tests or a thread's close.** (L)
   - Proposed: a path taken only past a limit (a buffer's size, a grid too coarse, a fallback, an empty level) or at an
     option's end (a fade of 0) is forced in a test of its own, at a small scale, through a setting that lowers the
     limit. A lane writes it with its tests. A thread writes it at its close, never between steps (B8).
   - Why: BLOBS forced its limits (1 MB, 4 KB) and found two bugs no pack of the run reaches. The author met a fade of
     0 breaking levels before any test tried it; FADES tested it only at its close.
   - Where: rewrites `_method/thread.md` Close step 2 ("every new option tested across its range") into "every new
     option tested across its range and every limit forced"; the lane review's list in `_method/loop.md` (Each step,
     review) cites it instead of a rule of its own.

2. **A thread measures its case before its first try.** (L)
   - Proposed: a thread from the author's use first measures the case on the representative: a script of about a
     minute that reads frame times, long tasks, where the time goes, and which objects are made again. It plans from
     that.
   - Why: the author asked for it at each turn ("Start with measuring", "find the heavy copies first", "Time it"), and
     each profile moved the plan:
     - the cost scaled with models, not copies;
     - GPU upload dominated a turn;
     - one object of 5,300 members was made again 29 times.
   - Where: rewrites `_method/thread.md`'s Measures comment: its first entry is this measure, made before Steps' first
     try.

3. **A gate runs what its stage reached; the full set runs once, at the close: this instance's.** (P)
   - Proposed: for graphics' works, a gate runs the checks its stage's changes reach on the merged tree. The full set
     (every package's quick lane, the heavy lane, every Dawn file) runs once, at the close. Slow suites are split into
     parts run at once, each part short of CI's limit. The method's own gate rule ("all of Checks") is left as it is
     for other scaffolds (the author: "Instance only").
   - Why: the author: "Make run only what changes reach a general rule. We can run full tests at the end"; "Why run the
     whole suite so much? It is overkill"; "4min is much too long". GATE 1 and GATE 2 ran the full set; GATE 3, GATE 4
     and the threads ran what they reached. The full run at GATE: last found only a scaffold check's three local paths,
     nothing in code.
   - Two of the instance's own lines disagree with it: `.scaffolds/graphics/AGENTS.md` step 4 says a merge and a gate
     run the whole workspace's quick lane, and the manifest's "The checks' scope" names only the folders checked.
   - Where: a new line, "Gates run what their stage reached", in `.scaffolds/graphics/principles/README.md` (a
     tightening of the method's Gates for this instance); `.scaffolds/graphics/AGENTS.md` step 4 cites it instead of a
     rule of its own.

4. **A merge reads the size check, and a red one gets its owner then.** (L; no new rule)
   - Proposed: the merge step's "the size rows read" names the file-size check. A lane whose diff takes a file past its
     limit splits it in the lane, or the author defers it at the merge and the deferral is named in `fixes.md`. No merge
     refusal: in a thread the split is already a handed lane (`thread.md`'s "a split of a large file").
   - Why: REPRO's merge took `merged.ts` past its limit (3,467 → 3,601 lines, limit 3,556) and `common.ts` too (1,514 →
     1,542, limit 1,525), unnoticed. The Gates' rule ("a check found red at a lane's base given an owner …, never only
     a followup") was then met by a note in `state.md`. All four files grew after: `representation.ts` from 1,560 to
     2,679 lines.
   - Where: rewrites the merge bullet in `_method/loop.md` (Each step, merge), "the size rows read".

5. **Parameters enable; defaults lean to the finer quality.** (P)
   - Proposed: a new behaviour is a parameter with a default judged by eye on the representative, not a tuned optimum.
     A default or an Auto value never coarsens quality to save levels, memory or time without the author's word.
   - Why: "the primary goal is not to find the best param values but enable the functionallity and show that it can be
     useful"; "Stay at, we usually want extra quality" (the size class kept at the finer default).
   - Where: a new adaptation line in `.scaffolds/graphics/principles/README.md`, after "Public API asked first". It is
     the instance's until a second scaffold needs it.

6. **A look trade-off is decided from images at the default level.** (L)
   - Proposed: where a metric scores a visual trade-off (popping, coverage, area), the author decides from images at
     the default level beside the scores; a score alone settles nothing.
   - Why: SPHERE-STEP's progressive levels popped least by the score (worst frame about 1.0 against 1.5–4.3) and looked
     too detailed in every variant. Overcover 1 scored well and looked lumpy.
   - Where: rewrites `_method/thread.md`'s Measures comment ("a metric that disagreed with the eye"), with B2 in the
     same comment; a lane's gate images (the lighter loop, B10) cite it.

7. **A fix reaches the author's build before it is reported.** (L)
   - Proposed: a fix the author checks in a running app is reported only once the served bundle has it, that is, the
     bundle was built after the commit.
   - Why: "on http://localhost:1338/apps/viewer/build/?stats=1 it is not fixed"; "still don't see the fix". Twice the
     bundle had not rebuilt.
   - Where: rewrites `_method/loop.md` Seeing it's "in a fresh tab of the built app, after its last change" to say how
     "after its last change" is checked.

8. **A thread's steps are not held up by checks.** (L)
   - Proposed: between a thread's steps a step runs only what shows its own result: the one test or measure of the
     try, seconds to a minute. No suite, no review, no scaffold check. A longer run goes to the background and never
     holds the next step. The rest is the Close's, once, when the author says the thread is done.
   - Why: the author: "when using threads I don't want to be interupted/delayed by too many checks". Slice-7's threads
     ran suites of several minutes between steps (a Dawn file of 250 s, eleven GPU files) while the author waited.
   - Where: rewrites `_method/thread.md`'s Steps comment; the Close keeps the rest, as it says now.

9. **A thread's close reports what the thread broke, apart from the base's reds.** (L)
   - Proposed: Close step 1's tests are read against the base. A failure already red at the base is listed once, as
     the base's, and is neither fixed nor counted in the thread.
   - Why: FADES', RESIDENT's and BLOBS' closes each list failures that were not theirs, and GATE: last spent a run
     proving three heavy failures unrelated.
   - Where: rewrites `_method/thread.md` Close step 1.

10. **The lighter loop becomes this instance's, not the method's.** (P)
    - Proposed: `loop.md`'s local overrides become one adaptation line of the graphics instance, read by its next
      loops; the shared method is left as it is, so other scaffolds keep its full loop:
      - gates decide direction, not numbers;
      - a lane does not stop on a trade-off but finishes, side-branches the contested part and reports;
      - one review a lane, its fix round not reviewed again;
      - questions batched at the gate;
      - short records.
    - Why: the author: "Overall the method is slow and tends to be too detail oriented at the wrong time", and later
      "don't want to force this on others using the method". The lighter loop ran from Stage 2's fix rounds to the end
      with no regression traced to it. Threads need none of it: they already run on the author's word, step by step
      (B8 and B9 are theirs).
    - Where: a new adaptation line in `.scaffolds/graphics/principles/README.md`, tightening the method's Gates, Stop
      and ask, and Each step for this instance. It moves upstream only if a second scaffold asks for it.

## C. The earlier fold-backs' rules, checked against this work

No fold-back has been merged since the method's last collection, and no earlier graphics close wrote one.
This is the instance's first, so no rule has a count of closes in a row unused yet.

The graphics instance's rules (`principles/README.md`):

| Rule | Verdict |
|---|---|
| ui, representations, queries not read | held; none was needed |
| Invariant from its hosts | held in code and specs; the packs named in the scaffold are test data, the rule amended to say so (question 4) |
| On its own terms | not checked by this close |
| Drawing shown where it must be | held: the drawn cases are Dawn files in `plugin/headless`; FAST-TESTS kept them short |
| A leak's test counts what it holds | not used; no leak fixed |
| A per-interaction cost bounded by what changed | held: switches and makes by wants were tested by size |
| Public API asked first | held: core's `radixSortIndices` scratch, `lodFarPixels` and the size class were asked |
| The checks' scope | held; B3 rewrites it for the gates' part |
| Followups to the TODO at the close | held |
| Headers | held |
| Lane models | amended: METRIC was given the fast model and ran on the strong one; no harm seen |
| A fold-back at every close | rewritten at the author's word: from slice-9 on |

The slice's lighter loop:

| Rule | Verdict |
|---|---|
| Gates decide direction, not numbers | held; the instance's by B10 |
| A lane does not stop on a trade-off | held: ORDER and GPU-SURFACE-OFFSET reported their trade-offs and were sent back by the author ("Send both back") |
| One review a lane, the fix round not reviewed again | held, except REVIEW-CORRECT-2, which the author asked for |
| Questions batched at the gate | held |
| Short records | partly: the threads' files ran long (RESIDENT's over 700 lines) |
| A lane in turn may start from the one before | held (GPU-SURFACE-OFFSET on EXTRAS) |

The method's rules this work had no use for: a design gate's code mocks (no new API surface drawn), the browser tier's
widths and themes (no new UI), merging another line.

No method rule had two homes or disagreed with another. In the instance, `AGENTS.md` step 4 disagrees with how the
work ran its gates: settled by B3, in the instance.

## D. Not proposed

- **Drawn bounds follow what is drawn, not what is built**, from the sparse targets' review: a product rule, already in
  `particle-store.md`.
- **A kind's far level is drawn inside its own shader and objects**: a product rule, in `levels-of-detail.md` §6.
- **"No sharing yet"** and **solid interior later**: decisions of this work, in the record and the TODO.
- **Windows' timer tick in tests** (FAST-TESTS): the repository's rule already says fake timers where real ones only
  wait.
- **A merge that refuses a diff growing a failing file**, or a `--diff` mode for the check: dropped from an earlier
  draft. It would have stopped the threads' commits, against B8.

## Self-check (§self-check), on the claim "these proposals make the loop truer to what was built"

1. **Assume it holds.** B3, B8 and B10 write down how the work actually ran from Stage 2 on, at the author's word. B1,
   B4 and B9 move checks to where they found things here: forced limits, the merge's size reading, the base's reds. B2,
   B6 and B7 record how the author judged and checked.
2. **What it rests on, negated.**
   - B8: a check between a thread's steps finds a bug sooner, before more steps build on it.
   - B3: a full run at a gate catches what scoped runs miss.
   - B10: the full loop's second reviews and stops caught things the lighter loop lets through.
   - B1: forced-limit tests at small scale miss what full size shows.
3. **The negated world.**
   - **B8:** RESIDENT's visual cases found a WebGL schema bug only at its close. It was older than the thread and had
     no effect outside debug mode, so no step built on it. A check between steps would have found it sooner, at the
     cost of several minutes in each of many steps. The predicted cost of B8: a close's fix round grows; the work does
     not go wrong.
   - **B3:** GATE 1's and 2's full runs and GATE: last's found nothing in code that a scoped run had missed. That is
     one work's evidence: a change reaching a far consumer (an app) would show only in a full run.
   - **B10:** not measured. No lane or thread under the lighter loop shipped a bug that a second review or a stop
     would have caught, as far as the gates and the author's use show; that is absence of evidence, not a comparison.
   - **B1:** BLOBS' forced tests found both its limit bugs at small scale, and the yeast cell reaches neither.
4. **Both held.**
   - B8 is kept, its risk carried: a thread whose steps build on an unchecked base names the one test that guards it
     and runs it in the background.
   - B3 is kept with the full run at the close as its backstop. A change to a public export or a shared module widens
     a gate's run to its consumers, which the merge step already says.
   - B1 integrates as proposed. B10 stays the instance's, a standing tension: the next work names, at its gates, any
     bug a second review would have caught.

## Questions for the author left by this close

1. Merge all of B1–B10, some, or none? Answered: "Merge all".
2. B3 in the method or the instance: answered, "Instance only"; B3 rewritten as the instance's.
3. A new record of this decision, or this file only: answered, "Fold-back only".
4. The packs' names under "Invariant from its hosts": answered, "A but also describe what they contain": kept as
   test data, each described in the sources' "Test data", the rule saying so.

## Decided by the author

Decided by the author: merged: "Merge all" (B3 and B10 the instance's: "Instance only"; "don't want to
force this on others using the method").

Applied: B1 (`_method/thread.md` Close step 2, cited by `_method/loop.md`'s review), B2 and B6 (`thread.md`
Measures), B4 (`loop.md`'s merge step), B7 (`loop.md` Seeing it), B8 (`thread.md` Steps), B9 (`thread.md` Close step
1); B3, B5 and B10 as lines of `.scaffolds/graphics/principles/README.md`, B3 cited by `.scaffolds/graphics/AGENTS.md`
step 4. `rule-budget.ts` ok.
