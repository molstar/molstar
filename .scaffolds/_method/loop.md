# Loop: <work id>

<!-- A work's own `loop.md` links here and gives only its values, those in <angle brackets>, and any
     rule it changes, with why. Nothing here names a scaffold, a package or a person. At most
     1,500 words (`rule-budget.ts`). -->

Governs a work's checklist, item by item. The orchestrator is the session that runs it, a lane an agent it starts, the
maintainer whoever decides (the principles' "author"). Read `state.md` and `checklist.md` before each step.

## Size decides the process

| Size       | What it is                                                               | How it is done                                                                                                         |
| ---------- | ------------------------------------------------------------------------ | ---------------------------------------------------------------------------------------------------------------------- |
| **small**  | a fix or a wording whose cause is known, in one area, no new rule or API | the orchestrator does it on the work's branch: a test that was red, the edit check, a commit. No brief, lane or review |
| **normal** | a feature, or a fix with a rule of its own                               | one lane in a worktree, a brief of at most a page, one review, one fix round                                           |
| **core**   | what later lanes build on, or a public API                               | a short design the maintainer agrees first, then as normal, by strong agents                                           |

Small ones are batched under one merge check; one that grows becomes normal. The plan names its core lanes. Why: else
a one-line fix costs a feature.

## Design

A part starts from what already works: the base libraries, the sibling apps and the sources are read for what is reused,
adapted or written. Needs with one cause are one design. What is drawn is agreed from a played mock, a public API from
types that compile. A core design is reviewed, revised, its revision reviewed once more. Why: else what exists is
rebuilt, worse.

## Research

A question deserves research when its answer would change a design or the plan, and nobody here can give it with a
source: what others do, what a field needs, whether an approach holds; not what an hour's prototype settles.

- **Who**: an agent that only reads, beside the building.
- **What**: one page for a person with little time ([research.md](research.md)): the answer first, pictures, references,
  what we could take and what we leave, open questions with a recommendation.
- **Our own code is run, not read**: a claim on what it does or cannot do names the run. Why: a page written from the
  code was wrong in two rows of ten.
- **What follows**: a page decides nothing. Its questions go to a gate; what is agreed becomes an item, a design or a
  later plan, never quietly scope.

Pages live in the scaffold's `research/`, by topic, outliving the work; a project that publishes its designs
shows them beside those.

## Checks, each once

- **While editing**: the touched test, then `check edit`, in seconds.
- **On each merged tree**: `check merge`, in minutes, not by the lane or its reviewer as well, a library's size bounds
  in it; a red one is undone or fixed first. Why: a bound only the slow lane reads stays red unseen.
- **At a gate and the close**: `check close`, with the slow lane.
- **Red** goes back once; red twice stops for the maintainer. A test failing once is run again alone: green then, it is
  named in `findings.md`; its second failure is reproduced (a seeded shuffle) and its cause fixed before the merge.
- **A check that passes where something changed is a finding**: a merge names the test or picture that shows its change,
  or adds it.

Why: one pass on the lane, the review and the merge proves one thing three times. A slow check is not run.

## Measuring

Green is the exit code (§green-is-exit-code). A figure is read on a quiet machine, its load beside it, and a flagged one
again against its base the same day before it is a regression. A bound is raised with headroom and its cause, never met
by changing what it measures (§performance-tested).

## Reviews

One a lane, by an agent that did not write it, given the diff, the design and what the change is for, never the lane's
conclusions. It looks for what tests cannot say: the wrong thing built, a rule of the design or a spec broken or
rewritten to match, code that need not exist. Of an optimization it asks what is now skipped, and tries the case where
that changes. It asks for no polish. Its fixes are reviewed again on core only.

## Findings, and when to stop

- **A failure**: something does not work, loses work, says something false, or moves what the person did not. Fixed.
- **Polish**: a word, a look, a size at one place. Listed for the maintainer's gate, never a lane of its own.
- **A kind seen twice** is not patched a third time: its cause gets one design, or it is listed.
- **The novice pass**: a fresh agent does a few tasks, each with what good looks like, from what a newcomer has (the
  app, or the specs and entries of a library). It runs <n> times (1, at most 3), after the last lane that changes what a
  person meets; then its failures are fixed once, and the gate follows, whatever the last pass found. Why: a fresh
  reader always finds something: one work ran 16 rounds, and the maintainer found in minutes what they missed.
- **Raised unasked**: a fix lane whose review finds as much as it fixed; a stage's second fix lane; a lane three times
  over its size. The orchestrator stops, says what does not converge, and recommends.

## Seeing it

What is drawn is looked at on real examples, as an app composes it, at every size it supports, playing where it moves,
from clean settings, in <the tool>, never the maintainer's own browser. A gesture is made as a person makes it. A look
is evidence, a reading of the code is not. Why: faults of composition pass every part's own tests.

## The maintainer's words

A rule, a complaint or a wish becomes an item of `findings.md` the same turn, quoted; said "in general", a rule of the
design. A brief that changes behaviour reads the design's sentence on it first. Why: what is not written is said
twice, and a guessed cure can undo a design.

## Gates

A gate stands in the checklist after everything it judges, never before work that goes on without it. Why: work behind
it looks undone.

It brings the close check, a short report (what merged, the figures, what is open) and one sheet of every decision
needed, the real choices first, each with a recommendation. The maintainer uses what was built. What they decide is
written into the design in the same change. When they are away, on their word, work goes on as recommended, each
decision listed.

## Records

`state.md` (where it stands, one screen), `checklist.md` (a tick means merged, made in the merge's commit),
`findings.md` (a row a lane, the open items, the questions). Specs and designs change in the commit that changes the
behaviour. Nothing else is written while the work runs.

## Always

- A rule no source gives is asked, not built; a design's or spec's rule changes by asking, not by editing it to match.
- A package the work does not own is not edited: the need is a row in <the upstream list>, with its evidence.
- At most <n> agents (3), one wide or slow command at a time: `check` holds its lock, and has a limit;
  a lane waiting over ten minutes says so. Hourly the orchestrator looks at a long lane, and reports one that mostly
  waits. Why: together they make flakes look real; waits hide.
- Two lanes never write one file. The orchestrator alone writes <the hot files>. No `git stash`: worktrees share it.
- No push, pull request, download or fetch without the maintainer's word; a refused permission goes to them.
- What was started here (an agent, a server, a worktree, a watcher, always with a limit) is stopped and removed here; nothing
  unmerged is deleted without the maintainer's word.

## Merging another line

What it breaks for an app is read first; types are checked before tests; each app is opened on real content before the
merge is recorded. A contribution is merged as its own head before files it touches are split. A squash-merged main line
replaces the local base, the old tip kept as a branch.

## Finalize

The unticked items run, cut or carried; designs, specs and the TODO true; the close check; the record, with agent-hours
by kind and lines added and deleted; the fold-back, each proposal naming the rule it changes and its cost; `state.md`'s
closing line; the next plan. Why: a fold-back that only adds makes the next work slower.
