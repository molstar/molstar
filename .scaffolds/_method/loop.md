# Loop: <work id>

<!-- The template for a work folder's loop file (§loop-file), written from the slices that built Seq*: each rule below
     carries a fold-back the author merged. Copy it to `.scaffolds/<name>/execution/<work-id>/loop.md`, replace every
     <placeholder>, and delete a section's comment once it is filled. Cut a section only where the work has no such
     step (a work that draws nothing has no look, no mock and no novice pass); say so in one line. -->

Governs the implementation of `plan.md` (§loop-file), item by item of `checklist.md` (§plan-and-checklist). The
orchestrator is the session that runs this loop; lanes are subagents it starts. Read this file and `state.md` before
every step. <!-- Name the loop this one descends from and the
fold-back it applies ("the <previous> slice's loop with its fold-back, B1–Bn, applied"), so the rules have a source. -->

A work that runs on the author's word, step by step, with no Gate 0, still writes `plan.md` from the author's brief
and `checklist.md` before its first item, each new step adding its line as it is decided. Why: a work whose plan and
checklist were written at its end from its commits left nothing to pick from or check against (Meso\* slice-6).

## Lanes at once

<!-- How many lanes run together, and who set it: the author changes this line, the loop never does. -->

**<n> lanes at once** (the author, <date>: "<their words>"). What runs together is limited by files, not by kind
(plan, Order and parallelism): never two lanes in one file, never two on <the parts one lane owns at a time>, never
two heavy test runs at once. Memory bounds them too: a lane runs its own folders' tests with at most two workers, and
the orchestrator runs the full lanes at a merge, one command at a time, never beside a lane's run (slice-7: three lanes'
full runs nearly exhausted the machine).

- **A lane that needs another's unmerged work merges that branch** rather than wait; the other merges first, and the
  brief says so (two lanes so landed with no rework). This is for a branch the lane needs at its start: a change the
  orchestrator makes on the scaffold while a lane runs reaches it by the lane's merge first and a follow-up branch
  from the scaffold, never by a merge into the lane's branch. Why: such a merge was refused by the permission system
  mid-lane, and the follow-up branch landed cleanly (slice-2's STRUCT).
- **Every agent counts**: a lane's reviewer and fix round count as that lane, and so does every other agent the
  orchestrator runs (a review of designs, a measurement, a draft). Before starting one, the orchestrator lists what
  runs, with start times, in `state.md`'s In progress, and takes a finished one off it.
- **The orchestrator stays in its own directory**: every command it runs on a lane's tree names it, by absolute path
  or `git -C <worktree>`, `pnpm -C <worktree>`; never a bare `cd` into a lane's worktree. Why: a `cd` moved the
  session's working directory, and the next commands ran against the wrong tree until it was noticed.
- **Lanes never stage or commit on a shared checkout**: a lane reports the paths it changed; the orchestrator
  stages and commits those paths only (`git commit -- <paths>`), never a whole tree. Why: on Struct\*'s foundations
  one lane's lines landed in another change's commit, and a staged copy could differ from the tree.
- **A lane's model follows its scope**: a closed item list and named outputs (a fix lane, a showcase,
  a pure split, a fast review) runs on the fast model; a lane that builds a design's core (<the language, the model,
  runtimes on untrusted input>) and its independent review keep the strong one. The brief names the model, the
  findings row records it; the orchestrator's look and checks gate both alike.
- **One agent in the browser pane at a time**; a hidden pane is read by text. A lane opens one tab and closes it at its
  report; the orchestrator closes a lane's tabs at its merge. Why: finished lanes' tabs filled the pane (slice-6).
- **One wide test run at a time**: perf, heavy and whole-lane runs never together, across lanes and the orchestrator,
  and across works run at once on one machine (a line in their shared notes while one runs). Why: wide runs together
  reached load 85 and timed tests out (slice-6); heavy rows failed under parallel works' load and passed alone.
- **A report may predate a message**: after a SendMessage, a lane's answer is its next notification. Why: two
  approvals crossed a report (slice-6).
- **Owners resumed while warm**: a lane in an area someone built goes to that agent (a new brief, worktree and branch,
  reset first) only while its cache is warm (last turn within about an hour, or a small context); a cold owner's area
  gets a fresh agent briefed from its records; the queue runs an owner's lanes and an area's follow-ups back to back;
  reviews stay fresh; an engine change found mid-slice goes to the agent that found it. Why: rebuilt context cost more
  than a resume, and a cold resume more than a fresh read.
- **Nothing left running**: a look's server stops when the look ends, one at a time; each merge sweeps stray dev
  servers and watchers. Why: background processes piled up (a Storybook ran four days).

## Design lanes

A design that the plan marks foundational (what every later lane builds on) gets two independent reviews: lane →
fresh review → revision → fresh re-review of the revision only (its diff and the machinery it adds) → a final round
with no further review. Each reviewer reads the drafts and their mock, never the lane's report or an earlier review's
verdict. Why: the first review found six must-changes the lane missed, the re-review three the revision itself
introduced; a third round was not needed (Meso\* slice-6).

## Each step

<!-- The orchestrator's cycle for one lane, from pick to record. Every step is a rule a slice paid for; keep its
     order: the look and the review come before the merge, never after. -->

1. **Read** `state.md`, `checklist.md`, `gaps.md`, `drift/` and `fixes.md`. If `state.md` is missing, rebuild it from
   `plan.md`, `checklist.md` and the git log.
2. **Pick** the next unticked items of `checklist.md` whose dependencies are merged (plan, Order and parallelism),
   within the limit above, counted from the list of what runs. At a fix point a <fix lane> takes the open items of `fixes.md`;
   **classify before logging**: a finding that matches one already fixed is the class's item
   (its rule in the design or `_spec` it belongs to, a sweep test over every case the rule covers, briefed to a strong
   lane), never a new line per instance.
3. **Brief**: every lane has its brief in `briefs/` ([brief.md](brief.md)), its base set to <the integration branch>'s
   head and the files it names checked to still exist. An item that changes existing behaviour quotes the spec line it
   changes and the author's words; the rest stays as the spec says (a brief's wording made a regression, slice-6). A
   lane commits its manifests, references, lockfile and lint blocks in one commit of their own, listed in its report
   with any rule it broke.
4. **Start the lane** in a worktree the orchestrator made and installed, with the dependencies its brief names already
   added (a lane never edits a manifest or installs), on `<prefix>/<lane>` cut from <the integration branch>,
   the brief its whole instructions and the model it names. Its first step is `git reset --hard <the integration
   branch>` (a worktree can start on a stale base), then `git log --oneline -1` shows the head commit its launch names, or
   a later one, or it stops: a stated commit is checkable, a stated step gets skipped. It commits small green steps on its branch (§commit-often), never
   merges, never edits the work folder or a hot file (§lanes-report-not-write, §orchestrator-owns-lockfile), and
   writes only in its worktree and its own temporary space.
5. **On a lane's report**, never trust it as proof:
   - **base**: the head commit its launch named is an ancestor of its branch (`git merge-base --is-ancestor`).
   - **check**: run its checks yourself on its branch (Checks, below), with its own quick-lane time for the folders
     it touched (<budget> a folder; a lane over it moves its slow tests, a quick representative kept, before its
     review). A red check goes back to the lane once; red twice after a fix stops the lane and comes to the author. A lane that
     touches module-level state (a registry, a layer stack, a config default) has run its package's quick lane three
     times, one shuffled (`--sequence.shuffle`), and the merged tree runs it so again: leaks between files show only so.
     Green is exit 0: an unhandled error fails the run whatever its test count; a check asserts it measured what it
     claims (its pages, rows or cases above zero). The lane ran `file-size`, the
     workspace check and lint before its review, so the review spends no finding on them.
   - **items landed, not reported**: tick each numbered item of the brief against a test or an output by name in the
     findings row (`features-planned.ts --brief` fails an item the row leaves unanswered); an unticked item goes back to
     the lane or into `fixes.md`. A design's "Built" note lists ticked
     items only.
   - **look**, when something is drawn: the orchestrator looks itself, every time and before the merge, in a
     **visible** pane at 800 and 1440, light and dark, at least one story composing the part as an app would (several
     on one grid, in a docked layout, stacked); a layout rule no story shows is a browser-tier case (slice-7: every
     look bug passed its review and jsdom, found after the gate) (a hidden pane is never evidence: the pane's state
     read before every look and the pane shown, the findings row saying "visible"; a finding was once logged from a hidden pane, where no frame runs until an input). For an
     interactive part it drives each gesture of the part's matrix row
     with real pointer events (click, a pointer path for hover, a press that could start a drag, keys) and says what
     each did, compared with the design's mock, gesture by gesture. A screenshot is evidence only
     with a second one after the pointer moved off, or with the DOM or the pixels agreeing.
     It runs when the review lands, its items joining the review's fix round (a follow-up lane is for the author's
     later finds), walks the product's core tasks in the app with live data, beside the lane's stories, and reads every
     new person-facing string. Look items
     are proven by the layout check in a real browser (every story, two widths, both themes) or this look, never by
     jsdom alone. A look item names its controls, and the look uses each in a fresh tab of the built app; reading the
     code or the tests never proves one (two "done" items were broken, Struct* slice-5). A story that shows a
     command's control has a smoke test running it through the real keymap (an undo key was dead in every story of a
     slice whose model tests passed).
   - **review**, of every lane that adds behaviour, whatever its tests say (four lanes with green tests held 26 bugs a
     review found); a lane of a few lines (one option, a short fix list) may be read by the orchestrator instead, who
     says so in its findings row: a separate reviewer **in a worktree of its own, installed as a lane's**, running the lane's new tests
     once on the parent (a "red on parent" checked, not read), given the diff, the designs and the screenshots,
     never the lane's conclusions; fast by default, strong where the lane designs a command or a shared pattern or
     touches the read policy or the engine (a pure split adds the "no behaviour change" check); aimed at what only a
     read finds, leaving looks,
     the composition and sizes to the look and the checks; its cost goes in the findings row. Its unverified items go
     back to the lane with the confirmed ones, as "check and fix if real", each verified by a test (18 of slice-2's
     were real). It checks:
     - the design followed: its rules, its Configuration table, its matrix cells;
     - host neutrality: nothing the host owns taken (<the undo stack, the keymap, the chrome, the animation loop>);
     - minimal code and module size (§module-size): reuse before new helpers; a file past 800 lines is a question in
       the report, past 1500 a failure;
     - a shared piece tested with its two consumers, live in one test;
     - what is drawn against the data, and a new placement's primitives each inside its box on every backend (box tests
       passed while a ring drew half outside its band); each edge case the brief names in a test title;
     - a test over lazy parts awaits them before the gesture it measures (a flake under fake timers suspects a late
       part or a real clock first);
     - a changed test expectation explained against the design;
     - a configured value never replaced at runtime: an adaptation is an option (§settings-as-set);
     - each fix's test failing on the fix's parent (a fix of an unreachable state says so instead);
     - a lane that rewrites text across many files (citations, ids, links): the identifiers it touched (`EC-<n>`, rule
       ids, spec sections), the set before and the set after, from its report, compared; one gone with no reason is a
       finding. Why: a rewrite of 240 citations dropped one id that was still cited elsewhere, and every check passed.
   - **fix round**: one round (SendMessage to the lane), or the orchestrator's; a finding that is a design question
     becomes a drift note. The calls the orchestrator sends with the findings (a behaviour decided, a rule chosen) are
     listed, one by one, in the re-review's prompt as behaviours to verify, each met or not with file:line (slice-5: a
     re-review found two of four calls not built behind green checks).
   - **merge** with `--no-ff`; its result read before anything runs on it (its exit and `git status` for unmerged
     paths, the output never filtered to a few lines: slice-6, a conflict hidden by a filtered output, the checks run on
     an unmerged tree), after the size check shows no failing row on the merged tree (read its rows, never only
     its exit code); a merge that conflicts is aborted, and the lane merges <the integration branch> in and resolves.
     The merge commit names the lane and the review's refuted or unfixed findings, and why. Then apply the hot-file
     changes the lane asked for; lower the file-size baseline (`file-size.ts --update`) when a listed file shrank;
     delete the design's mock when this merge lands the built view; install, run the checks (the scaffold's too) on the
     merged tree, scoped to what the merge changed (the changed packages, the product's packages that import them, the
     touched views' layout; the wide run at gates and the close, §tests-replace), remove the lane's worktree and branch. The orchestrator
     stages by path, never `commit -a` or `.`, and
     keeps its own scripts in its scratchpad. The merge checks include the layout and fidelity sweeps where the work
     has them (a replaced action run with the old defaults, its request compared with the old builder's) and the
     app's tests for what the app composes. Size budgets are loose tripwires the orchestrator raises at
     the merge, named in its commit; performance and allocations gate.
   - **record**: the lane's row appended to `findings.md` ([findings.md](findings.md)): the model, the items answered
     (`<n> ✓ <proof>` or `<n> ✗ not landed: <where it went>`, one per numbered item, checked by `features-planned.ts
     --brief <brief.md> --findings <findings.md>`), the review's and the look's findings by kind (bug, missing
     design, look), who looked and at what; its drift, gaps
     and followups into `drift/`, `gaps.md` and `followups.md`; its line of `checklist.md` ticked with the merge
     commit.
   - **features**: the lane's built rows in <the features table> moved to built, with their links, in the merge's
     commit or the next.
6. **Drift** (§drift-notes): where code and a design disagree, write `drift/<topic>.md` ([drift-note.md](drift-note.md)).
   A drift note is a gap: asked at the next gate, never left for the close.
7. **The author's findings**: a look or a bug that needs no design goes into `fixes.md` (what is seen, where, the kind,
   the author's words) for the next fix point; one that blocks their use jumps the queue; one that needs a design is a
   drift note asked at once.
8. **What is drawn** lands with its <example view> and a headless twin composed as the <example view> composes it, on a
   fake clock.
9. **Designs and their pages move together**: a change to an agreed design updates its file and <its published page>
   in one commit.
10. **Tick and rewrite**: tick `checklist.md` with the commit of every item that landed, and rewrite `state.md` in
    place to where the work now stands (never appended: what happened is in git, the ticks and `findings.md`), after
    every merged item, before starting a new lane, and before stopping. `plan.md` is not touched; a re-plan is a dated
    line at its end, with the author's word. Commit the work folder (orchestrator only).

## Pausing

<!-- What happens when the author pauses or usage runs short, so a cold session can pick the work up. -->

No new lane starts; running lanes finish or are stopped with their branch committed; `state.md` is rewritten for a
cold pickup (where it stands, what runs, the next steps, the open questions) and committed.

## Running while the author is away

<!-- What the loop may decide alone. Keep the limits: an API change and a use gate are never decided this way. -->

When the author says to continue without them, the loop runs through the gates without waiting: a decision a gate
would ask for is made as recommended and listed in `gaps.md`; the stop conditions still stop it; a public API change
beyond what a design agreed is never decided this way; use gates are deferred, not passed (§used-before-done).
Before such a run starts, the plan's design drafts are agreed, or the lanes that build on them move after the run;
the plan says which lanes the author's absence stops (slice-5: a third of a slice's work waited on a design no one
had agreed).

## Merging another line

When <the integration branch> takes a merge from another line (the main line), the orchestrator reads the merged
line's breaking entries for what an app must now compose (a registry entry, an option, a default made opt-in),
searches each app's composition sites for it, and opens each app at its real content before the merge is recorded.
Why: a main-line change made a canvas's effects opt-in; an app passed none and drew without them for a day, unseen by
every check (slice-5).

A squash-merged main line replaces the local base branch; it is not merged into it: check that nothing on the local
base is missing from the remote (the files the remote lacks), keep the old tip as a named branch, reset the base to
the remote, and let the work branch merge the remote, taking the remote's side in packages the work never edits.
Why: merging a squashed line into a base holding its pre-squash history conflicted on every file it touched (Meso\*
slice-6). After any such merge every type-check runs before the tests, the Storybook's included: a shared package's
change broke only a Storybook's types (Meso\* slice-6). A test or fixture held apart for another package's gap names
that package's item (its TODO line or need), and the merge greps for those names, so a fixed gap is found by name, not
by a failing test (Meso\* slice-6).

## Sessions

A session that starts work on another session's say names that session and quotes the author's words that allowed it;
"presumably via" is not a go-ahead, and a session never reports a go-ahead it did not relay. Why: two lanes were
reported as started "presumably via" a session that had relayed nothing about them (Meso\* slice-6).

## Gates

<!-- What every GATE in the plan runs and reports. Timing is read on a quiet machine only: every timing miss the slices
     recorded was load. -->

At every `GATE` in `checklist.md`:

- all of Checks on the merged tree, green by exit code with a non-zero test count (§green-is-exit-code);
- the quick lane's time per touched folder and in total, on a quiet machine (`uptime` under <n>) **with no lane
  running**; a test that fails once under load is run again alone and listed as a flake to watch, a second failure is
  a fix lane's;
- the heavy lane alone (no other run beside it), the load average noted beside each rate; a row that fails above the
  machine's core count is run again alone before it is a finding; a bound under <n> ms runs isolated in its worker,
  and no bound is raised to pass under contention;
- the allocation tiers: no avoidable allocation in a warm frame (a small constant with a stated cause passes), a
  regression fixed before the gate passes;
- the sizes against the plan's budgets (a number a stage, from its designs); a growth past one is trimmed first, then lazy-loaded
  only where it is rare, then raised with its cause; never met by loading late what the first interaction needs (a
  control's name, the focus's place, what a key does), which is asked of the author (slice-4: a trim made both arrive
  a tick late, reverted). Timing and allocation bounds are hard: never loosened to land a
  lane;
- a check a lane found red at its base gets an owner here (`fixes.md` or the fix point's brief), never only a followup;
- drawing checked against the data in every view the stage touched;
- the real-layout cases the briefs named (cut text, sticky heads, a part within its box, the focus in a frame), run by
  the orchestrator in the browser tier: jsdom has no boxes (slice-4: nine bugs on green jsdom tests);
- the interaction matrix's cells the stage fills: a cell built (a test names its gesture), or "no, because" stated;
- the gaps and drift notes raised since the last gate, each a yes or no with a recommendation;
- **the shared parts played inside each app that composes them** (the look gate, before the sheet goes to the
  author): each app opened at its real content, light and dark, and the parts' chrome checked against the app's own
  (alignment, size, ink, which mode); not only the package's stories. Why: the authors found six look items in an
  app's use of a shared part within minutes, after the stories had played clean (slice-2);
- a short report to the author: what merged, the checks, screenshots from a visible pane, the representatives' numbers,
  the sizes, the decisions needed. The gate's row goes into `findings.md` and its line of `checklist.md` is ticked. The
  loop continues unless a decision is needed.

**A review gate** keeps a file: the author's remarks filed as they come (where, saw, expected, the screenshot), diagnosed
where cheap, never fixed on the way; the next plan is written from it.

**A design gate** (the gate that agrees drafts into `design/`) adds, before the author is asked:

- **the code mocks compile**: the public API as types and every draft's code examples compiled against them, so a
  disagreement between drafts, or with the libraries' real types, fails the build first (Struct\*'s code mocks found
  about forty that four reviews and the gate missed); every typed path (an overload, a typed table) has a negative
  probe (`@ts-expect-error` on a wrong call), so a typing that loosens fails too, and a lane that changes the API keeps
  a strong review;
- **one gate sheet**: every open question with its recommendation, the ones the author's earlier words already
  answer marked, so the author answers "as recommended, except …" (Struct\*'s 115 items in one line); it ends with where each
  answer goes (a file or a lane), so the answer becomes briefs in one commit;
- **promotion as a checked step**: the drafts copied into `design/` (the drafts stay as the record), their relative
  links rewritten (never example links inside text), numbered spec citations written as words, a Defaults section
  where the check asks, the designs without a package yet in `designs-in-specs.json`'s `pending`, every check run
  before the gate's commit.

**The novice pass** runs after the last lane that draws: a light agent plays a user in a visible browser with a task
script per new view (a pointer path onto each menu and submenu), split by groups from the start. The orchestrator
compares what it finds with the design's mock, gesture by gesture, and reproduces every bug it reports in a
visible pane before placing it. The novice's brief names its tools' limits (an instant drag sees no target, no wheel,
the preset viewport for clicks); a drag finding is reproduced with a stepped pointer path or a browser-tier case
(slice-7: three drag findings not reproduced). **Use is continuous**: the author's use as lanes
merge is the use gate. At both, each finding is fixed or placed (`fixes.md`, a lane, the TODO, a drift note) and
counted by kind in a row of `findings.md`.

## Checks

<!-- The exact commands, each its own line, from the repository root: the repository's, the principles package's three,
     the method's (each with `--instance .scaffolds/<name>`) and the instance's own. Say which read the git index (stage
     first) and which run only at gates or finalize. -->

```sh
<the repository's tests for the touched folders>
<the type check, lint, format check>
node .scaffolds/principles/_checks/principles-ids.ts --package .scaffolds/principles --instance .scaffolds/<name> --allow '<regex>'
node .scaffolds/principles/_checks/paths-check.ts --allow '<regex>'
node .scaffolds/principles/_checks/merge-gate.ts --package .scaffolds/principles --instance .scaffolds/<name>
node .scaffolds/_method/_checks/<check>.ts --instance .scaffolds/<name>
node .scaffolds/<name>/_checks/<check>.ts
```

A test that fails once is run again with a seeded shuffle of its folder (`--sequence.shuffle`, the seed in the
report) until it fails again, and its leak fixed where it is; one not reproduced in 20 seeded runs is named, not
guessed at (slice-6: two flakes found their causes this way).

## Stop and ask the author

<!-- What stops the loop. The first four held in every slice; add the work's own (a dependency it may not change, a
     download, what the host owns). -->

- a permission refused (report the action and why; never work around it, §refusals-to-author);
- a check red twice after a fix;
- a design question a drift note cannot settle by the designs;
- a public API change beyond what a design agreed;
- the network (a fixture recorded from a service is asked before the first fetch; tests never reach it);
- a test, performance or size budget that cannot be met without changing a design;
- <what the host owns that the work may never take>.

## Finalize

<!-- The close, in order. The fold-back is a step of every close; the work folder stays. -->

The work folder stays in `.scaffolds/<name>/execution/<work-id>/`, closed and kept, never moved or deleted unless the
author says so; `records/<work-id>/` holds only the record file. It starts from `checklist.md`'s unticked items, each
run, cut by the author's word or carried to the next plan, and ticked so ("cut (the author, <date>)", "carried"). Then:

1. **Reconcile**: designs and their pages; `drift/` emptied (each note resolved and deleted, or turned into a
   followup); `followups.md` filed (each an issue or a line in <the TODO>) and cleared; the `_spec`s and
   their Configuration tables; `status.md`, the features rows, the edge cases' outcomes; `fixes.md`'s open items fixed
   or placed; the tests pruned (§tests-replace).
2. **Fold back**: `foldback.md` ([foldback.md](foldback.md)). The author decides on its own line; what was decided is
   applied and committed before the record.
3. Run the gate once more.
4. Write the record ([record.md](record.md)) in `.scaffolds/<name>/records/<work-id>/`, tick FINALIZE, end `state.md`
   with "Closed <date>: <record file>" in the same commit, and edit nothing in this folder after that. The closed-work
   check fails a closed folder with an unticked line.
5. Write the next plan with what this work taught.
6. **Clean up**: every merged lane's worktree and branch removed; screenshots only in ignored `shots/` folders, never
   committed (a branch's history checked before its first push); a parked lane's kept and named in the record;
   nothing unmerged deleted without the author's word.
