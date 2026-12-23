# Loop: <work id>

<!-- The template for a work folder's loop file (§loop-file). Copy it, replace every <placeholder>, delete the comments
     once filled. Cut a section only where the work has no such step, and say so in one line (a work that draws nothing
     has no look and no mock; it still has its novice pass). A rule stands once: here, in the template this file points
     at, or in the principles, cited by id. Each keeps a one-line why; its evidence is in its fold-back. -->

Governs the implementation of `plan.md`, item by item of `checklist.md` (§plan-and-checklist). The orchestrator is the
session that runs this loop; lanes are subagents it starts. Read this file and `state.md` before every step.
<!-- Name the loop this one descends from and the fold-back it applies, so the rules have a source. -->

**The plan and checklist come first**, even for a work that runs on the author's word with no Gate 0: written before its
first item, each new step adding its line as decided. Why: written at the end, they leave nothing to check against.

## Lanes at once

**<n> lanes at once** (the author, who alone changes it, <date>: "<their words>"; §parallelism). What runs together is
limited by files, not by kind (plan, Order and parallelism): never two lanes in one file, never two on <the parts one
lane owns at a time>.

- **Every agent counts**, a measurement or a draft too: listed in `state.md`'s In progress before it starts.
- **Models by scope** (§model-per-task): the strong one for <the work's design cores> and their reviews, the fast one
  for closed item lists. The brief names it, the findings row records it.
- **A lane that needs another's unmerged work merges that branch** at its start, and its brief says so; the other merges
  first. A change the orchestrator makes while a lane runs reaches it by a follow-up branch after its merge, never by a
  merge into the running lane's branch. Why: such a merge moves the tree under its agent, and can be refused.
- **The orchestrator stays in its own directory**: a command on a lane's tree names it (`git -C <worktree>`, `pnpm -C
  <worktree>`), never a bare `cd`. Why: a `cd` persists, and the next commands run against the wrong tree.
- **On a shared checkout a lane never stages or commits**: the orchestrator commits the paths it reports. Why: one index
  mixes two lanes' lines in one commit.
- **Owners are resumed while warm** (§reuse-agents): a lane in an area someone built goes to that agent (a new brief,
  worktree and branch, reset first) only within about an hour of its last turn or with a small context, else a fresh
  agent is briefed from its records; its lanes are queued back to back, and a review is always fresh. Why: rebuilding a
  cold context costs more than a fresh read.
- **A report may predate a message**: a running lane's answer to one is its next notification.
- **A go-ahead between sessions is quoted**: a session that starts work on another's say names it and quotes the
  author's words that allowed it (§authors-words-decide). Why: "presumably via" starts work nobody approved.

## Design lanes

- **A part starts from what already works.** Before any design of a view, a gesture or a drawing, a survey reads the
  base libraries, the sibling apps and the sources, and lists what is reused, adapted or written. Why: without one, a
  surface rebuilds what exists, worse.
- **A foundational design gets two independent reviews** (the plan marks it: every later lane builds on it): lane →
  fresh review → revision → fresh re-review of the revision only (its diff and the machinery it adds) → a final round
  with no further review. A reviewer reads the drafts and their mock, never the lane's report or an earlier verdict.
  Why: the second finds what the revision introduced.

## Each step

1. **Read** `state.md`, `checklist.md`, `fixes.md`, `gaps.md` and `drift/`. A missing `state.md` is rebuilt from the
   plan, the checklist and the git log.
2. **Pick** the next unticked items whose dependencies are merged, within the limit above. At a fix point a <fix lane>
   takes the open items of `fixes.md`. Lanes that apply one gate's answers land through one integration branch, merged
   once, so the work never holds half of them.
3. **Brief** ([brief.md](brief.md)): its base is <the integration branch>'s head, and the files it names are checked to
   exist. An item that changes existing behaviour quotes the spec line it changes and the author's words. Why: a brief's
   loose wording becomes a regression.
4. **Start the lane** in a worktree the orchestrator made and installed, on `<prefix>/<lane>`, the brief its whole
   instructions. Its base already holds what a lane may not edit: the dependencies the brief names, and each new package
   entry registered with a stub (the export, the `_test` null, the references, the lint block tried against the imports
   the brief names). Why: entries registered later leave a lane blocked or unchecked.
5. **On a lane's report**, never proof by itself:
   - **base**: the head its launch named is an ancestor of its branch (`git merge-base --is-ancestor`).
   - **check**: run its checks yourself on its branch, with its quick-lane time per touched folder (<budget> a folder; a
     lane over it moves its slow tests, a quick representative kept). A red check goes back once; red twice after a fix
     stops the lane and comes to the author.
   - **items landed, not reported**: each numbered item of the brief ticked against a test or an output by name
     (`features-planned.ts --brief`); one with no proof goes back to the lane or into `fixes.md`. A design's "Built"
     note lists ticked items only.
   - **look**, when something is drawn: the orchestrator's own (Seeing it), started when the review lands, its items
     joining the review's fix round.
   - **review**, of every lane that adds behaviour, whatever its tests say: a fresh agent, in a worktree of its own,
     given the diff, the designs and the screenshots, never the lane's conclusions; fast by default, strong where the
     lane designs a command, a shared pattern or a core. It runs the lane's new tests once on the parent. A lane of a
     few lines the orchestrator may read itself, its row saying so. It checks that the brief's Items and How were met,
     and what only a read finds: the design followed (its rules, its Configuration table, its matrix cells); nothing the
     host owns taken (<the undo stack, the keymap, the chrome, the animation loop>); minimal code, reuse before new
     helpers (§module-size); what is drawn against the data, each primitive inside its box on every backend; a changed
     test expectation explained against the design; a configured value drawn as set (§settings-as-set); no behaviour
     change in a pure split; each path taken only past a limit, and each option's ends, forced by a test (as a thread's
     Close, [thread.md](thread.md)).
   - **fix round**: one, by the lane or the orchestrator. The review's unverified items go with the confirmed ones, as
     "check and fix if real", each settled by a test; a design question becomes a drift note. Calls the orchestrator
     adds are listed in the re-review's prompt, each met or not with file:line: one nobody re-checks goes missing behind
     green checks.
   - **merge** (§merge-one-at-a-time) with `--no-ff`, its result read before anything runs on it (the exit, `git
     status`, the output unfiltered); on a conflict it is aborted, and the lane merges <the integration branch> in and
     resolves. In order: the hot-file changes the lane asked for, applied; install; the checks on the merged tree (the
     scaffold's too), scoped to the changed packages, their consumers, the touched views' layout and the fidelity sweeps
     the work has, the wide run left to gates and the close (§tests-replace); the size rows read, not only their exit
     (Measuring), the file-size check's among them: a file the lane takes past its limit split in the lane, or deferred
     at the merge by the author's word and named in `fixes.md`; the file-size baseline lowered where a file shrank; the design's mock deleted when its built view
     lands; the lane's servers and tabs stopped, its worktree and branch removed.
   - **record**: the lane's row in `findings.md` ([findings.md](findings.md)), its drift, gaps and followups filed, its
     features rows moved to built, its checklist line ticked with the merge commit.
6. **Drift** (§drift-notes): `drift/<topic>.md` ([drift-note.md](drift-note.md)), asked at the next gate.
7. **The author's findings** go into `fixes.md` ([fixes.md](fixes.md)), one that blocks their use jumping the queue; one
   that needs a design is a drift note asked at once.
8. **What is drawn** lands with its <example view> and a headless twin composed as that view is, on a fake clock.
9. **Designs and their pages move together**: an agreed design's change updates <its published page> in one commit.
10. **Tick and rewrite**: after every merge, before every new lane and before stopping, tick `checklist.md` and rewrite
    `state.md` in place (§state-file); commit the work folder by path.

## Seeing it

- **In a visible browser.** The pane's state is read before every look and the pane shown; the findings row says
  "visible". A hidden pane may be read for its DOM and text, never for a look, a frame, a timing or a gesture. Why: no
  frame runs in a hidden page until an input.
- **One agent in the pane at a time**, one tab each, closed at its report; a look's server stops when the look ends.
  Why: two drivers move one page.
- **What is looked at**: 800 and 1440 wide, light and dark; the lane's stories, one composing the part as an app would;
  then the app itself with live data, the product's core tasks walked and every new person-facing string read. Why:
  faults of composition pass a part's own stories.
- **Gestures by real pointer events**: each gesture of the part's matrix row (click, a pointer path for hover, a press
  that could start a drag, keys), what each did compared with the design's mock. A screenshot is evidence only beside a
  second one after the pointer moved off, or with the DOM or the pixels agreeing. Reading the code proves no look.
- **What a person sees or does is done only when used.** Such an item closes by a walkthrough of <the work's examples>
  in a fresh tab of the built app, after its last change (<the moves: open, zoom, reset, hover, select, undo>; frame
  times, long tasks, memory, screenshots), its done-line naming the examples and moves. A fix is seen across the
  examples and moves that showed its fault, never in one view, and is reported to the author only once the served
  bundle is checked as built after its commit. Why: a lag, a blink or a drift passes headless tests; a watcher may not
  have rebuilt.
- **Real boxes need the browser tier**: cut text, a sticky head, a part within its box, the focus in a frame, each a
  browser-tier case (two widths, both themes), since a headless DOM has no boxes. A story that shows a command's control
  has a smoke test running it through the real keymap.
- **The novice pass** ([workflow files](../principles/_core/patterns/workflow-files.md#use-and-the-novice-pass)) is in
  every work: after the last lane that draws, a task script per new view; where nothing is drawn, the plan's case done
  from the specs and entries alone, no tests and no scaffold. Its brief names its tools' limits (an instant drag sees no
  target); a drag finding is reproduced by a stepped pointer path, a code one in the smallest script. After the fix lane
  a fresh agent does the same tasks, until a pass finds no bug and no missing helper. Why: a review reads code against a
  brief, and never asks whether a stranger can do the case.
- **The author uses each part as it merges** (§used-before-done). Findings, theirs and the novice's, are each fixed or
  placed (`fixes.md`, a lane, the TODO, a drift note) and counted by kind in a row of `findings.md`.

## Measuring

- **Green** is §green-is-exit-code; an unhandled error fails a run whatever its count, and a check asserts it measured
  what it claims (its pages, rows or cases above zero).
- **One wide run at a time** (perf, heavy, a whole lane), across lanes, the orchestrator and other works on the machine,
  a line in their shared notes while one runs. A lane runs its own folders' tests with at most two workers. Why: wide
  runs together time out tests and exhaust memory.
- **A time is read on a quiet machine**, the 1-minute load under <n> whoever makes it, the load noted beside the figure;
  a bound under <n> ms runs isolated in its worker. A miss above that load is run again alone before it is a finding.
- **A measurement in a page runs alone**: read by observers, no other script in the page, in a shown page whose frames
  are not throttled. Why: a probe measures itself, and a hidden page's frame gaps mean nothing.
- **A bound is raised with headroom and its cause**, never met by changing what it measures, never raised for a miss
  under load. The orchestrator raises a check's size tripwire at the merge, named in its commit; a size target, a time
  or an allocation is asked of the author at the gate (§performance-tested). Why: a bound bent to pass guards nothing.
- **A size that grew** is trimmed first (its largest contributors read), then lazy-loaded only where it is rare, then
  raised; never met by loading late what the first interaction needs (a control's name, the focus's place, a key). A
  warm frame allocates nothing avoidable; a small constant with a stated cause passes.
- **A test that fails once** is run again alone. Red again: a bug, fixed. Green alone: its folder run with a seeded
  shuffle (`--sequence.shuffle`) until it fails again, its cause fixed where it is, the seed in the report; not
  reproduced in 20 seeded runs, it is a flake to watch, named in `findings.md`; its next failure is a fix lane's.
- **Module-level state** (a registry, a layer stack, a config default): a change that touches it runs its package's
  quick lane three times, one shuffled, on the lane and again on the merged tree. Why: leaks between files show only so.

## Gates

At every `GATE` in `checklist.md`, with no lane running; the loop goes on unless a decision is needed:

- all of Checks on the merged tree, the quick lane's time per touched folder and in total, the heavy lane alone, the
  allocation tiers and the sizes against the plan's budgets (Measuring);
- the browser-tier cases the briefs named, drawing checked against the data in every view touched, and each app that
  composes a shared part opened at its real content, the part's chrome against the app's own (alignment, size, ink,
  which mode), before the sheet goes to the author (Seeing it);
- the interaction matrix's cells the stage fills: built (a test names its gesture), or "no, because";
- a check found red at a lane's base given an owner (`fixes.md` or the fix point's brief), never only a followup;
- the gaps and drift notes raised since the last gate, each a yes or no with a recommendation;
- a short report to the author (what merged, the checks, screenshots, the figures, the decisions needed), then the
  gate's row in `findings.md` and its tick.

**A review gate** keeps a file: the author's remarks as they come (where, saw, expected, the screenshot), diagnosed
where cheap, never fixed on the way; the next plan is written from it.

**A design gate** (it agrees drafts into `design/`) adds, before the author is asked:

- **the code mocks compile**: the public API as types and every draft's examples against them, with a negative probe
  (`@ts-expect-error`) for every typed path; a lane that changes the API keeps a strong review. Why: the compiler finds
  what reviews of drafts miss;
- **one gate sheet**: every open question with its recommendation, those the author's earlier words answer marked, so
  "as recommended, except …" settles it; each answer names the design file it edits and the lane that applies it, and
  the design is edited in that same change. Why: else the design goes stale;
- **promotion as a checked step**: the drafts copied into `design/` (the drafts stay), links rewritten, spec citations
  in words, designs without a package yet in `designs-in-specs.json`'s `pending`, every check run before the commit.

## Checks

<!-- The exact commands, from the repository root; say which read the git index (stage first) and which run only at
     gates or the close. How a run is read, and what to do with a test that fails once: Measuring. -->

```sh
<the repository's tests for the touched folders>
<the type check, lint, format check>
node .scaffolds/principles/_checks/principles-ids.ts --package .scaffolds/principles --instance .scaffolds/<name> --allow '<regex>'
node .scaffolds/principles/_checks/paths-check.ts --allow '<regex>'
node .scaffolds/principles/_checks/merge-gate.ts --package .scaffolds/principles --instance .scaffolds/<name>
node .scaffolds/_method/_checks/<check>.ts --instance .scaffolds/<name>
node .scaffolds/<name>/_checks/<check>.ts
```

## Merging another line

When <the integration branch> takes a merge from another line (the main line):

- **What it asks of an app** is read first: its breaking entries (a registry entry, an option, a default made opt-in)
  searched for in each app's composition sites, each app opened at its real content before the merge is recorded. Why:
  an app that passes nothing for a new opt-in loses it, unseen by every check.
- **Every type check runs before the tests**, the Storybook's included. Why: a merge can break types alone.
- **A gap held apart names its item**: a test or fixture set aside for another package's gap names that package's TODO
  line or need, and the merge greps for those names. Why: else a fixed gap shows up as a failing test.
- **A squash-merged main line replaces the local base**, never merged into it: check that the remote lacks nothing the
  local base has, keep the old tip as a named branch, reset the base to the remote, and let the work branch merge the
  remote, taking its side in packages the work never edits. Why: pre-squash history conflicts on every file it touched.

## Pausing, and running while the author is away

**Pausing**: no new lane starts, running lanes finish or stop with their branch committed, and `state.md` is rewritten
for a cold pickup.

**Away**, on the author's word: the loop runs through the gates, each decision made as recommended and listed in
`gaps.md`. Stop and ask still holds, and use gates are deferred, not passed. Before it starts, the drafts its lanes
build on are agreed, and the plan says which lanes wait.

## Stop and ask the author

- a permission refused (§refusals-to-author);
- a check red twice after a fix;
- a design question the designs cannot settle, or a public API change beyond what a design agreed;
- the network (a fixture recorded from a service is asked before the first fetch; tests never reach it);
- a budget that cannot be met without changing a design;
- <the work's own: a dependency it may not change, a download, what the host owns>.

## Finalize

The work folder stays where it is, closed and kept (§reconcile-before-merge). The close starts from the checklist's
unticked items, each run, cut or carried, and ticked so ([checklist.md](checklist.md)). Then:

1. **Reconcile**: designs and their pages; the `_spec`s and their Configuration tables; `drift/` emptied (each note
   resolved and deleted, or a followup); `followups.md` and `fixes.md`'s open items filed in <the TODO>; `status.md`,
   the features rows, the edge cases' outcomes; the tests pruned (§tests-replace).
2. **Fold back**: `foldback.md` ([foldback.md](foldback.md)), decided by the author, what was decided applied and
   committed before the record. An item merged into the method rewrites its rule in that rule's home, never a line
   appended beside it, raises the README's count of fold-backs, and passes `rule-budget.ts`. At the trigger there, this
   close collects the method ([README](README.md), The method is collected).
3. **Run the gate** once more.
4. **Write the record** ([record.md](record.md)), tick FINALIZE, end `state.md` with "Closed <date>: <record file>" in
   the same commit, and edit nothing in this folder after that.
5. **Write the next plan** with what this work taught.
6. **Clean up**: no agent, server or watcher left running; a parked lane's worktree and branch kept and named in the
   record, nothing unmerged deleted without the author's word. Screenshots stay in ignored `shots/` folders, a branch's
   history checked for them before its first push.
