# Loop: slice-0

Governs the implementation of `plan.md` (§loop-file), item by item of `checklist.md` (§plan-and-checklist). The
orchestrator is the session that runs this loop; lanes are subagents it starts. Read this file and `state.md` before
every step. It is [the method's loop](../../../_method/loop.md) with foundations' fold-back applied (B1–B7, "Merge all";
[foldback.md](../foundations/foldback.md)), adapted where this work differs:

- **No design gate**: this work agrees no drafts; NAMES's answers are asked as one sheet instead (Gates, below).
- **No novice pass and no use gate**: nothing is drawn but `@molstar/ui` parts with their stories; the orchestrator's look
  covers them.
- **A spike lane** whose branch is never merged: its "merge" is its report and the numbers recorded (Each step, 5).
- **A review lane** (NAMES) whose output is a sheet for the author, then an applying round.

## Lanes at once

**3 lanes at once** (the author, 2026-11-25: "Three at once"). What runs together is limited by files, not by kind
(plan, Order and parallelism): never two lanes in one file, never two on `packages/ui/src/commands/` or on the code
mocks (`packages/struct/storybook/src/_stories/design/code/`), never two heavy runs or measurements at once (SPIKE's
numbers are read with no other lane's tests running).

- **Every agent counts**: a lane's reviewer and fix round count as that lane, and so does every other agent the
  orchestrator runs (a review, a measurement). Before starting one, the orchestrator lists what runs, with start times,
  in `state.md`'s In progress, and takes a finished one off it.
- **The orchestrator stays in its own directory**: every command it runs on a lane's tree names it (`git -C <worktree>`,
  `pnpm -C <worktree>`); never a bare `cd` into a lane's worktree.
- **Lanes never stage or commit on a shared checkout** (the manifest, Adaptations): a lane commits only on its own branch
  in its own worktree; the orchestrator merges, and stages and commits by path (`git commit -- <paths>`), never a whole
  tree.
- **A lane's model follows its scope** (§model-per-task): CORE-POLICY and QUERIES (a closed item list, named outputs) and
  FIX run fast (Sonnet); SPIKE (the engine's core), UI-NOW (a public API of `@molstar/ui`, concurrency) and NAMES (the
  API's names, a review) run strong, and so do their reviews.

## Each step

1. **Read** `state.md`, `checklist.md`, `gaps.md`, `drift/` and `fixes.md` (each created when first needed). If
   `state.md` is missing, rebuild it from `plan.md`, `checklist.md` and the git log.
2. **Pick** the next unticked items of `checklist.md` whose dependencies are merged (plan, Order and parallelism),
   within the limit, counted from the list of what runs. NAMES's round 2 waits for UI-NOW's merge and the author's
   answer. At the fix point FIX takes `fixes.md`'s open items; **classify before logging**: a finding matching one
   already fixed is the class's item, never a new line per instance.
3. **Brief**: every lane has its brief in `briefs/` ([brief.md](../../../_method/brief.md)), its base set to
   `struct-viewer`'s head and the files it names checked to still exist.
4. **Start the lane** as a subagent in its own git worktree, on `struct/<lane>` cut from `struct-viewer`, the brief its
   whole instructions and the model it names. Its first step is `git reset --hard struct-viewer`. It commits small green
   steps on its branch (§commit-often), never merges, never edits the work folder or a hot file
   (§lanes-report-not-write, §orchestrator-owns-lockfile), and writes only in its worktree and its own temporary space.
5. **On a lane's report**, never trust it as proof:
   - **check**: run its checks yourself on its branch (Checks), with its own quick-lane time for the folders it touched
     (under 2 s a folder; a lane over it moves its slow tests, a quick representative kept, before its review). A red
     check goes back to the lane once; red twice after a fix stops the lane and comes to the author.
   - **items landed, not reported**: tick each numbered item of the brief against a test or an output by name in the
     findings row (`features-planned.ts --brief` fails an item the row leaves unanswered); an unticked item goes back
     to the lane or into `fixes.md`.
   - **look**, for UI-NOW's parts: the orchestrator looks itself in a **visible** pane, light and dark, at each story
     (the field error, Back, the reactive title, the disabled footer with its reason, a label line in `html`), driving
     each gesture with real pointer events and keys (Back by click and by key, the disabled action's reason on hover
     and focus). A screenshot is evidence only with a second one after the pointer moved off, or with the DOM agreeing.
   - **review**: a separate reviewer in a worktree of its own, given the diff and the designs, never the lane's
     conclusions; strong for UI-NOW and NAMES, fast for CORE-POLICY and QUERIES (a move: the "no behaviour change"
     check). It checks the design followed (its rules, its Configuration rows); host neutrality (nothing the host owns
     taken: the keymap, the chrome, the shell's layout); minimal code and module size (§module-size: past 800 lines a
     question, past 1500 a failure); each edge case the brief names in a test title; a changed test expectation
     explained; **for NAMES and QUERIES** (text rewritten across many files) the identifiers before and after
     (names, rule ids, links), each one gone with its reason.
   - **SPIKE has no merge**: its report is checked against its branch (the numbers re-run once by the orchestrator, alone,
     on a quiet machine), its lists written into `measurements.md` and, at the gate, into the designs; the branch is kept.
   - **fix round**: one round (SendMessage to the lane), or the orchestrator's; a finding that is a design question
     becomes a drift note.
   - **merge** with `--no-ff`, after the size check shows no failing row (read its rows, never only its exit code). The
     merge commit names the lane and the review's refuted or unfixed findings, and why. Then apply the hot-file changes
     the lane asked for (exports, `_test` entries, the changelog entry, a breaking line), install, run the checks on the
     merged tree, remove the lane's worktree and branch.
   - **record**: the lane's row appended to `findings.md`: the model, each item answered (`<n> ✓ <proof>` or `<n> ✗ not
     landed: <where>`), the review's and the look's findings by kind; its drift, gaps and followups into `drift/`,
     `gaps.md` and `state.md`'s followups (the manifest: until `packages/struct/TODO.md` exists); its line of
     `checklist.md` ticked with the merge commit.
6. **Drift** (§drift-notes): where code and a design disagree, write `drift/<topic>.md`
   ([drift-note.md](../../../_method/drift-note.md)), asked at the gate.
7. **The author's findings**: a look or a bug that needs no design goes into `fixes.md`; one that needs a design is a
   drift note asked at once.
8. **Designs and their pages move together**: a change to an agreed design (NAMES's renames, the gate's budgets, the
   spike's lists) updates its file and its page under `Struct*/Viewer/Design` in one commit.
9. **Tick and rewrite**: tick `checklist.md` with the commit of every item that landed, and rewrite `state.md` in place,
   after every merged item, before starting a new lane, and before stopping. `plan.md` is not touched; a re-plan is a
   dated line at its end, with the author's word. Commit the work folder (orchestrator only).

## Pausing

No new lane starts; running lanes finish or are stopped with their branch committed; `state.md` is rewritten for a cold
pickup (where it stands, what runs, the next steps, the open questions) and committed.

## Running while the author is away

The loop runs through the gate without waiting: a decision the gate would ask for is made as recommended and listed in
`gaps.md`; the stop conditions still stop it. **Never decided this way**: the invented names (NAMES's sheet waits for
the author: the API is frozen by their word), the budgets as fixed numbers, and any public API change beyond what a
design agreed.

## Gates

At GATE 1:

- all of Checks on the merged tree, green by exit code with a non-zero test count (§green-is-exit-code);
- the quick lane's time per touched folder (under 2 s) and in total (under 30 s), on a quiet machine (`uptime` under 3)
  **with no lane running**; a test that fails once under load is run again alone and listed as a flake to watch;
- the medium lane on the merged tree (`pnpm test:medium`), alone;
- the sizes against the plan's budgets (`@molstar/ui`, `@molstar/core`, Seq\*'s `size`); a growth past one is trimmed
  first, then raised with its cause;
- the code mocks compile (`npx tsc -p packages/struct/storybook/tsconfig.json`), every example with them, after NAMES's
  renames;
- the gaps and drift notes raised since Gate 0, each a yes or no with a recommendation;
- **one sheet** for the author (B4): the baseline numbers and the budgets proposed from them, each fallback's trigger as
  its own threshold; `config.history.limit` and `config.history.maxCheckpointBytes`; the non-JSON params with a
  serializer or "not saved" each; skipping managers or not; the drift notes; answered "as recommended, except …".

**How NAMES's answers are asked**: one sheet, as recommended at foundations' fold-back (B4). NAMES's report is the sheet
(each name, where it is used, kept or renamed, a recommendation and why); the orchestrator saves it as `names.md` in this
folder, marks the names an earlier word of the author already settles, and asks once. The answer, with the author's
words, is a dated line of `plan.md`; NAMES's round 2 applies it.

## Checks

From the repository root. The scaffold's checks read the git index: stage first (`git add .scaffolds packages/struct`,
on the merged tree only).

```sh
pnpm test:unit packages/ui/src/commands packages/ui/src/components packages/ui/src/shell   # UI-NOW's folders
pnpm test:unit packages/core/src/util packages/core/src/data packages/seq/core              # CORE-POLICY's folders
npx tsc -b
npx tsc -p packages/struct/storybook/tsconfig.json                                          # the code mocks
pnpm lint
pnpm format:check
pnpm check:workspace
pnpm -s -C packages/seq/core size
node .scaffolds/principles/_checks/principles-ids.ts --package .scaffolds/principles --instance .scaffolds/struct --allow '^(?!\.scaffolds/(principles|_method|struct)/)'
node .scaffolds/principles/_checks/principles-ids.ts --package .scaffolds/principles --instance .scaffolds/seq --allow '^(?!\.scaffolds/)'
node .scaffolds/principles/_checks/paths-check.ts --allow '^(?!\.scaffolds/|packages/struct/)'
node .scaffolds/principles/_checks/merge-gate.ts --package .scaffolds/principles --instance .scaffolds/struct
node .scaffolds/_method/_checks/closed-work.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/defaults-designed.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/designs-in-specs.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/links.ts
```

The Seq\* id check runs from QUERIES on (its manifest changes); the medium lane at the gate only.

## Stop and ask the author

- a permission refused (report the action and why; never work around it, §refusals-to-author);
- a check red twice after a fix;
- a design question a drift note cannot settle by the designs (the spike finding params session.md cannot save);
- a public API change beyond what a design agreed (a `@molstar/ui` or `@molstar/core` name past packages.md's rows);
- the network (tests never reach it; the spike measures offline, on fixtures in the repository);
- a budget that cannot be met without changing a design;
- an engine change the spike would keep (anything in `packages/plugin` or `packages/graphics` is slice-1's lane).

## Finalize

The work folder stays in `.scaffolds/struct/execution/slice-0/`, closed and kept; `records/slice-0/` holds only the
record. It starts from `checklist.md`'s unticked items, each run, cut by the author's word or carried, and ticked so.
Then:

1. **Reconcile**: plugin-context.md's Performance and Configuration (the budgets, the history bounds) and Tensions;
   session.md's non-JSON list; security.md's bypassing reads and the replacement list's row; packages.md's **now** rows
   as built and its slice column rewritten to the slicing plan's slices (Gate 0, 7); the Design pages with them;
   `drift/` emptied; the followups placed (slice-1's plan or `packages/struct/TODO.md` once it exists); `fixes.md`'s open
   items fixed or placed.
2. **Fold back**: `foldback.md` ([foldback.md](../../../_method/foldback.md)), the replacement list read (the slicing plan,
   Deferred and after). The author decides on its own line; what was decided is applied and committed before the record.
3. Run the gate once more.
4. Write the record ([record.md](../../../_method/record.md)) in `.scaffolds/struct/records/slice-0/`, tick FINALIZE, end
   `state.md` with "Closed <date>: <record file>" in the same commit, and edit nothing in this folder after that.
5. Write slice-1's plan with what this work taught.
6. **Clean up**: every merged lane's worktree and branch removed; the spike's branch `struct/spike` kept and named in the
   record (Gate 0, 3); nothing unmerged deleted without the author's word.
