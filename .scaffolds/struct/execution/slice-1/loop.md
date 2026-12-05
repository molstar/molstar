# Loop: slice-1

Governs the implementation of `plan.md` (§loop-file), item by item of `checklist.md` (§plan-and-checklist). The
orchestrator is the session that runs this loop; lanes are subagents it starts. Read this file and `state.md` before
every step. It is [the method's loop](../../../_method/loop.md), which carries slice-0's fold-back (B1–B6, "Merge all";
[foldback.md](../slice-0/foldback.md)), adapted where this work differs:

- **No design gate**: this work agrees no drafts; the gates' questions go on one sheet each (Gates, below).
- **Little is drawn**: only the mocks on the real plugin (stage C); the look applies to ADAPTER and MOCKS, the novice
  pass runs over the mocks ([slicing.md](../foundations/slicing.md), The novice pass).
- **Headless twins are the tests**: every area runs in Node through `testStructPlugin()`; "what is drawn lands with its
  story" applies to stage C only.

## Lanes at once

**3 lanes at once** (the author, 2026-11-25: "Three at once"). What runs together is limited by files, not by kind
(plan, Order and parallelism): never two lanes in one file, never two on `packages/ui/src/commands/`, on
`packages/plugin/**` and `packages/graphics/**`, on `packages/seq/**` or on the Storybook's `support/`; never two heavy
runs or measurements at once.

- **Every agent counts**: a lane's reviewer and fix round count as that lane, and so does every other agent the
  orchestrator runs (a review, a measurement, the novice pass). Before starting one, the orchestrator lists what runs,
  with start times, in `state.md`'s In progress, and takes a finished one off it.
- **The orchestrator stays in its own directory**: every command on a lane's tree names it (`git -C <worktree>`,
  `pnpm -C <worktree>`); never a bare `cd` into a lane's worktree.
- **Lanes never stage or commit on a shared checkout** (the manifest, Adaptations): a lane commits only on its own
  branch in its own worktree; the orchestrator merges, stages and commits by path (`git commit -- <paths>`).
- **A lane's model follows its scope** (§model-per-task): SIZES, TOOLS, ADAPTER, MOCKS1, MOCKS2, EXAMPLES and FIX run
  fast (Sonnet); every lane that builds a design's core (the runner, the engine, the session, the target reader, the
  extension host) and its review run strong. An API lane keeps a strong review (the manifest, Adaptations: negative
  probes).

## Each step

1. **Read** `state.md`, `checklist.md`, `gaps.md`, `drift/` and `fixes.md` (each created when first needed). If
   `state.md` is missing, rebuild it from `plan.md`, `checklist.md` and the git log.
2. **Pick** the next unticked items whose dependencies are merged (plan, Stages and lanes; Order and parallelism),
   within the limit, counted from the list of what runs. At a fix point FIX takes `fixes.md`'s open items;
   **classify before logging**: a finding matching one already fixed is the class's item (its rule in the design or
   `_spec`, a sweep test over every case, briefed to a strong lane), never a new line per instance.
3. **Brief**: every lane has its brief in `briefs/` ([brief.md](../../../_method/brief.md)); the files it names checked
   to still exist; its launch names `struct-viewer`'s head commit.
4. **Start the lane** as a subagent in its own git worktree, on `struct/<lane>` cut from `struct-viewer`, the brief its
   whole instructions and the model it names. Its first step is `git reset --hard struct-viewer`, then `git log
   --oneline -1` shows the head commit its launch names, or a later one, or it stops (B1). It commits small green steps
   on its branch (§commit-often), never merges, never edits the work folder or a hot file (§lanes-report-not-write,
   §orchestrator-owns-lockfile), and writes only in its worktree and its own temporary space.
5. **On a lane's report**, never trust it as proof:
   - **base**: the head commit its launch named is an ancestor of its branch (`git merge-base --is-ancestor`) (B1).
   - **check**: run its checks yourself on its branch (Checks), with its own quick-lane time for the folders it
     touched (under 2 s a folder; a lane over it moves its slow tests, a quick representative kept, before its
     review). A red check goes back to the lane once; red twice after a fix stops the lane and comes to the author. A
     lane that touches module-level state (CORE, SCENE, LOOK, DATA, EXTHOST: the engine's and the plugin's registries)
     has run its package's quick lane three times, one `--sequence.shuffle`, and the merged tree runs it so again (B2).
   - **items landed, not reported**: tick each numbered item of the brief against a test or an output by name in the
     findings row (`features-planned.ts --brief` fails an item the row leaves unanswered); an unticked item goes back
     to the lane or into `fixes.md`. A design's "Built" note lists ticked items only.
   - **probes**: a lane that adds typed commands or API paths adds their `@ts-expect-error` probes to the plugin's
     `src/_test/api-types.ts`; the package's type check fails when a probe's line compiles (B3).
   - **look**, for ADAPTER and MOCKS: the orchestrator looks itself, in a **visible** pane, light and dark, at each mock
     on the real plugin, driving each gesture of the mock with real pointer events and keys, compared with the mock on
     the fake plugin. A screenshot is evidence only with a second one after the pointer moved off, or with the DOM
     agreeing.
   - **review**: a separate reviewer in a worktree of its own, given the diff and the designs, never the lane's
     conclusions; strong for every strong lane, fast for the fast ones (a swap or a port: the "no behaviour change"
     check). It checks:
     - the design followed: its rules, its Configuration table (every number a configuration item, §parametrized);
     - host neutrality: nothing the host owns taken (the keymap, the chrome, the animation loop, the storage, the
       network: every read through the assets port);
     - the layers: the plugin imports no view, no `.tsx`, rxjs only in `src/engine/bridge.ts` (packages.md, Enforcing
       the layers);
     - minimal code and module size (§module-size): reuse `@molstar/core` before new helpers; past 800 lines a
       question, past 1500 a failure;
     - a shared piece tested with its two consumers, live in one test;
     - each edge case the brief names in a test title; a test waits on `plugin.settle()`, never a fixed step;
     - a changed test expectation explained against the design;
     - each fix's test failing on the fix's parent.
   - **fix round**: one round (SendMessage to the lane), or the orchestrator's; a finding that is a design question
     becomes a drift note.
   - **merge** with `--no-ff`, after the size commands show no failing row on the merged tree (read the rows, never only
     the exit code). The merge commit names the lane and the review's refuted or unfixed findings, and why. Then apply
     the hot-file changes the lane asked for (exports, scripts, `_test` entries, `biome.json`, the inventory, the
     changelog entry, a breaking line); append its feature and commands to `spec.ts` and its stream to `bridge.ts` in
     stage B; take a design off `designs-in-specs.json`'s `pending` when all its rows resolve (Gate 0, 11); lower the
     file-size baseline when a listed file shrank; install, run the checks on the merged tree, remove the lane's
     worktree and branch. Stage by path, never `commit -a` or `.`; the orchestrator's own scripts stay in its
     scratchpad.
   - **record**: the lane's row appended to `findings.md`: the model, each item answered (`<n> ✓ <proof>` or `<n> ✗ not
     landed: <where>`), the review's and the look's findings by kind; its drift, gaps and followups into `drift/`,
     `gaps.md` and `packages/struct/TODO.md` (once CORE creates it; the manifest, Adaptations); its line of
     `checklist.md` ticked with the merge commit.
   - **features**: the lane's headless-only rows (F-API, F-COMPOSE) moved to built in `design/features.md`, with
     their links, in the merge's commit or the next; rows with a UI part wait for slice-2 (the plan, The designs).
6. **Drift** (§drift-notes): where code and a design disagree, write `drift/<topic>.md`
   ([drift-note.md](../../../_method/drift-note.md)). A drift note is a gap: asked at the next gate.
7. **The author's findings**: a look or a bug that needs no design goes into `fixes.md` (what is seen, where, the kind,
   the author's words) for the next fix point; one that blocks their use jumps the queue; one that needs a design is a
   drift note asked at once.
8. **Designs and their pages move together**: a change to an agreed design (a small API amendment, a Built note)
   updates its file and its page under `Struct*/Viewer/Design` in one commit, with the code mocks when the API moved.
9. **Tick and rewrite**: tick `checklist.md` with the commit of every item that landed, and rewrite `state.md` in
   place, after every merged item, before starting a new lane, and before stopping. `plan.md` is not touched; a
   re-plan is a dated line at its end, with the author's word. Commit the work folder (orchestrator only).

## Pausing

No new lane starts; running lanes finish or are stopped with their branch committed; `state.md` is rewritten for a cold
pickup (where it stands, what runs, the next steps, the open questions) and committed.

## Running while the author is away

The loop runs through GATE 1 and GATE 2 without waiting: a decision a gate would ask for is made as recommended and
listed in `gaps.md`; the stop conditions still stop it. **Never decided this way**: Gate 0 (the plan), a public API
change beyond what a design agreed, the spike branch's deletion before Gate 0's answer, and GATE 3 (the author plays
the mocks: deferred, not passed, §used-before-done).

## Gates

At GATE 1, GATE 2 and GATE 3 (plan, Gates):

- all of Checks on the merged tree, green by exit code with a non-zero test count (§green-is-exit-code);
- the quick lane's time per touched folder (under 2 s) and in total, on a quiet machine (`uptime` under 3) **with no
  lane running**; a test that fails once under load is run again alone and listed as a flake to watch, a second
  failure is a fix lane's;
- the medium lane on the merged tree, alone; the heavy lane alone; a bound under 50 ms runs isolated in its worker, and
  no bound is raised to pass under contention;
- the allocation tiers (HOVER's on): a warm path allocates nothing, a regression fixed before the gate passes;
- the sizes against the plan's budgets, by their commands; a growth past one is trimmed first, then lazy-loaded only
  where it is rare, then raised with its cause. Timing and allocation bounds are hard: never loosened to land a lane;
- a check a lane found red at its base gets an owner here (`fixes.md` or the fix point's brief), never only a followup
  (B5);
- the code mocks compile (`npx tsc -p packages/struct/storybook/tsconfig.json`) and the plugin's probes fail as written;
- the gaps and drift notes raised since the last gate, each a yes or no with a recommendation;
- **one sheet** for the author: what merged, the checks, the numbers against the budgets, the decisions needed, each
  with its recommendation, answered "as recommended, except …"; it ends with where each answer goes (a file or a
  lane), so the answer becomes briefs in one commit (B6). The gate's row goes into `findings.md` and its line of
  `checklist.md` is ticked.

**The novice pass** runs after MOCKS2: a light agent plays a person in a visible browser over the mocks on the real
plugin, a task script per mock (a pointer path onto each menu and submenu), light and dark, desktop and phone, split by
groups. The orchestrator reproduces every bug it reports in a visible pane before placing it (`fixes.md`, a lane, the
TODO, a drift note), counted by kind in a row of `findings.md`. **Use is continuous**: the author's use as lanes merge
is the use gate.

## Checks

From the repository root. The scaffold's checks read the git index: stage first (`git add .scaffolds packages/struct`,
on the merged tree only).

```sh
pnpm test:unit packages/struct/plugin                                   # the plugin's quick lane
pnpm test:unit packages/ui/src/commands                                 # GROUP's folder
pnpm test:unit packages/plugin packages/graphics                        # ENGINE's and CANVAS's engine changes
pnpm test:unit packages/seq                                             # SIZES, SEQ
pnpm test:medium                                                        # after every wave, alone
npx tsc -b
npx tsc -p packages/struct/storybook/tsconfig.json                      # the code mocks
pnpm lint
pnpm format:check
pnpm check:workspace
node packages/ui/_measure/sizes.mjs
node packages/seq/_measure/sizes.mjs
node packages/struct/_measure/sizes.mjs
node .scaffolds/principles/_checks/principles-ids.ts --package .scaffolds/principles --instance .scaffolds/struct --allow '^(?!\.scaffolds/(principles|_method|struct)/)'
node .scaffolds/principles/_checks/paths-check.ts --allow '^(?!\.scaffolds/|packages/struct/)'
node .scaffolds/principles/_checks/merge-gate.ts --package .scaffolds/principles --instance .scaffolds/struct
node .scaffolds/_method/_checks/closed-work.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/defaults-designed.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/designs-in-specs.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/links.ts
```

The size commands run from SIZES's merge on; the heavy lane (`pnpm test:heavy packages/struct/plugin`, then `pnpm
test:native -- heavy packages/struct/plugin`) at gates only, alone.

## Stop and ask the author

- a permission refused (report the action and why; never work around it, §refusals-to-author);
- a check red twice after a fix;
- a design question a drift note cannot settle by the designs;
- a public API change beyond what a design agreed: a ui name past packages.md's slice-1 rows; an engine change past
  attach, the settle counters and tiling; a Seq\* change past its headless subpath exports and SIZES's trim;
- the network (tests never reach it; fixtures from the repository);
- a budget that cannot be met without changing a design;
- the host's own: its keymap, chrome, clock, storage and network are ports, never taken.

## Finalize

The work folder stays in `.scaffolds/struct/execution/slice-1/`, closed and kept; `records/slice-1/` holds only the
record. It starts from `checklist.md`'s unticked items, each run, cut by the author's word or carried, and ticked so.
Then:

1. **Reconcile**: the designs' Built notes and their pages; `drift/` emptied; followups in `packages/struct/TODO.md`;
   the plugin's `_spec` and its Configuration table; `status.md`; the features rows built; the edge cases' outcomes;
   `designs-in-specs.json`'s `pending`; `fixes.md`'s open items fixed or placed.
2. **Fold back**: `foldback.md` ([foldback.md](../../../_method/foldback.md)), the replacement list read (the slicing
   plan, Deferred and after). The author decides on its own line; what was decided is applied and committed before the
   record.
3. Run the gate once more.
4. Write the record ([record.md](../../../_method/record.md)) in `.scaffolds/struct/records/slice-1/`, tick FINALIZE,
   end `state.md` with "Closed <date>: <record file>" in the same commit, and edit nothing in this folder after that.
5. Write slice-2's plan with what this work taught.
6. **Clean up**: every merged lane's worktree and branch removed; a parked lane's kept and named in the record; nothing
   unmerged deleted without the author's word.
