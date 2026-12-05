# Loop: slice-2

Governs `plan.md`, item by item of `checklist.md`. It is [the method's loop](../../../_method/loop.md) (slice-1's
fold-back B1–B10 applied), with slice-1's loop as the worked example ([../slice-1/loop.md](../slice-1/loop.md)); only
what differs or must not be missed is here. Read this file and `state.md` before every step.

## Before anything

- **Gate 0 first**: nothing runs before the author answers `plan.md`'s questions; the answers become a dated line in
  `plan.md`'s Re-plan and the briefs, in one commit.
- **A cold pickup** (another account or session): read `state.md`, `checklist.md`, `../slice-1/gaps.md`,
  `../slice-1/fixes.md`, `packages/struct/TODO.md`; `git log --oneline -20 struct-viewer`.

## Rules that bit in slice-1

- **2 lanes at once** (the author, 2026-11-26, the usage limit reset: "we can run two lines again as the limit is reset"; before that 1, and earlier 2): two lanes, each with its review.
- **Excluded test suites, every run** (the author, 2026-11-25): filtered to the touched folders, never an unfiltered
  `vitest run`, and always
  `--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`
  (the particle tests take tens of GB; Prism is being removed). Every brief repeats the line.
- **The orchestrator makes each worktree** and installs it before the lane starts:
  `git worktree add -b struct/<lane> .claude/worktrees/<lane> struct-viewer` then
  `pnpm -C .claude/worktrees/<lane> install --prefer-offline --frozen-lockfile`; dependencies the brief names are added
  by the orchestrator first (lanes' manifest edits are refused).
- **A conflicting merge is aborted**; the lane merges `struct-viewer` in and resolves.
- **Lanes never run `git stash`**: the stash list is shared across worktrees (one lane popped the author's).
- **`check:workspace` at every merge**, reading past the unbuilt-`lib/` lines: its import-graph rule caught a catalog
  import the reviews missed.
- **Fixes fit the architecture** (the author): through features, behaviors, ports, the look's registry, the link
  table; a missing mechanism is the author's question.
- **The scaffold's checks at every merge** (Checks, the last block): design citations in code and specs were missed
  until they ran each time.
- **One agent in the browser pane at a time**; a hidden pane is read by text, and `settle` there may wait for frames
  that never come (`fixes.md`, carried).
- **Native GL left to CI**; WebGPU runs locally on Dawn (`.cache/native`).
- **Sizes grow**: trim first, then raise the bound with its cause in the merge commit. "Zero alloc" with judgment
  (principles, hot-loop-allocations).
- **Engine changes need the author's word** (ENGINE2's asks at Gate 0); the API's high-level shape is frozen, small
  amendments recorded with their design; configurable when in doubt.
- **Lane models**: strong for PUBLIC, CMDS, SHELL, ENGINE2 and their reviews; fast for FORMS, HOME and the view lanes
  that port a mock onto built commands; a view that designs a command runs strong.

## What this slice adds

- **v5's fidelity kept** (the author, 2026-11-26: "we should not loose “fidelity” of the details that already
  worked well in V5. We are building a better UI/UX, but details should be accessible"): every view lane's brief names
  the v5 actions and controls it replaces (`packages/plugin/core/src/state/actions/`, `packages/plugin/ui/src/`) and
  keeps each parameter, option, default and example value reachable, behind a fold if need be; a missing command
  argument is added to the plugin's command; its review compares against v5 field by field; v5's state actions stay
  usable from the state tree (STATE-TREE).
- **Panel chrome is one pattern** (the author, 2026-11-26): a panel's header (title and close) is centred on the rail's
  row beside it, in `@molstar/ui`'s shell, used by every view; a header stays in place while its body scrolls (a
  panel's, a section's, the inspector's: "the header should stay in place. again a 'common' rule").
- **Drawn, so looked at**: every view lane is looked at by the orchestrator in a visible pane, light and dark, desktop
  and phone, with real pointer events, against its mock and the UX principles; a screenshot counts only with a second
  after the pointer moved off, or the DOM agreeing.
- **Layout is checked, not only looked at** (the author, 2026-11-26, after "broken UI on all (paddings, overflows,
  ...)" and "seems like we need better rules for these in general"): the visual-language spec's layout rules (one
  section-body inset, strips that wrap or turn into a select, text that ellipsises with its title, nothing past its
  container) are checked in Chrome over every `Viewer/*` story at default and narrow widths, light and dark
  (QA-LAYOUT's check), at every merge from its landing. jsdom has no layout: a view lane's look items need that check
  or the orchestrator's look, never a jsdom test alone.
- **Fidelity is run, not tabled**: v5's actions are run from the viewer with v5's defaults and example values, the
  URLs they build compared with v5's own builders (QA-FIDELITY's sweep, at every merge from its landing); a lane's v5
  table is a map, not the proof.
- **The orchestrator's look walks the core tasks** in the app with live data (load, color, select, measure,
  superpose, density, export), not only the lane's stories and gestures.
- **Lanes reuse their owner's context** (the author, 2026-11-26: "we are not reusing subagent context effectively
  enough and rebuilding it too much. we should be able to reuse agent for related functionality"): related work goes
  to the agent that built the area, resumed by `SendMessage` with a new brief, a new worktree and branch, and
  `git reset --hard struct-viewer` first; a fresh agent only for an area nobody built or a context grown too large to
  steer. **Only while warm** (the author, 2026-11-26: "reusing the agent lane prolly makes sense only if the cache is
  warm -- otherwise it could actually be worse on token usage"): resume an owner whose last turn is within the cache's
  life (about an hour) or whose context is small; a cold owner with a large context gets a fresh agent whose brief
  points at the owner's records (its findings row, report, the files it touched), which is cheaper than re-sending the
  whole history uncached. The owners: Scene, Focus: SCENE; the Selection panel, `tool.set`, clipping, move, the tool chip: SELECTION;
  Measure's picks, superposition: LAYERS; looks, legends, the canvas card, settings: LOOKS; the shell, the app, the
  single file: SHELL; commands, history, the log: CMDS; Home, the load actions: FIDELITY (QA-FIDELITY's area now);
  hover: HOVER. Reviews stay fresh (a read not anchored on the lane's).
- **Related work back to back** (the author, 2026-11-26: "preferably schedule related work after each other to keep the
  cache warm"): the queue orders lanes so the same owner's lanes run consecutively and an area's follow-ups follow it,
  while that agent's context is still cached.
- **Nothing left running** (the author, 2026-11-26: "the converse is we create too many processes in the background,
  which is even worse"): a look's server is stopped when the look is done, one at a time; at each merge, `ps` for
  stray Storybook, Vite, esbuild and Vitest processes and stop those of no running lane.
- **A view lane deletes its mock at merge** (`packages/struct/storybook`), and any fake-plugin path it leaves unused;
  the fake plugin goes with the last (G-10).
- **A command a view needs**: CMDS's if two views need it, otherwise the view lane's, designed where its design is,
  with probes in the plugin's `src/_test/api-types.ts`.
- **The app** (`apps/struct-viewer`) from SHELL's merge: its build and its size run at every merge after.

## Checks

From the repository root, filtered to what the lane touched, with the excludes above.

```sh
pnpm test:unit <touched folders> --exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'
pnpm test:medium <touched folders> --exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'   # after every wave, alone
npx tsc -b
npx tsc -p packages/struct/storybook/tsconfig.json
pnpm lint
pnpm format:check
pnpm check:workspace
node packages/ui/_measure/sizes.mjs
node packages/struct/_measure/sizes.mjs
# the layout gate (QA-LAYOUT, from 2026-11-26): every Struct* story in Chrome, two widths, both themes, RTL (10-14 min);
# run it alone, not beside the quick lane (they compete for the CPU). Lanes run only their own stories
# (`pnpm check:layout --filter <story id prefix>`, about a minute); the full run is the orchestrator's, once at the merge
# (the author, 2026-11-27: "the layout checks seems to be taking a lot of time as well. once the UI stabilizes, we
# should prolly just drop or disable them (and only run them by hand)": after the fix stage it leaves the merge checks
# and runs by hand at gates)
pnpm check:layout
# the scaffold's, after `git add .scaffolds packages/struct` on the merged tree
node .scaffolds/_method/_checks/closed-work.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/defaults-designed.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/designs-in-specs.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/links.ts
node .scaffolds/principles/_checks/principles-ids.ts --package .scaffolds/principles --instance .scaffolds/struct --allow '^(?!\.scaffolds/(principles|_method|struct)/)'
```

The heavy lane and the perf tier at gates only, alone, on a quiet machine (`uptime` under 3).

## Stop and ask the author

As the method's, plus: an engine change not agreed at Gate 0; a public API change past the frozen shape; a budget that
needs a design changed; a permission refused (report it, never work around it).

## Finalize

As the method's: the work folder stays; `records/slice-2/` gets the record only.
