# Loop: slice-4

Governs `plan.md`, item by item of `checklist.md`. It is [the method's loop](../../../_method/loop.md), carried from
[slice-3's loop](../slice-3/loop.md) (slice-2's fold-back B1–B16 applied) with slice-3's fold-back (the author, 2026-11-29: "Yes, as
recommended"); only what differs or must not be missed is here. Read this file and `state.md` before every step.

## Before anything

- **A cold pickup** (another account or session): read `state.md`, `checklist.md`, `../slice-2/fixes.md` (its Open,
  Slice-4, carried is this slice's queue, frozen at Gate 0), `packages/struct/TODO.md`; `git log --oneline -20
  struct-viewer`.
- **The queue is frozen**: a find outside it goes to `../slice-2/fixes.md` › Slice-5 (the author's walk sorts it),
  unless it blocks a lane here.

## Rules carried

- **2 lanes at once** (the author, 2026-11-26: "we can run two lines again as the limit is reset"): two lanes, each
  with its review.
- **Excluded test suites, every run** (the author, 2026-11-25): filtered to the touched folders, never an unfiltered
  `vitest run`, and always
  `--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`. Every brief repeats the line.
- **The orchestrator makes each worktree** and installs it before the lane starts:
  `git worktree add -b struct/<lane> .claude/worktrees/<lane> struct-viewer` then
  `pnpm -C .claude/worktrees/<lane> install --prefer-offline --frozen-lockfile`; dependencies the brief names are added
  by the orchestrator first (lanes' manifest edits are refused).
- **A conflicting merge is aborted**; the lane merges `struct-viewer` in and resolves.
- **Lanes never run `git stash`**: the stash list is shared across worktrees.
- **Fixes fit the architecture** (the author): through features, behaviors, ports, the look's registry, the link
  table; a missing mechanism is the author's question.
- **One agent in the browser pane at a time**; a hidden pane is read by text.
- **Native GL left to CI**; WebGPU runs locally on Dawn (`.cache/native`).
- **Engine changes need the author's word**; the API's high-level shape is frozen, small amendments recorded with
  their design; configurable when in doubt.
- **v5's fidelity kept**: an extension's view keeps every v5 parameter, option, default and example reachable; its
  review compares field by field; fidelity is run, not tabled (v5's builders against the view's requests).
- **Panel chrome is one pattern**; a look bug is fixed in `@molstar/ui`'s pattern, and the brief names the pattern.
- **Owners resumed while warm** (B1): a lane in an area someone built goes to that agent by `SendMessage` (a new brief,
  worktree and branch, `git reset --hard struct-viewer` first) only while warm (last turn within about an hour, or a
  small context); a cold owner's area gets a fresh agent briefed from its findings row, report and files. The owners at
  slice-2's close: Scene, Focus: SCENE; the Selection panel, `tool.set`, clipping, move: SELECTION; Measure,
  superposition: LAYERS; looks, legends, the canvas card, settings: LOOKS; the shell, the app: SHELL; commands, history,
  the log: CMDS; Home, the load actions: FIDELITY; hover: HOVER. Slice-3's: Scene's other rows: SCENE-OTHER; Assembly
  symmetry: SYMMETRY; the console: CMDLANG; Model Archive: MODEL-ARCHIVE; video: VIDEO; icons: EXT-ICONS; the PAE
  box, the marks' tones, the marker bits: PAE-BOX. `state.md` keeps the map with last active. Reviews
  stay fresh.
- **Related work back to back** (B1): an owner's lanes run consecutively and an area's follow-ups right after it.
- **Nothing left running** (B8): a look's server stops when the look ends, one at a time; each merge runs `ps` for
  stray Storybook, Vite, esbuild and Vitest processes and stops those of no running lane.
- **A command a view needs**: CMDS's if two views need it, else the lane's, designed where its design is, with probes
  in the plugin's `src/_test/api-types.ts`.

## What slice-2's fold-back adds

- **The look before the fix round** (B11): the orchestrator looks at the lane's branch in the app and its stories when
  the review lands; its items join the review's fix round. A follow-up lane is for the author's later finds.
- **The look walks the core tasks** (B4) in the app with live data (load, color, select, measure, superpose, density,
  export, and each extension's own), beside the lane's stories, and drives each changed surface's gestures (slice-3's
  B2).
- **Layout in a browser** (B2): look items are proven by the layout check or the look, never by jsdom alone.
- **Proven in the composition** (B9): a change the app composes (a reason, a guard, a default, a wiring) is proven in
  the app's tests; the brief names the app's test file.
- **Filters include consumers** (B10): a lane's test and layout filters are its folders plus their consumers (the
  app's tests, the stories of every view rendering a changed ui part) and the guards that scan what it touches
  (slice-3's B6); the full runs stay the merge's.
- **Green is exit 0** (B12): a report states each run's exit code beside its counts; an unhandled error fails the lane.
- **Headroom kept** (B13): the plugin's minimal bound has about 0.2 kB left, the app's start under 4,945,000 B: an
  extension's stub within its 2 kB allowance (slice-3's B4), its chunk reported; a lane that would grow either trims
  first.
- **A new test fails on its parent** (B14): each new or changed test is run on the parent (or with its fix reverted)
  and recorded red in its Items cell; one that passes there is rewritten before the review.
- **Mechanical checks before the review** (B15): `file-size`, `check:workspace` and lint on the lane's branch first.
- **The review aimed** (B16): fresh, fast by default, strong where the lane designs a command or touches the read
  policy or the engine (every extension lane here moves its reads onto the asset manager: strong); it reads for the
  read policy and origins, races and stale state, undo steps, tests that prove nothing, a spec claim against the code;
  its tokens go in the findings row's Model cell.
- **The features table moves with the merges**: a lane's rows go to `built` in its merge or the next commit.

## Checks

From the repository root, filtered to what the lane touched and its consumers, with the excludes above.

```sh
pnpm test:unit <touched folders and consumers> --exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'
pnpm test:medium <touched folders> --exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'   # after every wave, alone
npx tsc -b
npx tsc -p packages/struct/storybook/tsconfig.json
pnpm lint
pnpm format:check
pnpm check:workspace
node packages/ui/_measure/sizes.mjs
node packages/struct/_measure/sizes.mjs
pnpm -C apps/struct-viewer build
# the layout gate: lanes their own stories (`pnpm check:layout --filter <story id prefix>`); the full run the
# orchestrator's, once at the merge, alone (it leaves the merge checks in slice-4: the author, 2026-11-27)
pnpm check:layout
# the scaffold's, after `git add .scaffolds packages/struct` on the merged tree
node .scaffolds/_method/_checks/closed-work.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/defaults-designed.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/designs-in-specs.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/features-planned.ts --instance .scaffolds/struct --brief <brief> --findings .scaffolds/struct/execution/slice-4/findings.md
node .scaffolds/_method/_checks/links.ts
node .scaffolds/principles/_checks/principles-ids.ts --package .scaffolds/principles --instance .scaffolds/struct --allow '^(?!\.scaffolds/(principles|_method|struct)/)'
```

The heavy lane and the perf tier at gates only, alone, on a quiet machine (`uptime` under 3).

## Stop and ask the author

As the method's, plus: an engine change not agreed; a public API change past the frozen shape; a budget that needs a
design changed; a permission refused (report it, never work around it).

## What slice-3's fold-back adds (the author, 2026-11-29)

- **A removal names its design line** (B1): a brief item that removes something cites the design it contradicts, or
  asks.
- **The look drives the gestures** (B2): each gesture of an interactive surface (draw, move, resize, redraw over,
  clear, Escape, leave mid-drag), at the data's small and large sizes.
- **A known regression blocks its path** (B3): an open allocation or time regression is fixed before a lane on its
  path merges; the path's bench runs at that merge.
- **An extension's stub has a start allowance** (B4): 2 kB of the app's start; past it, a trim or the author's raise,
  named in its commit.
- **A new colour is checked against the screen** (B5): the palettes beside it listed and kept clear of; a colour is a
  setting.
- **Guards in the merge's filter** (B6): tests that scan sources across packages (graphics' `backend-neutral`, the
  workspace's) run when a change touches what they scan.
- **An engine design asks its interactions** (B7): what it wins and loses against hover, select and marks, asked
  before building.
- **A lane commits as it goes** (B8): each finished item committed before the next; `state.md`'s owners carry agent,
  worktree and last commit.

## Finalize

As the method's: the work folder stays; `records/slice-4/` gets the record only; the next plan is slice-5's (the
author's walk).
