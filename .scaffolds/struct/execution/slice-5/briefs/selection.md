# Lane SELECTION: the selection's actions

**Model**: strong (one selection gesture everywhere; a canvas draw gesture). **Base**: `struct-viewer` after PATTERNS'
merge (`git log --oneline -1` shows it or later; stop otherwise). Branch `struct/selection`. SHELL and COMMANDS run
beside you (the panels and settings; the command menu): stay out of their files.

**Why**: slice-5's plan, stage 2; Gate 1 (the author, 2026-11-30: the mocks "fine"; "Yes, as recommended").

**Read first**: `feedback.md` › Categories › Views › Selection (your bucket) and its entries (Selection: the header,
Color, Show as, Clipping, Measure, Move, Superpose, Focus; the canvas's Shift entry under the toast's); the mocks
`ShowAs`, `ClippingCut`, `ActionsVsContent` in `packages/struct/storybook/src/_stories/design/mocks/` (Decides and
Questions: answered as recommended); `.scaffolds/struct/design/transactions.md` (every edit through it: a live edit
outside the manager is a review finding); PATTERNS' parts (`ActionToolbar`, `RowOptions`, `Expandable` concise, the
toast, `NumberInput` digits) in `packages/ui`.

**Items**, a commit at each:

1. **Color**: Reset dropped, ✕ per entry, Clear all in the footer's start (the decisions in its entries).
2. **Show as and Make a component, one card** (`show-as--card`): the Action select ("New component" and the rest), the
   Name filled from the selection, its hint; the selection bar's Show as opens this card, not the command menu.
3. **Clipping**: the shape chosen once in Cut (`clipping-cut--cut`); the draw gesture (`clipping-cut--draw`): a draw
   mode on the clip tool (armed by Draw, off after one cut, Escape cancels), depth from the point under the pointer
   (check the engine's depth pick first; the measurements' picking) or a camera-facing plane through what is drawn; box
   a dragged rectangle extruded, sphere a centre and radius, plane the dragged line with the view direction, cylinder
   along the view; the preview on the live representations; the release one `clipping.add` transaction (one step), the
   handles after; the outside button; the "Distance of Distance" label.
4. **Measure**: its actions and options on PATTERNS' parts (what is left after PATTERNS: check its entries).
5. **Move**: a ligand selection moves the closest component, not the structure (decided); the handles as an action;
   the structure picker with many structures; Position's precision (PATTERNS' `digits`: check it is used).
6. **Focus's card removed** (decided): the header's Focus is the way in, Scene's Focus row the place to keep it.
7. **The Shift gesture, one everywhere** (decided: "it should be consistent across everything"): with Shift held the
   hover highlights what a Shift+click would add (the range from the last selected element to the hovered one), the
   click extends to it; the canvas, the sequence band (SEQUENCE kept its click path one place: hook there), any list of
   residues. One shared gesture model, not three copies.
8. **A hidden residue's selection marking**: after Hide (100 % transparency) the selected residue's marking still draws
   (the orchestrator's look); decide with the engine's marking rules whether that is right (v5's behaviour) and say so.

**How**: **two consumers** for the shared gesture (the canvas and the band); every edit through transactions; the
identity rule (rows keyed by ref); **the look in the app** (1TQN; 1RB8 for the band's Shift): drive each gesture, one
Undo each; mocks updated to the built cards (the story stays the reference).

**Where**: a worktree at `.claude/worktrees/selection` (made by the orchestrator). Touches the struct viewer's
selection views and models, the plugin's selection, clipping, move, measure features and their canvas tools, the
band's click hook, the mocks named above. Not: ui's shell, Settings, the command menu (SHELL, COMMANDS). Headers per
`AGENTS.md`. Hot files never staged: the lockfile, manifests, configs, `.v6/`, `.scaffolds/`, `packages/struct/TODO.md`
(say design or TODO text in the report). Never `git stash`. Write only in your worktree and your own temporary space.
Never touch the network except the app's own loads in the look.

**Checks**, each its own command, green only on exit 0 with a non-zero count, every test run with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'` (each its own argument):
`pnpm test:unit packages/ui packages/struct packages/seq packages/extensions apps/struct-viewer`; `pnpm test:medium
packages/ui packages/struct` (alone); `npx tsc -b`; `npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`;
`pnpm format:check`; `pnpm -C packages/struct/plugin test:perf` and the struct `hover.quick` (the Shift hover is on the
hover path); `pnpm -C apps/struct-viewer build`; `pnpm check:layout --filter <your stories>` while working and the full
check once at your end (the loop: one full run per lane); `node .scaffolds/_method/_checks/file-size.ts --instance
.scaffolds/struct`. Run them at the base first (B5). Red at the base: `check:workspace` in a fresh worktree until
`npx tsc -b` has run; the video-export file shuffled (seed 4711).

**Commit as you go** (`struct(selection): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`).
**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report it; don't work around it).

**Report** (under 700 words): commits; each item with its proof (a test red on its parent, or the look with screenshot
paths); the engine's depth pick finding; the hover's perf numbers; each check with its exit code and count; the
changelog text; what to look at.
