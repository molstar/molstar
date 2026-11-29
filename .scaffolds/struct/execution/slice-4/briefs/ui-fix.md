# Lane UI-FIX: shared `@molstar/ui` patterns and the shell's small fixes

**Model**: strong (shared patterns every view uses: a Select's option model, the overlays' dismissal rule). **Base**:
`struct-viewer` at the orchestrator's head (`git reset --hard struct-viewer` first, then `git log --oneline -1` shows
`d35c52af3` or later; stop otherwise). Branch `struct/ui-fix`. SCENE-FIX runs beside you (Scene's rows, the extensions'
rows, Assembly symmetry: not `@molstar/ui`'s components).

**Why**: slice-4's plan, stage 2 (the fix slice, its queue frozen: the author, 2026-11-29, "Yes, as recommended"). The
items are slice-2's `fixes.md` › Slice-4, carried, and `packages/struct/TODO.md`; each is fixed once in the shared
pattern, used by every view (the instance's rule: a look bug is one shared pattern).

**Read first**: `packages/ui/src/dom/_spec/README.md`, the ui styles `_spec` (`packages/ui/src/styles/_spec/README.md`);
`packages/struct/viewer/_spec` (the shell, Help, Snapshots, Superpose); `.scaffolds/struct/design/` (views, the shell);
the items' lines in `.scaffolds/struct/execution/slice-2/fixes.md` (search for each title below) and
`packages/struct/TODO.md` › Every overlay follows the dismissal rule.

**Items**, a commit at each:

1. **A Select's unavailable options**: the shared Select takes options disabled with a reason (shown, not selectable,
   the reason as the option's description and tooltip, skipped by the keyboard); video export's animations that cannot
   play use it instead of the reason in the label. Proof: the Select's tests (red on the parent), video export's
   animation select test, the Select's story with disabled options; layout 0.
2. **Every overlay follows the dismissal rule**: Esc and a press outside close the topmost overlay (menus, popovers,
   cards, the select's list, the command menu already does), focus back to its opener; one shared mechanism, not per
   view. Proof: a test per overlay kind (red), the shared mechanism's own test; the spec's rule.
3. **The busy card covers the panel**: the shell's busy overlay centred on the canvas (the stage), not the window, so
   Export's form stays visible while it renders. Proof: a layout or jsdom test of the card's container (red); the look.
4. **Help's clicks table overlaps** (`Viewer/Help/Conflict`): "Double click on nothing" runs into the Interact column;
   the table wraps its cells. Proof: layout check on the Help stories (red on the parent).
5. **A gap between Snapshots' list and its editor** (`Viewer/Snapshots/Editor`): about 80 px empty under the rows.
   Proof: layout check or a measured test (red).
6. **An empty band under the closed Superpose header** (`Viewer/Selection/Superpose`): the foot's slot kept while
   closed. Proof: layout check or a measured test (red).

Items 4–6: find the shared cause first (a panel section's slot, a table cell rule) and fix it there.

**How**:
- **two consumers**: the Select's disabled options tested in the Select and in video export's form; the dismissal rule
  in two overlay kinds live in one test.
- **minimal code**: reuse `@molstar/ui`'s existing focus and overlay helpers; reuse `@molstar/core` before writing new.
- **a look in a browser**: look items are proven by `pnpm check:layout` (your stories) and screenshots in the report,
  never jsdom alone.

**Where**: a worktree at `.claude/worktrees/ui-fix` (made and installed by the orchestrator). Touches `packages/ui`,
the struct viewer's shell, Help, Snapshots, Superpose, video export's form; out of scope Scene's rows (SCENE-FIX), the
engine. Headers per `AGENTS.md` (`@author David Sehnal <david.sehnal@gmail.com>`, years to 2026). Hot files never
staged: the lockfile, manifests, configs, `.scaffolds/`, `.v6/`, `packages/struct/TODO.md` (say what to change).
Never `git stash`. Write only in your worktree and your own temporary space. Never touch the network.

**Checks**, each its own command, green only on exit 0 with a non-zero test count, every test run with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/ui packages/struct packages/extensions/video-export apps/struct-viewer`; `npx tsc -b`;
`npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`; `pnpm check:workspace`;
`node packages/ui/_measure/sizes.mjs`; `node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build`
(start ≤ 4,910,000 B); `pnpm check:layout --filter` on the stories you touch (Help, Snapshots, Superpose, Export, the
ui components'); `node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/struct`.

**Commit as you go**: each item committed before the next.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 600 words): commits; each item with its proof and its red run; each check with its exit code and
count; sizes; what to change in the TODO and `fixes.md`; the changelog text; what to look at in the app.
