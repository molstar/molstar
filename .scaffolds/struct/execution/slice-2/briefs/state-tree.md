# Lane STATE-TREE: the state tree page, node selectors

**Model**: strong. **Owner**: a fresh agent. The plugin's `features/state-tree/` exists (its model, `state.*`); the
page is to build. **Base**: `struct-viewer`, in the worktree given at launch (already reset and installed). Branch
`struct/state-tree`. Beside you: the lane named at launch.

**Why**: the slicing plan's STATE-TREE row (B, 6): the state tree page and node selectors (F-TREE-1, F-TREE-2).
`Mocks/StateTree` shows the design. The author: "details should be accessible": v5's state actions stay usable from
the state tree. [loop.md](../loop.md) › v5's fidelity, Layout is checked.

**Read first**:
- `.scaffolds/struct/design/views.md` › State tree (optional, expert, a page), in full; `features.md` F-TREE-1 and
  F-TREE-2; `edge-cases.md` for the tree's and selectors' rows.
- The plugin's `features/state-tree/` (`model.ts`, `state.get`, `.update`, `.apply`, `.run-action`, `.remove`,
  `.set-visibility`), `plugin.models.cells` if it exists, the editor registry (how a form picks a custom editor).
- ui's `Tree` (virtual rows), the generic params form, `ViewToolbar`, the sheet used below a width.
- Scene's picked node (how the page opens at it) and the command menu (how a page opens by its command).
- `Mocks/StateTree`, to retire.
- v5's state tree (`packages/plugin/ui/src/state/tree.tsx`, `apply-action.tsx`, `update-transform.tsx`,
  `actions.tsx`) and its actions (`packages/plugin/core/src/state/actions/`) for fidelity.

**Items**, a commit at each, a test each that fails on the parent:

1. **Audit first**: what exists against F-TREE-1, F-TREE-2 and views.md's lines (a table in your report). Then build
   the gaps.
2. **The page**: the cells as a virtual tree (12 px a level, label and kind icon, no transformer id), folds following
   `cell:collapsed` (saved with the session), a plain filter on label, transformer and ref keeping matches and their
   ancestors open, a failed-cell count in the toolbar. Off the default rail; opened by its command, at the cell of
   Scene's picked node. Below `viewerSpec.stateTree.splitBelowPx` (560 px) the cell's column is a sheet over the tree.
   Proof: Node model tests; jsdom view tests; 10,000 cells with the rows virtual.
3. **The cell's column**: label, kind, eye, "…" (what can be applied under it, v5's actions included; Retry when
   failed; Remove); its parameters as a draft committed by **Update** (one `state.update` with the changed paths, one
   undo step; refreshed when the cell changes elsewhere, except while edited; a failed Update refused, the values
   kept, the reason in the status line); Retry is `state.update { ref, force: true }`, not a step. Custom editors
   through the editor registry; the generic form otherwise. Proof: tests per action; a v5 table (every v5 action and
   update reachable).
4. **Node selectors** (F-TREE-2): the selector reader and the command fields, many-node operations as one step,
   one-node operations failing as ambiguous with the matches listed. Proof: plugin tests. If the reader is large, say
   so and keep it lazy.
5. **Mock retired**: `Mocks/StateTree` deleted; `Viewer/StateTree` stories (the page on 1TQN, a cell's form, an
   update, a failed cell with Retry, a long tree, narrow). **Specs**: the viewer's `_spec` › State tree, the plugin's
   spec for selectors, views.md where it changed. Proof: the Storybook's type check; the sections.

**How**:
- Headless first; commands for every action.
- Reuse ui's `Tree`, the params form and the editor registry.
- The layout rules (`pnpm check:layout`; no wrapped strips; every field labelled).
- Lazy: the page's code in a chunk loaded on first open (Move's and Superpose's pattern). Nothing new in the plugin's
  minimal spec (+144.6 of +145 kB: measure) or the app's start budget (4,910,000, about 4,900,000 now: measure, and
  say what you added).
- Code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/state-tree`. Touches:
- the viewer's state tree page (a new `views/state-tree/`, one line where pages are registered);
- the plugin's `features/state-tree/` and a selector reader;
- ui's `Tree` for a missing option;
- their tests and specs;
- `Mocks/StateTree` and the stories.

**Rules**:
- Headers: `@author David Sehnal <david.sehnal@gmail.com>`, year range to 2026.
- Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`.
- Never `git stash`. No network. No browser pane. Leave nothing running; if you start background work, wait for it
  before ending your turn.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks). Run `pnpm check:layout --filter struct-viewer-statetree`
(your stories only; the full run is the orchestrator's at the merge), never beside a test run.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 400 words): commits; the audit table; each item with its proof; the v5 table; checks; the changelog
text; what to look at in the pane (1TQN: open the page from Scene's picked node, filter, edit a cell's params and
Update, undo, a failed cell's Retry, a v5 action applied from "…", narrow).
