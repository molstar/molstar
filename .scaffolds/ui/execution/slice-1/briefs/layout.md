# Lane LAYOUT: what the layout expresses, chosen views and locks, one move, one close rule, undo

**Model**: strong (the docking design's core: the layout value and its one move operation). **Base**: `ui/scaffold`
at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log --oneline -1` shows BUGS' merge or later;
stop otherwise). Branch `ui/layout`. Nothing beside you.

**Why**: slice-1, Stage 2. Everything the drag, the folds and Move to draw stands on this: the layout gains its edge
containers, every move becomes one checked operation, the app says which views the person may move (the authors at gate
0b: "i would default to chosen actually, and only allow say extensions etc to enable it in struct*"), ✕ follows one
rule in every place, and a move is one key back.

**Read first**: `.scaffolds/ui/design/docking.md` L1 (the table, One tree, Chosen views move, Locks, Whose moves the
locks govern), L2 (all), L6, Defaults, Consequences; `.scaffolds/ui/design/shell.md` D2 (the fold's `by` only: drawing
folds is FOLDS'), D5 (homes), D11 (only what undo must hold for it: one step each; the resets themselves are
MOVE-TO's); `packages/ui/src/shell/_spec/README.md` §2, §2.1, §3.1, §3.2, §3.3, §6; the shell's file table there.
The docking mock as a behaviour reference only (never import it): `packages/ui/src/_stories/design/mocks/docking/`
(`docking.ts`: `#movable`, `standsAlone`, its close rule, `undo`; its twins in `_test/docking.test.tsx`).

**Items**, a commit at each; each new test shown failing on the parent:

1. **Edge containers in the one tree** (docking L1, One tree; shell D5): the docked tree is `row(left?, column(row(…
   main …), bottom?), right?)`, the right one the rail's column as now; `normalize` keeps each edge container outermost
   (never inside another split) and drops an empty one (but see item 5's hidden places). `ViewDef.home` gains `left`
   and `bottom` beside `right` and a group id; a home not there is made at its side, `ShellOptions.sizes?: { left?,
   right?, bottom? }` px (defaults `DefaultColumnSize` 340 left and right, `DefaultBottomSize` 180). Pure functions in
   the layout modules (a new `layout-edges.ts` if `layout-ops.ts` would pass 800). Proof: tests in
   `shell/_test/layout.test.ts` (made at each side; normalize after moves keeps them outermost; an empty one dropped;
   sizes honoured and clamped by `MinMainSize`).
2. **The fold in the value** (shell D2, Two kinds of fold): `GroupNode.collapsed` becomes `fold?: { by: 'person' |
   'part' }`; every reader and writer moved (`collapse(group, on)` writes `by: 'person'`); `LayoutVersion` 2; `restore`
   of a version-1 value refuses it and keeps the default (§2 Persistence), in one place. Struct\*'s and the stories'
   uses moved. Proof: tests in `layout.test.ts` and `shell-model.test.ts` (round trip; a version-1 value refused)
   BUGS left two things for this item: a folded group's frame does not follow the layout (`ViewBodies` hands a body
   back to it as a stopgap; keep it unless `fold` lets the frame follow), and `canFold` (a group with nowhere to fold
   to) stays until FOLDS draws the edge fold.
3. **`DockTarget` and `moveTarget`** (docking L2): the union `tab`, `split`, `edge` (home and index), `region` (side),
   `float` (rect) — not `band` (slice-2); `moveTarget(layout, ref, target, rules): ShellLayout | Refusal` pure, ending
   in `normalize`, refusing a lock (item 4) and a move that changes nothing, each refusal with its reason's key;
   `moveGroup(layout, group, target, rules)`, the active view kept. `ShellModel.move(ref, target)` and
   `moveGroup(group, target)` write it through the one layout write; `dock`, `float`, `split`, `merge`, `splitBelow`,
   `moveInColumn` build a `DockTarget` and call it (their signatures kept). `LayoutTarget` is replaced, its callers
   moved (no shim). Proof: tests in `layout.test.ts` (each kind; a refusal each way; moveGroup) and the model's.
4. **Chosen views and locks** (docking L1, Chosen views move, Locks, Whose moves the locks govern):
   `ShellOptions.moves?: 'chosen' | 'all'` (default `chosen`); `ShellViewDef.moves?: true | { float?: false;
   region?: false; docked?: false; join?: false; homes?: readonly Home[] }`; `ShellOptions.locked` and
   `ShellModel.locked` (a State, settable). `ShellModel.mayMove(ref)` (the person's: chosen and not locked) and the
   rules `moveTarget` reads (the view's `moves` object, for every move). `join: false`: never shares a group either
   way. The person's ways checked now: the layout rows of the view and tab menus (`view-menu.ts`: Float, Dock right,
   Split below, … shown only when `mayMove`), the layout commands in `shell-commands.ts` when run by the person.
   `ShellLabels.cannotMove(title)`, `standsAlone(title)`, `layoutLocked`. Proof: tests (`shell-model.test.ts`: chosen
   refuses the person and lets the app; a `moves` object refuses both; `join: false` both ways; locked; a menu test
   in `shell-view.test.tsx` or `view-menu` tests: rows gone for a fixed view and under `locked`).
5. **One close rule** (docking L2, Where a view lives; shell D2, ✕ and fold): a view's ✕ hides it where it is
   (`hidden`, its place kept), in every group (the rail's too: ✕ never folds), an edge container, the region, a
   window; `normalize` keeps a group that holds only hidden views (a hidden place), and its frame draws nothing;
   `show(id)` (Put back) returns it there. A view moved by the person has its new place as its home (no separate
   home field: its place in the layout is it). The rail's button still folds and unfolds the rail's column (§3.2).
   An `onDemand` view's ✕ keeps its rule (hidden until opened). Proof: tests in `shell-model.test.ts` (✕ then Put
   back in each place: group, rail's group, bottom edge, region pane, window) and `shell-view.test.tsx` (the ✕ of the
   rail's group hides its view, the column stays).
6. **Undo** (docking L2, Undo): `ShellModel.undoLayout()`, `canUndoLayout`, the last `layoutUndoDepth` (option,
   default 20) layout values the person's moves wrote (a move, a close, a fold, a resize at its end, a put back); a
   `restore` from outside clears it; the app's own calls are not steps. `view.undo-layout` in `shell-commands.ts`
   (key `mod+alt+z`, `ShellLabels.undoLayout`), refused with a reason when empty or locked. Proof: tests (a move then
   undo; depth; restore clears; the command).
7. **Struct\*'s viewer** (plan Gate 0, item 2): its own views fixed (the default); the views its extensions contribute
   (its `card` parts, `places.cards` in `packages/struct/viewer/src/viewer.tsx`) get `moves: true`. Its canvas panes
   split by its own commands still work (the app's calls). Its tests green; a look test that changes is reported with
   why (✕ on the rail's group now hides its view). Proof: a test in Struct\*'s viewer tests (an extension's panel is
   movable, a built-in one not); its suite green.
8. **The spec and the stories**: the shell `_spec` §2 (the value, edge containers, `fold`, the version, `DockTarget`,
   `moveTarget`, `moveGroup`, locks and whose moves they govern, the close rule, undo), §2.1, §3.1 (✕), §3.2, §6 (the
   labels); its Configuration rows (`moves`, `locked`, `sizes`, `layoutUndoDepth`). The shell's stories that show
   layout rows set `moves: 'all'` or opt their views in. Proof: the sections' diff; the stories build
   (`pnpm -C storybook typecheck` or the repository's story typecheck).

**How**:
- **pure first**: every layout change a pure function over `ShellLayout` with its test; the model only writes.
- **`shell-model.ts` is at 795**: new concerns go into modules the model composes (`layout-edges.ts`, `move-rules.ts`,
  `layout-undo.ts`, …); the model's new public members are delegations.
- **no app words**: nothing in the package names Struct\*'s parts; "extension" never appears in `packages/ui`.
- **API changes are free** (unreleased): no shim, every caller moved in the lane; no breaking-change entry.
- **headers** on every new and modified file (the year range 2026; `@author David Sehnal <david.sehnal@gmail.com>`).
- **tests replace, not pile up**: extend the shell's existing test files; a test of the old `collapsed` rewritten for
  `fold`, never deleted without its equivalent.

**Where**: a worktree on `ui/layout` (`.claude/worktrees/ui-layout`). Touches `packages/ui/src/shell/`, its tests,
stories and `_spec`; `packages/struct/viewer/src/` (item 7) and Struct\*'s tests and stories where they read the moved
API. Out of scope: drawing folds (FOLDS), the drag (DRAG), Move to and the resets (MOVE-TO), the mocks, CSS beyond a
hidden place drawing nothing. Hot files never staged: `pnpm-lock.yaml`, every `package.json`,
`scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Write only in your worktree and your own
temporary space. Never touch the network. Stop and report if the design cannot hold something it names, or if an API
not in the design seems needed.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
```

**Commit as you go**: each item committed before the next (`git commit -- <paths>`), messages `@molstar/ui shell: …`
(Struct\*'s `@molstar/struct-viewer: …` where only it changes), ending with
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 600 words): commits; each item with its proof (the tests by name, how each failed on the parent);
each check with its exit code and test count; every changed expectation with why (Struct\*'s especially); the public
API as it now stands (`ShellOptions`, `ShellViewDef`, `ShellModel`'s new members, `DockTarget`, `Refusal`), for GATE
1's sheet; what you left out or fell back on; drift; the changelog text.
