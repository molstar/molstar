# Lane SPLIT: the shell's two files under the module bound, no behaviour change

**Model**: fast (a closed list of moves with named outputs; a strong review after). **Base**: `ui/scaffold` at the
orchestrator's head (`git reset --hard ui/scaffold` first, then `git log --oneline -1` shows `23f20db28` or later; stop
otherwise). Branch `ui/split`. Nothing beside you.

**Why**: slice-1's first lane (plan, Stage 1). The docking design adds dock targets, the drag, Move to and edge
containers to the shell; `shell-model.ts` (1736 lines) and `shell-view.tsx` (2285) are past the 800-line module bound
already, and `shell-view.tsx` is past its file-size baseline (2263), so the instance's `file-size` check fails. The
later lanes land in modules of their own only if these two are split first, by what each part does.

**Read first**: `packages/ui/src/shell/_spec/README.md` (§2 the model, §3 the views: the parts you will name files
after); `packages/ui/AGENTS.md`; the root `AGENTS.md` (Rules, Tests); `.scaffolds/ui/_checks/file-size.json` and
`file-size-baseline.json`.

**Items**, a commit at each:

1. **The model's declarations out**: the types, interfaces, labels and small pure helpers at the top of
   `shell-model.ts` (lines 1–498: `ViewPlacement` … `ShellLabels`, `DefaultShellLabels`, `ShowOptions`, `viewRef`,
   `viewIdOf`, `keyOf`, the home predicates) into `shell-types.ts` and `shell-labels.ts`; `shell-model.ts` re-exports
   every name it exports today. Proof: `git diff` shows moves only; `npx tsc -b` green; the shell's tests unchanged.
2. **The model's parts out of the class**: what the class does through private state, moved by concern into
   modules the class composes, the class keeping its public methods as one-line delegations where needed:
   - the region and sizes (`#clampRegion`, `#clampSizes`, `#regionPanes`, `#cornerPanes`, `#paneNodeIn`, fit and
     resize helpers) as pure functions over `ShellLayout` in `region-sizes.ts`;
   - the panes' state (`paneStatus`, `panePort`, `setPaneTitle`, `paneTitle`, `paneInsets`, `setOverChrome`,
     hovered, focused, active pane, maximize) as a collaborator in `pane-state.ts`;
   - the layers and the frame's chrome (`card`, `page`, `modal`, `back`, `backTarget`, expand, fullscreen, the mode
     and area) as a collaborator in `shell-chrome.ts`;
   - the subjects and focus per view in `view-state.ts`.
   Every public member of `ShellModel` stays, same signature and behaviour. `shell-model.ts` under 800 lines. Proof:
   `wc -l`; the shell's tests and Struct\*'s unchanged and green.
3. **The view's parts out**: `shell-view.tsx`'s functions moved by what they draw into modules beside it:
   `dock-tree.tsx` (`DockTree`, `buildNode`, `nodeShows`, `sameTree`, `sameShape`, `flexIndex`, `Splitter`,
   `GroupView`, `PaneGroupView`, `Tabs`, `groupNode`, `shownState`), `region-view.tsx` (`Region`, `holds`,
   `TopOverlay`, `MaximizedHost`, `paneInputs`), `rail-view.tsx` (`Rail`, `RailToggle`, `menuRoot`), `windows-view.tsx`
   (`WindowsLayer`, `WindowView`, `anchorIn`), `layer-hosts.tsx` (`CardHost`, `PageHost`, `ModalHost`, `KeptFrame`,
   `focusInitial`), `shell-overlays.tsx` (`BusyOverlay`, `FileDrop`), `compact-view.tsx` (`Compact`); the shared small
   helpers (`shownViews`, `hasShown`, `activeOf`, the `same*` comparers) in `view-helpers.ts`. `shell-view.tsx` keeps
   `ShellView`, `Desktop`, `cycleRegions` and its exports (`ShellBusy`, `ShellViewProps`, `ShellView`), under 800
   lines. The names above are a map, not a law: a cut that keeps a cycle out or a file under the bound better wins;
   say why. Proof: `wc -l`; the shell's tests and Struct\*'s unchanged and green.
4. **`layout.ts`** (1055): split by concern the same way (the index, `normalize`, the operations, persistence), or
   say in its header comment why it stays whole; re-export as item 1 does. Proof: `wc -l`, or the comment.
5. **The baselines**: `shell-model.ts` and `shell-view.tsx` removed from `.scaffolds/ui/_checks/file-size-baseline.json`
   (it may end `{}`). Proof: `node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui` reports no shell
   file (the notes on `commands/manager.ts` and `history/history-model.ts` are not yours).
6. **The spec's map**: `packages/ui/src/shell/_spec/README.md` names the files where it says which file holds what;
   nothing else in it changes. Proof: the section's diff.

**How**:
- **moves only**: no rename of a public name, no signature change, no behaviour change, no new feature; a function
  moved keeps its body and comments; a private method turned into a function takes what it read as parameters.
  If a cut forces a behaviour change, stop and report it.
- **no cycles**: a moved module never imports `shell-model.ts` or `shell-view.tsx` back except for types
  (`import type`); `pnpm lint` checks `export *` in cycles: use named re-exports.
- **consumers unchanged**: every import of `@molstar/ui/shell/shell-model`, `…/shell-view` and `…/layout` in
  Struct\*, Seq\*, the apps, the stories and the tests resolves as before with no edit (the package's `./*` export
  makes the new files public paths too: fine).
- **headers**: every new file the Mol\* header, the authors of the file it came from, plus `@author David Sehnal
  <david.sehnal@gmail.com>`; every modified file its year range to 2026.
- **reuse**: `@molstar/core` helpers where a moved helper duplicates one; say which, change nothing else.
- **tests**: none changed except an import path, if one must; no test deleted or weakened.

**Where**: a worktree on `ui/split` (`.claude/worktrees/ui-split`). Touches `packages/ui/src/shell/*.ts(x)` (not
`_test/`, `_stories/` unless an import path), the shell's `_spec`, `file-size-baseline.json`. Out of scope: behaviour,
CSS, other folders. Hot files never staged: `pnpm-lock.yaml`, `packages/ui/package.json`,
`scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/execution/`. Write only in your worktree and
your own temporary space. Never touch the network.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
pnpm check:workspace
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/ui
```

Already red at the base: `file-size` (the shell's two files: yours to fix); `no-design-citations` on
`packages/ui/src/dom/_spec/README.md:172` and local paths in `.scaffolds/struct/` briefs (not yours). Stage before the
scaffold checks (`git add`). Runs name their folders.

**Commit as you go**: each item committed before the next (`git commit -- <paths>`), messages `@molstar/ui shell: …`
ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 500 words): commits; each item with its proof (the line counts before and after); each check with its
exit code and test count; every test file touched and why; what you left out or fell back on, and any cut that differs
from the map with why; drift between the spec and the code you noticed.
