# Lane FIXES-STRUCT-2: Struct\*'s bar on `SelectionBar`, the shared field rule, a ✕ on its Restore notices, its scale bar kept clear

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/fixes-struct-2`. Nothing runs beside you.
You edit `packages/struct/` only (the viewer, its storybook, `apps/struct-viewer`'s tests where a decided change moves
them); if a shared part cannot hold an item, stop and report it.

**Why**: the authors' decisions (`.scaffolds/ui/execution/slice-3/gate-2.md`, Answered: questions 2 and 3; and
`fixes.md`'s Open items from 2026-12-06): Struct\*'s bar moves onto `SelectionBar` now that its gaps are fixed; Struct\*
takes the shared text-field rule (Mod+Shift+V now kept); "would work with toasts with undo as well": a ✕ on every notice
with an action; the scale bar kept clear of the stage's bottom row (the authors chose "the stage keeps it clear").

**Read first**: `gate-2.md`; `fixes.md` (Open); `packages/ui/src/status/_spec/README.md` § 1, § 2 (the bar: roving
toolbar, descriptions, `menuSide`, `onMore(anchor, { side, keyboard })`, `returnFocus`; a ✕ on a message with actions);
`packages/ui/src/stage/_spec/README.md` § 2 (`StageModel.setOverlayBox`); `commands/_spec` § 6.1 (`fieldKeepsChord`);
the viewer's `_spec` (Bar, Command menu's keys, Snapshots); the held commits: `5b15ffcf5` (the bar on `SelectionBar`,
reverted by `a1fe108d9`), `0ccef82e2` (its app-test follow-up), `43d405dbd` (the viewer's own field rule kept).

**Items**, one commit each, each with a test that fails on its parent:

1. **The bar on `SelectionBar`**: bring back `5b15ffcf5` (`git revert a1fe108d9`, then fix what changed since) with the
   decided differences only: ✕ right after the words, labelled actions without separators, a press on the words
   focusing the selection, its menu on ⋯ (above the bar: `menuSide` / `openMenuAbove`, the first row ringed from the
   keyboard), one Tab stop with arrows, each action's sentence its accessible description (so
   `apps/struct-viewer`'s selection-kinds test asserts the name "Color" and the description "Color the 1 residue …"),
   `returnFocus` to the canvas when ✕ empties it. The before-test "Color, Show as and Hide in that order, then Clear"
   becomes the decided order, citing GATE 2 question 2.
2. **The shared field rule**: the viewer's own `fieldKeepsChord` copy goes for `@molstar/ui/commands/keys`' (revert
   `43d405dbd`'s copy); a test that Mod+Shift+V stays in a viewer field.
3. **A ✕ on Struct\*'s Restore notices**: the bar's "Selection cleared · Restore" and a removed snapshot's "Removed … ·
   Restore" get a ✕ after Restore ("Dismiss", reachable by keyboard); a click elsewhere on the notice does nothing; the
   time-out stays. Tests for both.
4. **The scale bar declared to the stage**: wherever Struct\*'s canvas draws its scale bar (find it: the canvas overlay
   with "Å"), its box goes to the stage by `StageModel.setOverlayBox('scale-bar', box)` on each change of its box (and
   `undefined` when hidden); the bottom row then lifts clear at every width. Test: at a compact stage with the bar's
   notice shown, the notice's box does not meet the scale bar's.
5. **The spec**: the viewer's Bar, keys, Snapshots and Stage sections. Proof: the diff.

**How**: headers on new and modified files (year range 2026, `@author David Sehnal <david.sehnal@gmail.com>`); Struct\*'s
look tests green, a diff explained by these decisions or asked.

**Where**: a worktree on `ui/fixes-struct-2` (`.claude/worktrees/ui-fixes-struct-2`). Hot files never staged:
`pnpm-lock.yaml`, every `package.json`, `scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Your own
temporary folder `scratchpad/fixes-struct-2-lane/`. Write only in your worktree. Never touch the network. Never use `git
stash`. Never merge another branch into yours.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start; every size or perf row past its baseline named:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
pnpm -C packages/ui styles:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
node scripts/workspace/check.mjs
pnpm -C packages/ui test:perf
pnpm -C packages/ui size
```

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages `Struct* viewer: …`, the trailer
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 400 words): commits; each item with its proof and how its test failed on the parent; each check with
its exit code and test count; size and perf rows; the changelog text.
