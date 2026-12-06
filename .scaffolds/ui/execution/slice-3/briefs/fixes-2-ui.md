# Lane FIXES-2-UI: the novice pass's items in the package

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/fixes-2-ui`. Beside you: FIXES-2-STRUCT
(`ui/fixes-2-struct`: `packages/struct/` only); you never edit Struct\*'s files.

**Why**: the novice pass found these, each reproduced in a browser by the orchestrator (`fixes.md`, Open).

**Read first**: `fixes.md` (Open); the specs of the parts you touch (`status/_spec` § 1–2, `components/breadcrumb`'s
spec, `forms`' params form spec if any, `commands/_spec` § 6, the dom spec § 7 on `rovingFocus` and `keepFocus`);
`.scaffolds/ui/design/keys.md` K2 (a field's own Escape first) and its precedent line (an Escape backs out one layer:
a field, a tool, a selection).

**Items**, each with a test that fails on its parent:

1. **The status line's ✕ keeps the focus** (`status/status-line.tsx`): a keyboard ✕ on a message with actions removes
   the button and leaves the focus on `body`. With the focus inside the message, its ✕ gives it to a `returnFocus?: ()
   => HTMLElement | null | undefined` the status line takes (as `SelectionBar` does), else the next focusable part of
   the line, never `body`; a stage passes its canvas box. The spec (status § 1).
2. **A breadcrumb keeps the focus** (`components/breadcrumb/`): a step pressed (or ⌥↑ widening, which removes the last
   steps) leaves the focus on `body`. A step's button whose step stays keeps its element (keyed by the step, not
   rebuilt), and a focused button removed gives the focus to the new last step. Test: press a middle step by click and
   by Enter, activeElement is a step of the breadcrumb; ⌥↓ then narrows. The spec.
3. **A story file exports only stories**: `status/_stories/selection-bar.stories.tsx` (`SelectionBench`),
   `components/breadcrumb/_stories/breadcrumb.stories.tsx` (`CrumbBench`),
   `components/command-menu/_stories/find.stories.tsx` (`FindStage`), `commands/_stories/keys.stories.tsx`
   (`keysDemo`, `ContextsView`, `LadderView`) each draw as a broken story in Storybook. Move each helper into a file of
   its own beside the stories (as `components/tree/_stories/selection-bench.tsx` does), its tests importing from there.
   A quick-lane test in the package fails on a `*.stories.ts(x)` whose named exports are not stories (an
   `export function`, `class`, or a lowercase `export const`), unless the meta's `excludeStories` names it.
4. **A params form's text field: Escape backs out** (the params form's text input, `forms/`): Escape with a draft that
   differs from the committed value puts the committed value back and keeps the focus (the field's own Escape,
   `data-msui-escape` while a draft is open, so the ladder does not hear it); an Escape with no draft is not the
   field's (the ladder hears it). Mid-composition (IME) Escape stays the IME's. Check what the form does on blur and
   Enter today and keep it. The spec.
5. **Story gaps** (B6: a story's hint promises only what it binds): the selection bar's Default story passes a
   `returnFocus` (the list); Mixed kinds' hint matches the story's start (or the story starts where the hint says);
   Narrow's ⋯ opens a menu (or its note says it is a static bar).

6. **The selection bar's yield order** (decided by the authors, 2026-12-06, "Actions drop words first"): when the
   bar does not fit, its actions drop their words first (icon only, the label its accessible name and tip), then its
   words cut, then a Narrow to; the ✕ and ⋯ never shrink (status § 2, "One line", and its Why).

Check and fix if real (each with a test when real; say what you found when not): Shift+click on a tree row and a
`selectionOfOne` list leaves the browser's text selection on the labels (story Tree/Selection; a press with Shift
should not select text).

**How**: no app word in `packages/ui`; a look correction takes the narrowest token; every class defined (styles § 9);
headers on new and modified files (year range 2026, `@author David Sehnal <david.sehnal@gmail.com>`).

**Where**: a worktree on `ui/fixes-2-ui` (`.claude/worktrees/ui-fixes-2-ui`). Touches `packages/ui/src/` (status,
breadcrumb, command-menu stories, commands stories, forms, tree). Hot files never staged: `pnpm-lock.yaml`, every
`package.json` (name the export entries you need), `scripts/workspace/inventory.json`, `.v6/changelogs/`,
`.scaffolds/ui/`. Your own temporary folder `scratchpad/fixes-2-ui-lane/`, never another's. Write only in your
worktree. Never touch the network. Never use `git stash`. Never merge another branch into yours.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start; every size or perf row past its baseline named in the report:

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

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages `@molstar/ui: …`, the trailer
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent; each check
with its exit code and test count; every size and perf row; export entries needed; the changelog text.
