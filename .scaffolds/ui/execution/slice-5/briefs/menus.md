# Lane MENUS: one menu level, menu aim by the four-corner area

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/menus`. Beside you: FORMS-SWITCH
(`ui/forms-switch`: `packages/core/src/util/`, graphics' params, ui's `components/params/` and `forms/`, Struct\*'s
canvas look) and VIDEO (`ui/video`: `packages/extensions/video-export/`); you never edit their files.

**Why**: the authors (`gaps.md`, The authors' morning feedback: "for the submenus, we were supposed to have safe
triangle areas so that the cursor can move diagonally to reach it… and we should use the 4 corner approach anyway";
then "the context menu does have this feature. just the toolbar didn't get this"). `ContextMenu` has menu aim
(`aimsAt`, context-menu spec § 2: a triangle from the pointer to the flyout's near corners); the toolbar's menus
(`components/toolbar/toolbar.tsx`, its menu level: "hovering another row closes it") are a second implementation
without it: the folded toolbar's "Reset the camera" flyout closes as the pointer crosses "Expand the viewport".

**Read first**: the context-menu spec (§ 1, § 2), `components/context-menu/context-menu.tsx`; the toolbar's
`toolbar.tsx` (its menu, `MenuLevel`, `withOwnAction`), the stage spec § 3.2 (the folded toolbar), the toolbar's tests
and stories; `.scaffolds/ui/design/menus-and-selection.md` (the menu's keys).

**Items**, each with a test that fails on its parent:

1. **The four-corner area**: menu aim keeps a flyout while the pointer moves inside the area spanned by where it was
   and the flyout's four corners (the convex hull: a flyout reaching above or below its row, as the folded toolbar's
   does, is aimed at too), with the slack and the stop (`AimStopMs`) as now. `aimsAt`'s tests over the geometry
   (a flyout beside, above-and-beside, below-and-beside its row; a move away; a still pointer). The spec's § 2 says
   the area.
2. **One menu level**: the toolbar's menus use `ContextMenu`'s level (its rows, keys, flyouts, aim, the side with room)
   rather than their own: what the toolbar's menu has that the context menu lacks (opening from a button, the arrow
   back to the button beside a vertical bar, a submenu led by its own action, a tap's menu on touch, the toggles' and
   choices' rows) becomes options of the shared level or stays the toolbar's around it; nothing either menu does today
   is lost (list both menus' tests and keep them green; a behaviour that changes is a question). The code the toolbar
   no longer needs goes.
3. **Every menu with flyouts**: search the package (the command menu, the shell's view menus, the select's, the
   legend's, any other) for a flyout or submenu not on the shared level; each moves to it or is named in the report
   with why not.
4. **The browser case** (`pnpm -C packages/ui test:browser`, Chromium, by hand): a diagonal pointer path from a row to
   its flyout across another row, in the folded toolbar and in a context menu, the flyout stays and its row is
   reached; a straight move down the menu switches the flyout after the stop. Run it and give its numbers.

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\*, Seq\* and the
extensions: every toolbar and menu they compose) and what changes there, the app's tests on the real part; a file grown
past 800 lines is a question in the report; headers on new and modified files (the Mol\* header, the year range ending
2026, `@author David Sehnal <david.sehnal@gmail.com>` added after the existing authors).

A real-layout item names its browser case (item 4). A size budget is never met by loading late a control's name, the
focus's place or what a key does; the shell and stage views' sizes are measured and named (the toolbar sharing the
context menu's level may change either).

**Where**: a worktree on `ui/menus` (`.claude/worktrees/ui-menus`). Touches `packages/ui/src/components/toolbar/`,
`components/context-menu/`, the other menus item 3 finds, their specs, stories and tests, and the browser tier's
files. Hot files never staged: `pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report),
`scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder
`scratchpad/menus-lane/`, never another's. Write only in your worktree. Never touch the network. Never start Storybook,
a dev server or any server. Never use `git stash`. Never merge another branch into yours. Code, comments, tests and
specs never cite the scaffold (no `.scaffolds/` path, no design file or item names, no lane or slice names).

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start; every perf or size row past its baseline named in the report:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq packages/extensions
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
pnpm -C packages/ui styles:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
node scripts/workspace/check.mjs
pnpm -C packages/ui test:perf
pnpm -C packages/ui size
pnpm -C packages/ui test:browser
```

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages `@molstar/ui: …`, the trailer
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent; what became an
option of the shared level and what stayed the toolbar's; the menus item 3 found; each check with its exit code and test
count; the browser case's numbers; every size and perf row; every composition site and what changes there; export
entries needed; the changelog text.
