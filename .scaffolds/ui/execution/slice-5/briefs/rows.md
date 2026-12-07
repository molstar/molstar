# Lane ROWS: a tree row is data; the console with the views; the command icon

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/rows`. Beside you: CROP (`ui/crop`:
Struct\*'s export, the video's `struct/run.ts`) and MOVES (`ui/moves`: ui's `components/icon/`, `forms/labels.ts`,
`stage/placeholders.tsx`; the glyphs', SNFG's and the words' homes and their callers' imports, the extensions' icon
imports); you never edit their files, and you touch an import line only where your item needs it (the orchestrator
merges the two).

**Why**: the authors (`gaps.md`, The authors' morning feedback). (1) PAE's tree row opens onto "Open the PAE plot" under
it (the model-archive extension's `compact` body, `SceneOtherRowPart.compact`), beside the row's own open button and the
inspector's: "an action does not belong in the tree as a row; the same for similar features"; decided: a tree row is
data (its name, its line, its eye, its trailing buttons and menu); actions are those buttons, the menu, Enter or a
double-click, and the inspector's footer. (2) The PyMOL / VMD console's rail tab sits at the rail's foot beside History
and Settings; decided: to the top, with the views. (3) The rail's corner draws `search` for the command menu, Home's
footer `command`; decided: the `command` icon for the command menu everywhere; the console keeps `terminal`.

**Read first**: Struct\*'s viewer spec › Scene (Other rows, Extras, the lazy stubs), `spec.ts` (`SceneOtherRowPart`),
`views/scene/scene-view.tsx`, `views/scene/scene-other-rows.tsx`; the model-archive, assembly-symmetry and anvil
extensions' `src/struct/viewer.ts`; `views.tsx` (the rail's tabs and corner), `commands.ts` (`view.open-commands`), Home
(its footer); the command-language extension's `src/struct-viewer.tsx`; the shell spec (rail tabs, `dock`).

**Items**, each with a test that fails on its parent (or, for a removal, the tests that go and what pins the rest):

1. **A tree row is data**: `SceneOtherRowPart.compact` goes (its spec text, the `place-body` row, `data-struct-other-compact`,
   PAE's compact body and its tests and story); PAE's plot opens from its row's trailing button, Enter, a double-click and
   the inspector, as now. Then the audit: every tree row (Other rows of each extension, Extras, the lazy stubs' "Loads
   when opened", any body under a row) listed in the report with what it draws under or in the row and whether a click or
   a row acts; a row or body that is an action becomes the row's button, menu or the inspector's footer, or is named as a
   question. The viewer spec says the rule (a tree row is data; its actions are its buttons, its menu, Enter, a
   double-click and the inspector).
2. **The console with the views**: the console's rail tab drops `dock: 'foot'` (at the top, after the views it follows:
   your read of the order, named in the report); its tests and the spec's rail list.
3. **The command icon**: the rail's corner (`core.rail.commands`), `view.open-commands`' own icon and Home's draw
   `command`; a search for every other place the command menu is drawn or named with an icon (Help, the keys' list, the
   stories), each changed or named; the console keeps `terminal`, a search field keeps `search`.

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\*, Seq\* and the
extensions) and what changes there, the app's tests on the real part; a file grown past 800 lines is a question in the
report; headers on new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal
<david.sehnal@gmail.com>` added after the existing authors); every rule in its package's `_spec` in the same commit. A
public API change beyond the brief is a question, not a change (ui, Struct\* and Seq\* are unreleased: no shims, no
breaking entries). A size budget is never met by loading late a control's name, the focus's place or what a key does.

**Where**: a worktree on `ui/rows` (`.claude/worktrees/ui-rows`). Touches Struct\*'s viewer (`spec.ts`, `views/scene/`,
`views.tsx`, `commands.ts`, Home, their spec and tests), its storybook stories of these parts, and the extensions'
`src/struct/` (model-archive, assembly-symmetry, anvil, command-language) with their tests. Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report),
`scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder
`scratchpad/rows-lane/`, never another's. Write only in your worktree. Never touch the network. Never start
Storybook, a dev server or any server. Never use `git stash`. Never merge another branch into yours. Code, comments,
tests and specs never cite the scaffold (no `.scaffolds/` path, no design file or item names, no lane or slice names).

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
pnpm -C packages/struct/plugin size
```

(`pnpm -C packages/struct/plugin size`'s `engine, default` row fails on the base, 1402.1 against 1393: report it, it is
not yours.)

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages `Struct*: …` (`@molstar/ui: …`, `Model archive: …`, `Command language: …` for those packages), the trailer
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent; each check with
its exit code and test count; every size and perf row; every composition site of a changed part and what changes there;
export entries needed; the changelog text.
