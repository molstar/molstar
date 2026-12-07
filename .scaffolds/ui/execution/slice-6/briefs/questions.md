# Lane QUESTIONS: the authors' answers to slice-5's open questions

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (the worktree made at this brief's commit
or later; `git log --oneline -1` shows it; stop otherwise). Branch `ui/questions`. Beside you: CANARIES (`ui/canaries`: `testing/`, the test harness) and RESIDUE (`ui/residue`: Struct\*'s scene tree's picking moved to `scene-pick.ts`, the video export, the effect order). In `packages/struct/viewer/src/views/scene/scene-tree.ts` you edit only `eyeName` and the eye's words; RESIDUE moves only its picking (`pick`, `unpicks`, `pickNode`, `activate`, `familyTarget`); never the other's lines.

**Why**: the authors answered slice-5's open questions at slice-6's Gate 0 ("as recommended"): (2) Shift+Home and Shift+End extend the range to the list's ends, every list by the grammar's table; (3) a select opens with the focus on its current option, typing going to its search; (4) the key captions ("⌘F", "⌘K") are named by their words ("Search", "Commands"), the keys in `aria-keyshortcuts`, the caption a hint; (5) a partly hidden parent's eye keeps the two states, the row's line saying "some hidden"; (6) an eye has a constant name ("Visibility of X" or your read of the shortest true words) with `aria-pressed` alone carrying its state, in ui's legend and Struct\*'s eyes together; (7) the inspector header's eye reads the row's state (the cascade's), as the tree.

**Read first**: ui's menus-and-selection design (`.scaffolds/ui/design/menus-and-selection.md`, M2: the grammar) as context only (never cited); `selection/_spec`, `selection/_test/grammar-table.ts`; `components/select/` and its spec; the styles spec § 10 (the key exception) and the dom spec's naming; `components/legend/` (its eye); Struct\*'s `views/scene/scene-eye.tsx`, `scene-tree.ts` (`eyeName`), `scene-other-rows.tsx`, `scene-view.tsx`, the viewer spec › Scene (the eyes, the inspector header); the rail's corner caption (`views.tsx`, `core.rail.commands`) and Struct\*'s search caption.

**Items**, each with a test that fails on its parent:

1. **Shift+Home / Shift+End** extend from the anchor to the first / last row in every list on the grammar's table
   (`Tree`, `VirtualList`, a multi `OptionList`, `GroupedList`); a single-choice list as its table row says; the
   grammar's table gains the rows; the selection spec says it. A scrolled `VirtualList`'s end row is brought into view
   (a browser case if the jsdom test cannot show it: name it).
2. **A select opens on its current option**: the focus on the selected option (else the first), typing a character
   moves it to the search with that character; ↑↓ from the option; Escape as now. The select's spec and tests; every
   composition site (a search) and what changes there.
3. **The key captions named by their words**: the exception in the styles spec § 10 (a control showing only a key it
   lists) removed: such a control is named by its action ("Search", "Commands"), its keys in `aria-keyshortcuts`, the
   caption drawn as a hint; the name check's exception list shrinks with it; every such control in ui, Struct\* and
   Seq\* (a search) renamed.
4. **The eye's name**: constant (one phrase for shown and hidden), `aria-pressed` the state, in ui's legend and
   Struct\*'s Scene eyes (rows, the inspector header, the Sequence tracks); its tests read `aria-pressed`; the status
   line's words unchanged; the tree and legend specs say the rule.
5. **A partly hidden parent**: its eye in the two states (as now); the row's line says "some hidden" while a child is
   hidden and the parent shown; the tree spec's two states line says it.
6. **The inspector header's eye** reads the row's state (the cascade's), as the tree; a test pressing a child's eye
   and reading the header's `aria-pressed`.

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\*, Seq\* and the
extensions) and what changes there, the app's tests on the real part; a file grown past 800 lines is a question in the
report; headers on new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal
<david.sehnal@gmail.com>` added after the existing authors); every rule in its package's `_spec` in the same commit. A
public API change beyond the brief is a question, not a change (ui, Struct\* and Seq\* are unreleased: no shims, no
breaking entries). A size budget is never met by loading late a control's name, the focus's place or what a key does.

**Where**: a worktree on `ui/questions` (`.claude/worktrees/ui-questions`). Touches ui's `selection/`, `components/select/`, `components/legend/`, the list parts' key handling for item 1, the styles and dom specs' naming lines; Struct\*'s scene eye (`scene-eye.tsx`, `eyeName` in `scene-tree.ts`, `scene-other-rows.tsx`, `scene-view.tsx`), the captioned controls item 3 finds in Struct\* and Seq\*, their specs and tests. Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report),
`scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder
`scratchpad/questions-lane/`, never another's. Write only in your worktree. Never touch the network. Never start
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

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages `@molstar/ui: …` (`Struct*: …`, `Seq*: …` for those), the trailer
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent; each check with
its exit code and test count; every size and perf row; every composition site of a changed part and what changes there;
export entries needed; the changelog text.
