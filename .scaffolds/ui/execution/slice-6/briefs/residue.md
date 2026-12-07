# Lane RESIDUE: slice-5's residue closed

**Model**: fast. **Base**: `ui/scaffold` at the orchestrator's head (the worktree made at this brief's commit
or later; `git log --oneline -1` shows it; stop otherwise). Branch `ui/residue`. Beside you: CANARIES (`ui/canaries`) and QUESTIONS (`ui/questions`: ui's selection, select, legend, the key captions; Struct\*'s eyes). In `packages/struct/viewer/src/views/scene/scene-tree.ts` you move only its picking (`pick`, `unpicks`, `pickNode`, `activate`, `familyTarget`); QUESTIONS edits only `eyeName` and the eye's words there; never the other's lines.

**Why**: what slice-5 carried (its fixes, Carried): `scene-tree.ts` past 800 lines (856); the scene tests' `rowsUnder` copied into three files; the video export's saved line naming one side's cut when both are cut, and its restore reaching the story model's `sync` by a duck-typed cast; the effect order not noticing an undo back to the first move's order while a second move is in flight (until the sends settle); two order-dependent flakes seen once each (ui's `toolbar-menu.test.tsx` "leaves no listener… while paused": 6 against 0; Struct\*'s plugin `features/hover/_test/numbering.test.ts`, EC-327: "Chain A …" against "MET 23").

**Read first**: Struct\*'s `views/scene/scene-tree.ts`, `scene-pick.ts`; the scene tests using `rowsUnder` (Struct\*'s `scene-other.test.tsx`, the model-archive and assembly-symmetry extensions' `struct-viewer.test.tsx`); the video export's `struct/animation-model.ts` (`savedLine`), `struct/run.ts` (`saveScene`'s restore) and Struct\*'s story model (`models.snapshots`' `sync`); Struct\*'s `features/canvas/effect-order.ts` and its test; the two flaky tests and the root AGENTS.md's Tests section (files share a module registry).

**Items**, each with a test that fails on its parent:

1. **The split**: `scene-tree.ts`'s picking into `scene-pick.ts` (beside `pickedOf`), a pure move: no behaviour
   change, the tests unchanged and green, the file under 800 lines.
2. **One `rowsUnder`**: one helper the three test files import. If it needs an export entry (a Struct\* viewer test
   helper reachable by the extensions' tests), name the entry in the report and leave the copies until the
   orchestrator adds it; say which.
3. **The saved line** names both sides when both are cut ("101 × 77 → 100 × 76 px for H.264"); a test.
4. **The restore's `sync`** through the story model's type (no cast): the model's type exposes it where `run.ts`
   reaches it, or the restore asks the model through a typed port; the cancel/error test still green.
5. **The effect order's in-flight undo**: an undo back to the first move's order while a second move is being sent is
   noticed at once (the moved order dropped), not when the sends settle; a test with a held second send.
6. **The two flakes**: each reproduced by file order (`--sequence.shuffle` with a seed, or the file run after a named
   other), its cause found (a listener or timer left by an earlier file; a module state a file changes and does not
   restore), fixed where the leak is (the leaking file restores, or `vitest.setup.ts` if it is a class of leak), with
   the seed or the order that reproduced it in the report. If one cannot be reproduced in 20 seeded runs, say so and
   leave it.

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\*, Seq\* and the
extensions) and what changes there, the app's tests on the real part; a file grown past 800 lines is a question in the
report; headers on new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal
<david.sehnal@gmail.com>` added after the existing authors); every rule in its package's `_spec` in the same commit. A
public API change beyond the brief is a question, not a change (ui, Struct\* and Seq\* are unreleased: no shims, no
breaking entries). A size budget is never met by loading late a control's name, the focus's place or what a key does.

**Where**: a worktree on `ui/residue` (`.claude/worktrees/ui-residue`). Touches Struct\*'s `views/scene/scene-tree.ts` (its picking only), `scene-pick.ts`, the three scene test files, the video export's `struct/`, Struct\*'s story model's type where the restore needs it, `features/canvas/effect-order.ts`, the two flaky tests and the file(s) that leak into them. Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report),
`scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder
`scratchpad/residue-lane/`, never another's. Write only in your worktree. Never touch the network. Never start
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

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages `Struct*: …` (`Video export: …`, `@molstar/ui: …` for those), the trailer
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent; each check with
its exit code and test count; every size and perf row; every composition site of a changed part and what changes there;
export entries needed; the changelog text.
