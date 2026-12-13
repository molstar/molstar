# Lane SHEETS: the tests see every rule

**Model**: fast. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/sheets`. Beside you: NAMES (`ui/names`: `testing/axe.ts`, controls it renames, the dom spec, Struct\*'s names) and GRAMMAR (`ui/grammar`: `selection/`, the lists); you never edit their files.

**Why**: jsdom refuses a nested rule whose selector does not begin with `&` (22 of 58 generated modules), so the tests' computed styles miss those rules; its message is filtered by sheet. Flattening the shipped CSS cost +6.4 kB, so the test setup alone flattens what it adopts (decided by the authors).

**Read first**: `vitest.setup.ts` (the filter, around line 47); `packages/ui/src/testing/sheet.ts` (`applyGeneratedSheet`); the generator (`pnpm -C packages/ui styles:check`, its source under `packages/ui/scripts/` or wherever `styles` runs); `stage/_test/stage-slots.test.tsx`.

**Items**, each with a test that fails on its parent (say which pins what stands); an item marked "check" is fixed if real,
else reported with how you looked:

1. **Flattened in the test setup**: where the tests adopt `@molstar/ui`'s generated sheets, the nesting is written flat
   for jsdom (a function of the sheet's text, quick and tested on its own cases: `&`-less nested selectors, at-rules,
   layers); the shipped CSS unchanged (`styles:check` and `size` as before: give both).
2. **The filter removed**: no "Could not parse CSS stylesheet" in the full quick run of ui, Struct\*, Seq\* (give the
   count from the run's output, 0); `applyGeneratedSheet` folded in where it then repeats the setup.
3. **The tests that change**: each test whose result changes now that jsdom keeps every rule (about 27 read the nested
   text), rewritten to read the rule's effect, never the CSS text; each listed with what it asserted before and after.
   A test that turns red because a rule now applies is a bug or a test's error: say which, fix the test only when the
   rule is right.

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\* and Seq\*) and what
changes there, the app's tests on the real part; a file grown past 800 lines is a question in the report; headers on
new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal <david.sehnal@gmail.com>`
added after the existing authors).

**Where**: a worktree on `ui/sheets` (`.claude/worktrees/ui-sheets`). Touches `vitest.setup.ts`, `packages/ui/src/testing/`, the tests that read computed styles in ui, Struct\* and Seq\*. Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report), `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder `scratchpad/sheets-lane/`, never another's. Write only in
your worktree. Never touch the network. Never start Storybook, a dev server or any server. Never use `git stash`. Never merge another branch into yours. Code, comments,
tests and specs never cite the scaffold (no `.scaffolds/` path, no design file or item names like "C2", no lane or
slice names).

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start; every perf or size row past its baseline named in the report:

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

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent (or that
it pins what stands); each check with its exit code and test count; every size and perf row; every composition site of a
changed part and what changes there; export entries needed; the changelog text.
