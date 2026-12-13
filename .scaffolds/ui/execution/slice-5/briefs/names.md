# Lane NAMES: a control's name holds its visible words, checked

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/names`. Beside you: GRAMMAR (`ui/grammar`: `selection/`, `components/tree/`, `components/virtual-list/`, `components/option-list/`, `components/list/`) and SHEETS (`ui/sheets`: `vitest.setup.ts`, `testing/sheet.ts`, the tests that read computed styles); you never edit their files.

**Why**: a control named without its visible words (a toolbar caption, the speed button, a `Select` without its value) passed three lanes' reviews in the last round and was found only by use; the rule becomes a check (WCAG 2.5.3, label in name).

**Read first**: `packages/ui/src/testing/axe.ts` and its callers; the dom spec (`packages/ui/src/dom/_spec/README.md`, its naming rules); `keyShortcutOf` and `captionName` (how names were fixed by hand); `packages/struct/viewer/src/_test/accessibility.test.ts`.

**Items**, each with a test that fails on its parent (say which pins what stands); an item marked "check" is fixed if real,
else reported with how you looked:

1. **The rule in the helper**: `axeViolations` runs axe's `label-content-name-mismatch` (experimental in axe: enabled by
   id, not by tag) wherever it runs; a test of the helper reports a fixture button showing "2×" and named "Speed", and
   passes one named "Speed, 2×" (fails on the parent).
2. **What it reports in the package**: every violation the helper's callers now report, fixed so the name holds the
   visible words (the words first, the rest after, as `captionName` does), or listed as an exception in the dom spec's
   naming rules with its reason; an icon-only control untouched; a rule never turned off per test. A control in
   `tree/`, `virtual-list/`, `option-list/` or `list/` is GRAMMAR's: report it, never edit it.
3. **Struct\*'s views**: Struct\*'s accessibility test runs the same rule (its own axe call, or the shared helper if its
   package declares it: name the entry in the report); what it reports in Struct\*'s views fixed in Struct\* (its
   before-test on the name first) or listed. Every composition site whose name changes (a search, Struct\* and Seq\*).
4. **The spec**: the dom spec's naming rule cites the check and lists the exceptions. Check: whether any medium test
   runs axe over the stories; the rule runs there too.

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\* and Seq\*) and what
changes there, the app's tests on the real part; a file grown past 800 lines is a question in the report; headers on
new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal <david.sehnal@gmail.com>`
added after the existing authors).

A real-layout item names its browser case (`pnpm -C packages/ui test:browser`, Chromium, by hand: run it and give its numbers). A size budget is never met by loading late a control's name, the focus's place or what a key does.

**Where**: a worktree on `ui/names` (`.claude/worktrees/ui-names`). Touches `packages/ui/src/` (testing/axe.ts, the controls it renames, the dom spec), `packages/struct/viewer/src/` (its names and accessibility test). Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report), `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder `scratchpad/names-lane/`, never another's. Write only in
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
