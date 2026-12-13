# Lane CANARIES: every shared check proves it can see

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (the worktree made at this brief's commit
or later; `git log --oneline -1` shows it; stop otherwise). Branch `ui/canaries`. Beside you: QUESTIONS (`ui/questions`: ui's `selection/`, `components/select/`, the key captions, the eye) and RESIDUE (`ui/residue`: Struct\*'s scene tree, the video export, the effect order, two flaky tests); you never edit their files.

**Why**: a check went blind where two green merges met: after the test setup's sheets were flattened and the name check was added, the shell root's `overflow: hidden` over jsdom's zero boxes left axe reading no visible words inside it, matching nothing in seven of an app's runs, green; only a probe in one app's test caught it. The rule since (the instance's principles): every check helper the tests share has a canary, a test that plants what the check must report inside the real composition it guards and fails when the check reports nothing; a change to the test environment runs the canaries.

**Read first**: ui's `testing/axe.ts`, `testing/sheet.ts`, `testing/flatten.ts` and their tests; the root `vitest.setup.ts`; `test-harness/src/alloc.ts` (the allocation guard) and its users (`*.quick.ts`); the dom spec's naming section; Struct\*'s accessibility tests (search `axe` in `packages/struct`).

**Items**, each with a test that fails on its parent:

1. **axe's canary**: a test that mounts the real shell (and one Struct\*'s viewer, medium if it is slow) with a planted
   control named without its visible words inside the shell's root (and inside an `overflow: hidden` ancestor), and
   asserts the helper reports it; a second planted violation of another rule the helper runs. Show it bites: a test
   (or a note in the report with the run) where the check is blinded (the root's clipping as before NAMES-2's fix, or
   the rule turned off) and the canary fails.
2. **The allocation guard's canary**: a case that allocates on purpose inside a measured frame and asserts the guard
   reports it (the `test:perf` tier's harness); and one that allocates nothing and passes. In the tier it belongs to;
   say how it runs.
3. **The sheets' parse canary**: a test that reads a computed style only a flattened nested rule gives (a rule inside
   `@layer` or nesting) in the test setup, failing when the flattening is off.
4. **Runs on a change to the test environment**: the canaries run in the quick lane (or medium for the viewer's), and
   the test setup's spec (or the dom spec's testing section) names them; a comment at each check helper points to its
   canary.

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\*, Seq\* and the
extensions) and what changes there, the app's tests on the real part; a file grown past 800 lines is a question in the
report; headers on new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal
<david.sehnal@gmail.com>` added after the existing authors); every rule in its package's `_spec` in the same commit. A
public API change beyond the brief is a question, not a change (ui, Struct\* and Seq\* are unreleased: no shims, no
breaking entries). A size budget is never met by loading late a control's name, the focus's place or what a key does.

**Where**: a worktree on `ui/canaries` (`.claude/worktrees/ui-canaries`). Touches `packages/ui/src/testing/`, `test-harness/src/` (its canary only), the root `vitest.setup.ts` only if a canary needs a hook, Struct\*'s accessibility test files (its canary only), the specs that name the checks. Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report),
`scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder
`scratchpad/canaries-lane/`, never another's. Write only in your worktree. Never touch the network. Never start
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

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages `@molstar/ui: …` (`Test harness: …`, `Struct*: …` for those), the trailer
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent; each check with
its exit code and test count; every size and perf row; every composition site of a changed part and what changes there;
export entries needed; the changelog text.
