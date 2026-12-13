# Lane CARRIED: jsdom's CSS warning; the announcement test on fake timers

**Model**: fast. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/carried`. Beside you: DOM (`ui/dom`: `packages/ui/src/dom/`, `shell/`); you never edit their files.

**Why**: slice-4's plan (`.scaffolds/ui/execution/slice-4/plan.md`), Gate 0 and GATE 1 agreed by the authors 2026-12-06
("Yes, as recommended").

**Read first**: `.scaffolds/ui/design/components.md` C9; the root AGENTS.md (Tests: three lanes; `vitest.setup.ts`);
`vitest.config.ts`, `vitest.setup.ts`; `packages/ui/scripts/css.mjs` (the generated `_generated/*.module.css.ts`);
`components/command-menu/_test/a11y.test.tsx` ("says what a search found").

**Items**, each with a test that fails on its parent (a test of what already stands passes on the parent and is your
first commit; say which is which):

1. **C9 jsdom's "Could not parse CSS stylesheet"**: reproduce it first. A lane saw it this slice in the package's own
   unit run (`pnpm test:unit packages/ui`); find the run, the test file and the generated module whose rule jsdom's
   parser refuses (nesting, `@container`, `@layer`, a selector or property it cannot read). Fix at the cause where you
   can: the generator writes the rule so jsdom parses it, the same CSS in a browser (`styles:check` green; a test that
   the generated text parses with jsdom's own parser and a pin that the rule is unchanged for a browser). Where the rule
   must stay, the test setup filters that one message by its text and the rule's name, nothing wider. If no run shows
   the warning, report how you looked and close it as not reproduced, filtering nothing.
2. **The announcement test on fake timers**: "says what a search found" waits 0.8 s on real time; put it on fake
   timers (`vi.useFakeTimers`, advanced past the announcement's delay), its assertions unchanged, the file's run time
   before and after.

A generator change rewrites generated modules beside DOM's (`shell/`): commit the generator and its regenerated output
apart, so the orchestrator can regenerate at the merge.

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\* and Seq\*) and what
changes there, the app's tests on the real part; a file grown past 800 lines is a question in the report; headers on
new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal <david.sehnal@gmail.com>`
added after the existing authors).

**Where**: a worktree on `ui/carried` (`.claude/worktrees/ui-carried`). Touches the root `vitest.setup.ts` only if item 1 needs a filter, `packages/ui/scripts/css.mjs` and the generated modules it writes, `components/command-menu/_test/`. Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report), `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder `scratchpad/carried-lane/`, never another's. Write only in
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
