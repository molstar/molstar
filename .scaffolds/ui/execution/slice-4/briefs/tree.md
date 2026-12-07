# Lane TREE: a row's focus in one frame; the cascading eye; the browser tier

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/tree`. Beside you: PLAYBACK (`ui/playback`: `components/playback/` only) and FORMS (`ui/forms`: `components/params/`, `components/segmented/`); you never edit their folders.

**Why**: slice-4's plan (`.scaffolds/ui/execution/slice-4/plan.md`), Gate 0 and GATE 1 agreed by the authors 2026-12-06
("Yes, as recommended").

**Read first**: `.scaffolds/ui/design/components.md` C5, C11 (Decision, Defaults, In the specs); `components/tree/`
(`tree.tsx` is 820 lines), its spec; the dom spec § 3 (the frame lane) and § 8; `dom/frame.ts`; the tooltip's keyboard
show (`components/tooltip/`); the shell's pane focus and raise; `smoke/video/run.mjs` (how the repository drives
Playwright).

**Items**, each with a test that fails on its parent (a test of what already stands passes on the parent and is your
first commit; say which is which):

1. **C11 `cascadeShown(rows, shown, keyOf, childrenOf)`** in a module of its own in `components/tree/`: a parent's
   eye reads "hidden" when any descendant is hidden; a press shows all when any is hidden, else hides all, in one call
   to the app. Exported beside the tree; a story; tests for a deep tree, a leaf, an empty parent.
2. **`tree.tsx` under 800 lines** before item 3: move a cohesive part (the row view or the keys) to its own module,
   behaviour unchanged (the tree's tests green, no test edited).
3. **C5 a row's focus in one frame write**: profile first (say what writes a focus makes today and in how many frames:
   the pane's focus and raise, the tooltip's keyboard show, `aria-activedescendant`, the lit row); batch them into the
   frame lane (dom § 3) so a row's focus is one write; a quick test counting the frame's writes (a stub
   `DomHost.requestAnimationFrame`) that fails on the parent.
4. **The browser tier** (`pnpm -C packages/ui test:browser`, by hand, never in CI, never in a lane of `vitest.config.ts`):
   `tree-focus.browser.ts` builds a fixture page with Vite's build API into your scratchpad and loads it from `file://`
   in Playwright's installed Chromium (never download a browser; if none is installed, stop and report). Cases: a row's
   focus to the frame drawn at most a plain button's plus 4 ms (the median of 20); one cut-text case (a cut row shows
   its whole text on hover, an uncut one does not); one sticky-head case (a `GroupedList` head stays at the top while its
   group scrolls). Its script is a `package.json` entry: name it in the report, don't stage it.

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\* and Seq\*) and what
changes there, the app's tests on the real part; a file grown past 800 lines is a question in the report; headers on
new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal <david.sehnal@gmail.com>`
added after the existing authors).

**Where**: a worktree on `ui/tree` (`.claude/worktrees/ui-tree`). Touches `packages/ui/src/components/tree/`, `dom/` only where the frame lane needs it (say what and why), a new browser test and its config in `packages/ui`. Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report), `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder `scratchpad/tree-lane/`, never another's. Write only in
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
pnpm -C packages/ui test:browser   # run once by hand through the script you name; report its numbers
```

**Commit as you go**: one commit an item (`git commit -- <paths>`), messages `@molstar/ui: …`, the trailer
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` in its own paragraph at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 450 words): commits; each item with its proof and how its test failed on the parent (or that
it pins what stands); each check with its exit code and test count; every size and perf row; every composition site of a
changed part and what changes there; export entries needed; the changelog text.
