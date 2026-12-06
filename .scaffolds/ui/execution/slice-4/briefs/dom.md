# Lane DOM: a kept part; a changed view's mark

**Model**: strong. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/dom`. Beside you: CARRIED (`ui/carried`: the test setup, `vitest.setup.ts`, `command-menu/_test/`); you never edit their files.

**Why**: slice-4's plan (`.scaffolds/ui/execution/slice-4/plan.md`), Gate 0 and GATE 1 agreed by the authors 2026-12-06
("Yes, as recommended").

**Read first**: `.scaffolds/ui/design/components.md` C10, C13 (Decision, Defaults, Edge cases, In the specs); the dom
spec § 1 (scopes) and `activity` (§ 5, `dom/control-flow.ts`); every `KeptFrame` (`shell/band-view.tsx`,
`windows-view.tsx`, `layer-hosts.tsx`, `dock-tree.tsx`, `region-view.tsx`, `compact-view.tsx`) and the shell spec on it;
the shell spec § 3.2 (the rail), `shell/rail-view.tsx`, the tabs (`dock-tree.tsx`, `region-view.tsx`), `ShellModel`.

**Items**, each with a test that fails on its parent (a test of what already stands passes on the parent and is your
first commit; say which is which):

1. **C10 `Kept({ when, children })`** in `dom/`: built the first time `when` holds, then shown and hidden
   (`display: contents` / `none`) and paused while hidden (`activity`), never rebuilt; a `when` turning false mid-build
   finishes, then hides. Pin `KeptFrame`'s behaviour first (built once, its state kept across hide and show, paused while
   hidden, the focus when it hides: dom § 7), then move every `KeptFrame` onto `Kept`, behaviour unchanged, `KeptFrame`
   removed or a thin alias (say which). The dom spec § 1 says it.
2. **C13 `ShellModel.markChanged(ref)`**: a 6 px accent dot at the top right of the view's rail button and its tab while
   something changed in it out of sight; cleared when the view shows; a view already showing is never marked; the
   mark said to a screen reader (the button's and tab's name or description). A story; the shell spec § 3.2 says it.
   Adopter: none this slice (Gate 0 question 3).

**How**: no app word in `packages/ui` (no Struct\* or Seq\* concept, kind, default or word: the test of a name is a
third app with another domain); a look correction takes the narrowest token; every class defined (styles § 9); a part
that removes the focused element says where the focus goes and its test reads `document.activeElement` after a keyboard
press (dom § 7); a change to what an app draws lists every composition site (a search, in Struct\* and Seq\*) and what
changes there, the app's tests on the real part; a file grown past 800 lines is a question in the report; headers on
new and modified files (the Mol\* header, the year range ending 2026, `@author David Sehnal <david.sehnal@gmail.com>`
added after the existing authors).

**Where**: a worktree on `ui/dom` (`.claude/worktrees/ui-dom`). Touches `packages/ui/src/dom/` (a new `Kept`), `shell/` (the `KeptFrame` sites, the rail, the tabs, `ShellModel`). Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report), `scripts/workspace/inventory.json`,
`.v6/changelogs/`, `.scaffolds/ui/`. Your own temporary folder `scratchpad/dom-lane/`, never another's. Write only in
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
