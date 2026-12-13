# Lane CARRIED: a band dragged by its title; a guide over the stage's tool button

**Model**: fast. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/carried`. Beside you: STRUCT
(`ui/struct`: `packages/struct/`, the zenodo extension); you never edit those. You own `packages/ui/src/shell/` and
`stage/` for these two items only.

**Why**: two items carried from earlier slices (slice-2's GATE 2: "a band dragged by its title" carried here, with the
drag's other sources; slice-1's novice pass: a docking guide drawn over the stage's tool button at 800 px).

**Read first**: `.scaffolds/ui/design/docking.md` (the drag's sources, the band's target, the guides' placement);
`.scaffolds/ui/design/shell.md` D10 (a band's little chrome: only the fold, ⋯ with rows; no title row);
`packages/ui/src/shell/_spec/README.md` (the drag, bands); code: `shell/band-view.tsx`, `shell/dock-drag.tsx`,
`shell/dock-source.ts`, the guides' layout (`grep -rn "guide" packages/ui/src/shell/*.ts | head`), `stage/` (the tool
button's corner).

**Items**, a commit at each; each new test shown failing on its parent:

1. **A band's view dragged as any view**: a band has no title row (D10), so the drag starts where a band's view shows
   its handle: its tab or header if it has one, else a press-and-drag on the band's end beside the fold (the fold
   button itself still folds on a click; a drag past `DragSlopPx` from the end moves the view). The drag offers the
   same targets as a view's (beside, a window, another edge's band); Escape cancels it. If the design gives no handle a
   band can hold without breaking D10's little chrome, stop and report the options instead of choosing. Proof: jsdom
   tests (a band's view moved to a window and to another edge; a click on the fold still folds).
2. **A guide over the stage's tool button at 800 px**: reproduce first (a story at 800 px, a drag over the stage: the
   compass's guide drawn on the tool button); then the guides keep clear of the stage's chrome (a guide offset off the
   slot's box, or the slot's box an exclusion the guides read), as the docking design's placement says. Proof: a test
   of the guide's box against the tool button's at 800 px, failing on the parent.
3. **The spec**: the shell's drag sources and the guides' placement. Proof: the diff.

**How**: no app word in `packages/ui`; labels through `ShellLabels`; headers on new and modified files (year range
2026, `@author David Sehnal <david.sehnal@gmail.com>`). `pnpm -C packages/ui test:perf` must keep the drag frame 0 B.

**Where**: a worktree on `ui/carried` (`.claude/worktrees/ui-carried`). Touches `packages/ui/src/shell/`, `stage/`, their tests, stories and specs. Hot files never staged:
`pnpm-lock.yaml`, every `package.json` (name the export entries you need in the report), `scripts/workspace/
inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Use your own temporary folder under the scratchpad
(`scratchpad/carried-lane/`), never another lane's. Write only in your worktree. Never touch the network. Never use `git
stash`. Never merge another branch into yours.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start; every size or perf row past its baseline named in the report:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
node scripts/workspace/check.mjs
pnpm -C packages/ui test:perf
pnpm -C packages/ui size
```

**Commit as you go**: each item committed before the next (`git commit -- <paths>`), messages `@molstar/ui shell: …`, ending with
`Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 350 words): commits; each item with its proof and how its test failed on the parent; each check
with its exit code and test count; every size and perf row with its number; export entries needed; the changelog text.
