# Lane LAZY-DRAG: the drag loaded on its first use, the shell view's size measured

**Model**: fast (a code split with a size case). **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard
ui/scaffold` first; `git log --oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/lazy-drag`.
Nothing beside you.

**Why**: slice-1's measurement: the shell view grew from 190.9 to 251.0 kB minified (55.5 to 75.8 kB gzipped) against a
+8 kB budget; about 29 kB is the drag (`dock-targets.ts`, `dock-read.ts`, `dock-overlay.ts`, `dock-drag.tsx`'s drag,
`dock-folds.ts`, `dock-geometry.ts`, `dock.module.css`). The authors: "Lazy-load the drag (Recommended)".

**Read first**: `packages/ui/src/shell/_spec/README.md` §3.10 (the drag), §4 (Move to reads the targets);
`packages/ui/_measure/sizes.mjs` (the package's size cases); `packages/seq/_measure/sizes.mjs` for a split build's
"loaded first" count; `.scaffolds/ui/design/docking.md` L4.

**Items**, a commit at each:

1. **The split**: the shell's view keeps only what a press needs before the slop (the pointer listener, the slop and
   long-press timing, the locked and fixed checks, the swallowed click and contextmenu); the targets, the overlay, its
   CSS, the hover folds and the geometry load by `import()` on the first press that may become a drag (start loading
   at pointerdown on a drag source, so it is there by the time the slop is passed), and on Move to's first open.
   Nothing a person sees changes: a drag that passes the slop before the module arrives waits for it (no lost
   pointer moves: buffer the last position), and Escape still cancels. Proof: the drag's and Move to's tests green
   unchanged (await the module where a test needs it, with a helper); a test that the first press loads it once.
2. **The size case**: `packages/ui/_measure/sizes.mjs` gains a "shell view" case (entry `_measure/shell-view.ts`
   re-exporting `ShellView`), counted as the split build's chunks loaded first (as Seq\*'s), with its bound: what it
   measures after item 1 plus about 10 % room. Proof: `pnpm -C packages/ui size` output (the new row, under its bound),
   and the drag's chunk size listed.
3. **The perf tier**: `pnpm -C packages/ui test:perf` still 0 B warm for both drag frames (warm means after the module
   loaded). Proof: its output.
4. **The spec**: §3.10 says the drag's parts load on the first press or Move to; the shell's file table. Proof: the
   diff.

**How**: no app word; `shell-view.tsx` and `shell-model.ts` under 800; headers on new and modified files (year range
2026, `@author David Sehnal <david.sehnal@gmail.com>`); Struct\*'s and the apps' builds keep working (the dynamic
import resolved by their bundlers: run `pnpm -C apps/struct-viewer build` once, or the build script it has, and say).

**Where**: a worktree on `ui/lazy-drag` (`.claude/worktrees/ui-lazy-drag`). Touches `packages/ui/src/shell/` (the dock
modules, the mount), `packages/ui/_measure/`, tests, `_spec`. Hot files never staged: `pnpm-lock.yaml`, every
`package.json`, `scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Write only in your worktree and
your own temporary space. Never touch the network. Never use `git stash`.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start; the workspace's export check (`node scripts/workspace/check.mjs`, its export lines) for
any file you add, the entries named in your report:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
pnpm -C packages/ui test:perf
pnpm -C packages/ui size
```

**Commit as you go**: each item committed before the next (`git commit -- <paths>`), messages `@molstar/ui shell: …`,
ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 300 words): commits; each item with its proof; the shell view's size before and after (loaded first,
minified and gzipped) and the drag chunk's; each check with its exit code and test count; export entries needed.
