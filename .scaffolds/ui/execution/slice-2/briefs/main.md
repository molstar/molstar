# Lane MAIN: the main area beside or under the parts, the free rectangle

**Model**: strong (the model's geometry and the view's box). **Base**: `ui/scaffold` at the orchestrator's head (`git
reset --hard ui/scaffold` first; `git log --oneline -1` shows this brief's commit or later; stop otherwise). Branch
`ui/main`. Beside you: KEEPER (`ui/keeper`: new modules `keep.ts`, `contributions.ts`, `lazyView`, a group's history,
`ShellSection.count`); you never edit those, it never edits the free rectangle's code.

**Why**: slice-2's first lane. An app whose content is a scene keeps its size while parts open over it; an app whose
content is framed sits beside them. Both read where the content is free to draw (shell D1).

**Read first**: `.scaffolds/ui/design/shell.md` D1 (all), Defaults (`docking`, Free rectangle), Configuration
(`docking`, `focusOnPress`), Tensions; `packages/ui/src/shell/_spec/README.md` §2, §2.1, §3.3 (`MinMainSize`, sizes);
`packages/ui/src/stage/_spec/README.md` §2 (the canvas box, its ink); the code: `shell-model.ts` (at 797 lines),
`region-sizes.ts`, `region-sizing.ts`, `folds.ts`, `shell-view.tsx`, `dock-tree.tsx`. The mock as the behaviour to match
(never imported): `packages/ui/src/_stories/design/mocks/shell/docking.tsx` and its twin `_test/docking.test.tsx`.

**Items**, a commit at each; each new test shown failing on its parent:

1. **The free rectangle in the model**: `ShellOptions.docking` (`beside` default | `over`); `ShellModel.free:
   ReadonlyState<Rect>`, `freeInsets: ReadonlyState<Insets>`, `contentRect: ReadonlyState<Rect>` (equal to `free`
   until PLACEMENTS shares it), computed from the main area's size (`setArea`, add it if there is none: the view writes
   it on resize) and the layout's sizes and folds, never measured. `beside`: the whole main area, insets 0. `over`: the
   main area less the open columns and the open bottom group (folded parts take nothing; the rail as the right column's
   fold). Before `setArea`, the unmeasured area. It changes once per layout write that moves an edge, and keeps the same
   object otherwise (an unrelated write, a drag frame). In a module of its own (`free-rect.ts` or as fits), the model one
   delegation. Proof: headless tests (each fold, each column, sizes, `beside` vs `over`, a write that moves no edge
   leaves it identical).
2. **`over` drawn**: the main area fills the shell's box and never changes size; docked groups are opaque surfaces over
   its margins, the rail and windows over them as now; the ground (the stage's background colour) paints the shell's box
   under the parts; the layout box takes no pointer except its parts. `beside` unchanged (Struct\*'s look tests green
   with no diff). Proof: jsdom tests of the boxes and `pointer-events`; a `Docking` story under the shell's `_stories/`
   with the same layout `beside` and `over`, a part folded and unfolded, the free rectangle outlined.
3. **The press focuses the main area** (`ShellOptions.focusOnPress`, on in `over`, off in `beside`): a press the main
   area's content does not take moves focus to its focusable group without scrolling. Proof: a test with the browser's
   event order.
4. **A perf case**: a `*.quick.ts` beside `dock-drag.quick.ts`: a drag frame over a shell in `over` reads `free` and
   allocates 0 B warm, `free` unchanged. Proof: `pnpm -C packages/ui test:perf` output.
5. **The spec**: shell §2.1 (D1: `docking`, the free rectangle, `focusOnPress`, the ground, the pointer), §2's options
   table, §6 labels if any. Proof: the diff.

**How**: no app word in `packages/ui`; `shell-model.ts` and `shell-view.tsx` under 800 (new code in modules of their
own); headers on new and modified files (year range 2026, `@author David Sehnal <david.sehnal@gmail.com>`); Struct\*
stays `beside` and unchanged.

**Where**: a worktree on `ui/main` (`.claude/worktrees/ui-main`). Touches `packages/ui/src/shell/` (the model's
geometry, the view's box, stories, tests, `_spec`). Hot files never staged: `pnpm-lock.yaml`, every `package.json`,
`scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Write only in your worktree and your own
temporary space. Never touch the network. Never use `git stash`.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count; `npx tsc
-b --force` once at the start; the workspace's export check (`node scripts/workspace/check.mjs`) for any `.tsx` you
add, the entries named in your report:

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

**Report** (under 400 words): commits; each item with its proof and how its test failed on the parent; the API added;
each check with its exit code and test count; the shell view's size; export entries needed; the changelog text.
