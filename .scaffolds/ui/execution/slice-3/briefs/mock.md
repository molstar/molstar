# Lane MOCK: the selection mock's twins checked, then the mock deleted

**Model**: fast. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first; `git log
--oneline -1` shows this brief's commit or later; stop otherwise). Branch `ui/mock`. Nothing runs beside you in
`packages/ui`.

**Why**: the mocks are references until the built parts play every case they had (the loop's rule); MENUS, LISTS and
BAR are merged, so each case of `packages/ui/src/_stories/design/mocks/selection/_test/` should now have a built
equivalent.

**Items**, a commit at each:

1. **The twin table**: for every `it(...)` in `mocks/selection/_test/selection.test.ts` and `find.test.ts` (27 cases),
   the built test that holds the same behaviour (file and test name), found by reading `packages/ui/src/selection/
   _test/`, `components/tree/_test/`, `components/virtual-list/_test/`, `components/select/_test/`,
   `components/context-menu/_test/`, `components/command-menu/_test/`, `status/_test/`, `components/breadcrumb/_test/`.
   A case with no equivalent: write it against the built parts in the owning folder's `_test/` (a story's bench if one
   exists there). Two cases are the app's by the design and need no twin: the canvas's own grammar (Shift adds, Mod
   toggles, ranges rejected on a canvas: menus and selection, Rejected alternatives) is a stand-in's; say so in the
   table rather than port it. Proof: the table in your report; each new test shown failing when its behaviour is
   broken (break it, run, revert).
2. **The mock deleted**: `mocks/selection/` removed, and nothing else imports it (`grep -rn "mocks/selection"
   packages`); if `mocks/` is then empty except `keys/` (already gone) remove the folder; the Storybook entry still
   builds (`pnpm -C storybook build` if quick, else the stories' import check through `npx tsc -b`). Proof: the diff,
   the checks.

**How**: no app word in `packages/ui`; headers on new and modified files (year range 2026, `@author David Sehnal
<david.sehnal@gmail.com>`).

**Where**: a worktree on `ui/mock` (`.claude/worktrees/ui-mock`). Hot files never staged: `pnpm-lock.yaml`, every
`package.json`, `scripts/workspace/inventory.json`, `.v6/changelogs/`, `.scaffolds/ui/`. Use your own temporary folder
under the scratchpad (`scratchpad/mock-lane/`), never another lane's. Never touch the network. Never use `git stash`.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
npx tsc -b
pnpm lint
pnpm format:check
node scripts/workspace/check.mjs
```

**Commit as you go** (`git commit -- <paths>`), messages `@molstar/ui: …`, ending with `Co-Authored-By: Claude Opus 5.5
<noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 400 words): commits; the twin table (27 rows: case → built test, or "written: <file>", or "the
app's"); each check with its exit code and test count.
