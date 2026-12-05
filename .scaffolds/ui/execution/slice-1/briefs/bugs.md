# Lane BUGS: the three bugs the mocks found on `master`

**Model**: fast (three reproduced bugs, each a test). **Base**: `ui/scaffold` at the orchestrator's head (`git reset
--hard ui/scaffold` first; `git log --oneline -1` shows SPLIT's merge or later; stop otherwise). Branch `ui/bugs`.
Nothing beside you.

**Why**: slice-1, Stage 1. The docking mock found three bugs in the built shell while it was played at gate 0b; the
gate recorded them for slice-1 "whatever the gate decides". The mocks worked around them; the built shell must not.

**Read first**: `packages/ui/src/shell/_spec/README.md` §2 (the model, its invariants), §2.1 (the region: sizes and
their clamp), §3.2 (the rail), §3.3 (docked groups); the shell's file table there (SPLIT moved the model's parts:
`region-sizes.ts`, `region-sizing.ts`, `view-placement.ts`, `layout-ops.ts`, `layout-normalize.ts`). The mock's
workarounds as a description of each bug: `packages/ui/src/_stories/design/mocks/docking/docking.ts` (search "bug",
"Unfolded first", and its side-by-side layout's explicit sizes).

**Items**, a commit at each; each test shown failing on the parent before the fix (say how in the report):

1. **The region's panes are clamped on `split` and `move`**: two region panes at their default size left the content
   0 px tall in a 440 px main area; the clamp (`clampRegion`) runs only on `resize` and `setArea`. Every layout write
   that adds or moves a pane in the region clamps it, so the content keeps at least its minimum (§2.1). Proof: a test
   in `shell/_test/region.test.ts` (a 440 px main area, two `split`s to the bottom and one `move` into the region:
   the content at least its minimum, each pane at least its own).
2. **A folded group of one view is never lost**: a group docked left of the main area vanishes when its open tab is
   pressed (it folds with no strip to fold to) and nothing brings it back; so does any folded group of one view that is
   not the rail's. Until FOLDS draws the edge fold (shell D2), a group that has nowhere to fold to does not fold: the
   press on its open tab does nothing, `collapse` on it is refused (the model's write unchanged), and a stored layout
   that holds one such group folded is restored unfolded. Proof: tests in `shell/_test/shell-model.test.ts` (the model)
   and `shell/_test/shell-view.test.tsx` (the press: the group's body still shows).
3. **A view moved into a folded group after a `restore` shows its body**: `restore` a layout with a view in the region
   and the right group folded, then `move` that view into the right group (it unfolds): the frame has its title and no
   rows. Without the `restore` first, the body shows. Find why (a kept body not re-attached, a pane forgotten by
   `#forgetPane`, a fold read from the restored value), fix the cause. Proof: a test in
   `shell/_test/shell-view.test.tsx` (restore, move, the body's content in the DOM).
4. **The spec**: §2.1 says the clamp runs on every write that changes the region; §3.3 says a group with nowhere to
   fold to does not fold (until the edge fold). Proof: the sections' diff.

**How**:
- **the cause, not the symptom**: each fix where the model or view goes wrong; no special case keyed on the test's
  layout.
- **Struct\*** composes the shell: its tests green; a change in its layout sweep is a finding to report, not to
  re-baseline.
- **files**: `shell-model.ts` is at 795 lines: a fix that adds to it goes into the module that owns the concern.
- **headers** on every modified file: the year range to 2026, `@author David Sehnal <david.sehnal@gmail.com>` if not
  there.
- **tests extend** the files named; no new test file unless a concern has none.

**Where**: a worktree on `ui/bugs` (`.claude/worktrees/ui-bugs`). Touches `packages/ui/src/shell/` and its tests and
`_spec`. Out of scope: the mocks, Struct\*'s code (report if it needs a change), CSS. Hot files never staged:
`pnpm-lock.yaml`, `packages/ui/package.json`, `scripts/workspace/inventory.json`, `.v6/changelogs/`,
`.scaffolds/ui/`. Write only in your worktree and your own temporary space. Never touch the network.

**Checks**, from the worktree's root, each its own command, green only on exit 0 with a non-zero test count:

```sh
pnpm test:unit packages/ui packages/struct apps/struct-viewer packages/seq
pnpm test:medium
npx tsc -b
pnpm lint
pnpm format:check
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/ui
```

**Commit as you go**: each item committed before the next (`git commit -- <paths>`), messages `@molstar/ui shell: …`
ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 400 words): commits; each item with its proof and how its test failed on the parent; the cause of
bug 3; each check with its exit code and test count; what you left out; the changelog text (one line a bug).
