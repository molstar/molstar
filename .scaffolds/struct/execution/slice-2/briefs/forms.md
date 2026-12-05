# Lane FORMS: every params-form row

**Model**: fast (a closed list of rows in one component, each with its test). **Base**: `struct-viewer` (`git reset
--hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/forms`. Beside you: PUBLIC and CMDS (both in `packages/struct/plugin`; disjoint files).

**Why**: slice-2, stage A, wave 1 ([plan](../plan.md), Gate 0's Re-plan line, 2026-11-26). The slicing plan's FORMS
row ([slicing.md](../../foundations/slicing.md), slice-2): one owner for `params-form.tsx`; packages.md's params-form
rows marked "slice-2 (FORMS)".

**Read first**: `.scaffolds/struct/design/packages.md` (the additions table's params-form rows; "The params form: one
control per parameter type"); visual-language.md (B3, B9, the narrow form); edge-cases.md EC-38, EC-248, EC-249, EC-251;
ui's `packages/ui/src/components/params/` and its `_test/`, `_stories/`; ui's forms model (`ParamsFormModel`, by
`grep`); the mocks that show the rows (`packages/struct/storybook/src/_stories/mocks/{Scene,Settings,StateTree,Export,
Volume,Commands}/`).

**Items**, a commit at each:

0. **Split `params-form.tsx` first** (1,498 lines, at the 1,500 failure line): by control kind into modules beside it,
   no behaviour change. Proof: the existing tests green, each file under 800 lines.
1. **The editor registry** (type, format, provider), read by every form; a registered editor replaces the default
   control. Proof: a test registering one by each key.
2. **A row for a param no editor claims** ("Open where it lives", EC-248). Proof: a test.
3. **"N changed" and `Expandable` `meta`** (visual-language B3). Proof: a test.
4. **A per-row changed mark and Use default** (F-LOOK-2). Proof: a test that Use default restores the default and
   clears the mark.
5. **Disabled, a whole form or a field, with its reason** (the reason readable by assistive tech). Proof: a test.
6. **Paging past two levels** (EC-251). Proof: a test that a third level opens as a page with a way back.
7. **A select's choices with their own `when`** (applies to some, absent for none). Proof: a test of both cases.
8. **A styled number field with its unit outside the form**. Proof: a test and a story.

**How**:
- **headless first**: state in the model (`ParamsFormModel`), the view optional; model tests in Node, view tests with
  `// @vitest-environment jsdom`.
- **minimal code**: reuse ui's components (`Expandable`, `Segmented`, `Caption`) and core's helpers; a file past 800
  lines is a question, past 1500 a failure.
- **its performance representative**: a representation's full form (about 60 params at three levels) renders, and an
  edit re-renders the changed field only (a quick test counting renders).
- **a story per row** in the params form's `_stories/`.

**Where**: a worktree on `struct/forms`. Touches `packages/ui/src/components/params/` (and ui's forms model where a row
needs it), their `_test/` and `_stories/`. Out of scope: `packages/struct/**`, other ui components. Headers: the
repository's rule (`@author` of the git user, year range to 2026). Hot files never staged: the lockfile, manifests,
configs, the work folder, `.v6/`. Never `git stash`. Write only in your worktree and your own temporary space. Never
touch the network.

**Checks**, each its own command from your worktree's root, green only on exit 0 with a non-zero test count; every
test run filtered and always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/ui <excludes>`; `npx tsc -b`; `pnpm lint`; `pnpm format:check`;
`node packages/ui/_measure/sizes.mjs` (read the rows). Already red at the base: name it, don't fix it.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under 500 words): commits; each item with its proof; each check with its exit code and test count; the
file sizes after the split; assertions deleted, skipped or weakened, and every changed expectation with why; drift,
gaps and followups; the changelog text; what to look at.
