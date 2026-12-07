# Lane EXT-EYES: the extensions' tests press the Scene eyes by their names

**Model**: fast. **Base**: `ui/scaffold` at the orchestrator's head (`git reset --hard ui/scaffold` first). Branch
`ui/ext-eyes`.

**Why**: FIXES-2-STRUCT (merge `27aa1efcf`) named the Scene eyes as toggles ("Show X", "Hide X", `aria-pressed`); the
anvil and assembly-symmetry extensions' viewer tests still press "Show or hide Membrane" and "Show or hide Assembly
symmetry", so four tests fail on `ui/scaffold` (they passed at `04479a147`). The merge checks did not run
`packages/extensions`; they do now.

**Items**: the four failing tests in `packages/extensions/anvil/src/_test/struct-viewer.test.tsx` and
`packages/extensions/assembly-symmetry/src/_test/struct-viewer.test.tsx` press the eyes by their current names and
read their state as the eye says it (the name and `aria-pressed`); no behaviour change in any package. Search every
other package's tests (`packages/extensions`, `apps`, `packages/struct/storybook`) for the old name and fix the same.

**How, where, checks**: as `briefs/fixes-2-struct.md` (headers, no scaffold citations, worktree only, hot files never
staged, no network, no server, no `git stash`); checks: `pnpm test:unit packages/extensions packages/struct`,
`npx tsc -b`, `pnpm lint`, `pnpm format:check`. Commit `Struct*: the extensions' tests press the Scene eyes by their
names`, trailer `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

**Report** (under 200 words): the commit, the tests changed, the checks' exit codes and counts.
