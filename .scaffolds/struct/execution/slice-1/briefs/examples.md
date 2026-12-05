# Lane EXAMPLES: the code mocks' examples against the package

**Model**: fast (an import swap and deletions, named outputs). **Base**: `struct-viewer` (`git reset --hard
struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/examples`. Beside you: MOCKS1, MOCKS2.

**Why**: stage C ([plan](../plan.md)); the slicing plan's gate: "the code mocks' examples compile against
`@molstar/struct-plugin`" ([slicing.md](../../foundations/slicing.md), slice-1 Gate; [storybook.md](../../../design/storybook.md)).

**Read first**: `packages/struct/storybook/src/_stories/design/code/{api,examples}`; the plugin's exports; the Design
page `code.mdx`.

**Items**, a commit at each:

1. **`code/examples/` import `@molstar/struct-plugin`** instead of `../api` for what the package exports. Proof:
   `npx tsc -p packages/struct/storybook/tsconfig.json` green.
2. **The `api/` types the package exports deleted**; the viewer's (`viewer.ts`, places) kept for slice-2. Proof: the
   list of deleted and kept files.
3. **The probes kept**: every `@ts-expect-error` still fails as written against the package. Proof: the type check.
4. **A disagreement** between an example and the package: a drift note in your report, never an edit to the package.

**How**: no plugin code changed; the Design page follows in the same commit.

**Where**: a worktree on `struct/examples`. Touches `_stories/design/code/` and `code.mdx`. Hot files never touched
(the storybook's dependency on `@molstar/struct-plugin` in your report).

**Checks**: `npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 300 words): commits; each item with its proof; checks; drift.
