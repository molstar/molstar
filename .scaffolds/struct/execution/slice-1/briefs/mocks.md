# Lanes MOCKS1, MOCKS2: the mocks on the real plugin

**Model**: fast (a swap per mock, no behavior designed). **Base**: `struct-viewer` (`git reset --hard struct-viewer`
first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop otherwise). Branches
`struct/mocks1`, `struct/mocks2`. Beside each other and EXAMPLES (disjoint folders).

**Why**: stage C ([plan](../plan.md)); GATE 3: the author plays every mock on the real plugin
([slicing.md](../../foundations/slicing.md), Mocks; [storybook.md](../../../design/storybook.md)).

**Read first**: storybook.md; ADAPTER's `support/real-plugin.ts` and its gaps (drift notes); each mock you swap and the
design its page names; [views.md](../../../design/views.md) for what each mock shows.

**Split**: MOCKS1 takes `_stories/mocks/` `Commands`, `Export`, `Help`, `History`, `Home`, `Particles`, `Presets`,
`Scene` and `_stories/extensions/model-archive`; MOCKS2 `Selection`, `Sequence`, `Settings`, `Shell`, `Snapshots`,
`StagePane`, `StateTree`, `Volume` and `_stories/extensions/command-language`, then deletes `support/fake-plugin.ts`
and every import of it.

**Items**, a commit at each:

1. **Each mock swapped**: its fake plugin replaced by the real one, the mock's data from the fixture set, every gesture
   it showed still shown. Proof: per mock, its story renders and its twin passes.
2. **A mock needing what the API lacks**: a drift note in your report, the mock left on the fake plugin; never a
   reach-around into the engine.
3. (MOCKS2) **`fake-plugin.ts` deleted** once no mock imports it. Proof: `grep` finds no import.

**How**: no plugin code changed; no mock redesigned (the mocks are slice-2's to retire); light and dark.

**Where**: a worktree on your branch. Touches your half of `_stories/mocks/` and `_stories/extensions/`; MOCKS2 also
`support/fake-plugin.ts`. Hot files never touched. Never touch the network.

**Checks**: `pnpm test:unit packages/struct/storybook`; `npx tsc -p packages/struct/storybook/tsconfig.json`;
`pnpm lint`; `pnpm format:check`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 400 words): commits; each mock with its proof or its drift note; checks; what to look at (each story,
light and dark, its gestures).
