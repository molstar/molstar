# Lane ADAPTER: the real plugin in the Storybook

**Model**: fast (one support module and a fixture set, named outputs). **Base**: `struct-viewer` (`git reset --hard
struct-viewer` first, then `git log --oneline -1` shows the head commit your launch names, or a later one; stop
otherwise). Branch `struct/adapter`. Beside you: TOOLS, EXTHOST.

**Why**: stage B, wave 6 ([plan](../plan.md)); the slicing plan's trade-off: "the mocks run on the real plugin"
([slicing.md](../../foundations/slicing.md)); [storybook.md](../../../design/storybook.md) (Headless twins, Fixtures).
MOCKS1 and MOCKS2 swap each mock onto it.

**Read first**: storybook.md; `packages/struct/storybook/src/_stories/support/fake-plugin.ts` (what the mocks read);
[composition.md](../../../design/composition.md) (Ports and options; Tests share one composition); the plugin's
`testStructPlugin()` (CORE's); [plugin-context.md](../../../design/plugin-context.md) (Ports: the DOM defaults are the
viewer's, slice-2).

**Items**, a commit at each:

1. **`support/real-plugin.ts`**: creates `@molstar/struct-plugin` in the browser with the default spec, a fixture asset
   manager over the repository's files, a DOM canvas attached, a clock on animation frames; the same surface the fake
   plugin gives the mocks. Proof: a story `Struct*/Viewer/Design/Real plugin` that loads 1CBS, and its headless twin.
2. **The fixture set**: 1CBS and the files the mocks show (from the repository), each read through the policy. Proof:
   the twin loads each.
3. **The gaps**: every fake-plugin member the real one lacks, listed (a drift note each, through your report). Proof:
   the list.
4. **The MolViewSpec stories on the real plugin** (the author, 2026-11-25: "recreate the example stories we already
   have in examples/mvs-stories/src/stories to render in struct viewer too as storybook entries"): one entry per story
   in `examples/mvs-stories/src/stories/index.ts` (kinase, TATA, MotM #1, animation, audio, MolQL), under
   `Struct*/Viewer/MolViewSpec stories/<name>`. Each builds its MVS data with that story's own `buildStory` (imported
   through the example's package or copied with its header, whichever the workspace rules allow; say which), loads it
   with `data.load-mvs` on the real plugin, and steps its snapshots with `snapshot.next`/`previous` (SESS's), the
   snapshot's markdown shown beside the canvas. A story that needs what is not built (animation, audio) renders what
   is, and lists the gap in the story's own description and in your report. Their structures come from the URLs the
   stories name (read through the policy, origin `host`): the one place the Storybook reaches the network; their headless
   twins are not run in tests. Proof: each entry loads and steps in the Storybook (light and dark), screenshots in the
   report.

**How**: never the network, except item 4's stories; no plugin code changed (a need is a drift note); the fake plugin stays until MOCKS2.

**Where**: a worktree on `struct/adapter`. Touches `packages/struct/storybook/src/_stories/support/` (new files only),
its fixtures. Hot files never touched (`package.json` dependencies in your report).

**Checks**: `pnpm test:unit packages/struct/storybook`; `npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`;
`pnpm format:check`.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused.

**Report** (under 400 words): commits; each item with its proof; checks; the gaps; what to look at (the story, light and
dark).
