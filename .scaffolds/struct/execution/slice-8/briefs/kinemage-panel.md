# Lane KINEMAGE-PANEL: Kinemage's panel in Struct*

**Model**: strong (a viewer part designed on Struct*'s places, the plugin part's commands under it). **Base**:
`struct-viewer` at `30d691662` or later (`git log --oneline -1` in your worktree shows it; stop otherwise). Branch
`struct/kinemage-panel`. Runs alone.

**Why**: the author (2026-12-02), after slice-8's close: "the kinemage extension is missing custom UI we had for it.
basically it rendered a custom tab in the UI which showed, allowed to navigate its frames, etc", with a screenshot of
the old viewer's panel: a **Kinemage** rail tab, pinnable; a **Next frame** action at its top; a tree per loaded
kinemage (`1crn.cif 3 groups · 5 masters · 4 views`) with **Views** (`4 saved`: Overview, Disulfide Cys3-Cys40, …; a
press goes to the view), **Frames** (`1crn · 1 of 2`, the frame's groups and subgroups with eyes: `1crn 3 subgroups`,
`CA trace` hidden), **Masters** (`5 of 5 on`: mainchain, sidechain, disulfides, Calphas, dots, each toggled), and
top-level groups (`SG dots`). Slice-7's REMOVE took the old viewer's part (`prism-panel.tsx`, `prism-panel-model.ts`,
`operations.ts`, their tests: `git show f272dc3e7^:packages/extensions/kinemage/src/<file>` reads them); Struct* kept
only the plugin part (`src/struct/plugin.ts`, `types.ts`), so nothing shows the panel now. v5's `src/ui.tsx` is the
older React control: read it for what v5 offered (v5 fidelity: every action reachable).

**Read first**: `AGENTS.md`; `packages/struct/AGENTS.md`; the viewer spec `packages/struct/viewer/_spec/README.md` ›
Composition, Places (rail tabs, a lazy part's stub, `StructViewerExtension`), Visual language, Scene's other rows; the
plugin spec `packages/struct/plugin/_spec/README.md` › Extensions, Commands, Reporting; Kinemage's `_spec/README.md`
and `src/README.md`; the removed files above; extensions with a viewer part to follow (`packages/extensions/anvil/
src/struct/viewer.ts` and its stub, `model-archive/src/struct/viewer.tsx`, `video-export/src/struct/viewer.ts` for a
rail tab if one has it; `apps/struct-viewer/src/compose.ts` for how parts are composed and lazily loaded); the shared
`@molstar/ui` patterns (Tree, rows' actions, `Pending`/busy, `RowMore`, Eye) and the memories in this brief's rules.

**Items**, a commit each where they separate:

1. **The plugin part's commands** for what the panel does, typed (`StructCommandTable`, probes in
   `packages/struct/plugin/src/_test/api-types.ts` if the extension's commands are probed there or in its own test),
   undoable where they change the scene (a master's or a group's visibility, the frame), reads where they read: list a
   kinemage's views, frames, masters and groups; go to a view (the camera, one step or a view effect as the plugin's
   camera commands are); next/previous/set frame; set a master on/off; set a group's/subgroup's visibility. Ported from
   `operations.ts` where it was sound, through Struct*'s features and models (never a local patch around them), its
   failures coded and said (Reporting).
2. **The viewer part**: a **Kinemage** rail tab, shown while a kinemage is loaded, lazy (a stub declared up front, its
   code a chunk, as the other extensions'), its view the panel as in the screenshot on the shared patterns (one Tree;
   rows' eyes and actions as Scene's; busy while a command runs; v5's and the old panel's every action reachable), its
   state from the plugin part's model (DOM-free, tested headless), keys as the other panels'. Composed in
   `apps/struct-viewer/src/compose.ts` like the other extensions' viewer parts.
3. **Storybook**: the extension's entry shows the panel live on its local fixture (the 1crn kinemage fixture the
   tests use), as the other extensions' entries do (`packages/struct/storybook`).
4. **Specs and changelog**: Kinemage's `_spec/` (the Struct* part: commands, the panel), the viewer spec's list of
   extensions' places if it lists them; a `.v6/changelogs/` entry (see its AGENTS.md).

**Where**: the worktree `.claude/worktrees/kinemage-panel` (made by the orchestrator; install it first:
`pnpm install --prefer-offline --frozen-lockfile`, then `npx tsc -b`). Touches `packages/extensions/kinemage`,
`apps/struct-viewer` (compose, budgets if the build grows: `budgets.json`), `packages/struct/storybook` (its entry).
Not: the engine (`packages/{core,io,model,graphics}`), `@molstar/plugin`, Struct*'s plugin or viewer packages: if one
needs a change, stop and report it. Headers per `AGENTS.md`. Never `git stash`, never `git reset`, never a shell `&`,
never push. Write only in your worktree and your own temporary space. Never touch the network (the app's own local
loads only).

**Look**: the panel in the app (the preview `struct-viewer` serves the main checkout; serve your worktree's build
from its own port through a `.claude/launch.json` entry in your worktree, never committed) and in Storybook: views
go, frames step, masters and groups toggle, light and dark; one tab, closed after. Screenshots stay uncommitted.

**Checks**: `npx tsc -b`, `pnpm lint`, `pnpm format:check`, `pnpm check:workspace`; the quick lane for
`packages/extensions/kinemage`, `packages/struct`, `apps/struct-viewer` (`--exclude '**/*particle*/**' --exclude
'**/*particle*'`); the medium lane for the same; `node .scaffolds/struct/execution/merge-checks.mjs --base
struct-viewer` once at the end (run from the main checkout's scripts against your worktree as earlier lanes did, or
from your worktree).

**Commit as you go** (`kinemage-panel: …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`).
**Stop when** the checks are green and the look is done, or the same check failed twice after a fix, or a step is
refused by the permission system (report it; don't work around it), or an item needs a change outside the files
above.

**Report** (under 400 words): commits; the commands added; the panel's rows and actions against the screenshot and
v5's `ui.tsx` (anything not reachable, why); the look (what was seen); each check's exit code; budgets raised; any rule
broken.
