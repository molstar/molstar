# Lane CUT: what goes, and what is an app's

**Size**: normal. **Base**: the head the orchestrator gives, on the branch named there, in a worktree of its own.

**Goal**: the library holds no part without a use, a duplicate's worse half, or an app's brand, unit or word. The plan's Stage 2,
items 1 and 2, and "Decided against a report" (tabs and the React bridge stay).

**Read first**: `.scaffolds/ui/design/independent.md` ("No app inside"); `reports/ui-a` tables and "Words that move out",
`ui-b` tables, `ui-c` 0 and 0.2, `ui-d` 1.4.

**Items**, a commit each, code with its tests, stories, specs, exports, styles and labels:

1. **Removed**: grouped list (`components/list`: first check that the tree and the virtual list do all its work, and that
   nothing lazy imports it), `markdown/inline-html`, `forms/settings-view`, `shell/pane-map`, `placementItem`, `overItem`,
   `paneToggle`, status chips, the `PickPath` class (its type stays), `commands/index`, `workQueue`, `createWorkQueue`,
   `latest`, `createLatest`. Each is searched first in sources, stories, apps, examples, docs and dynamic imports.
2. **To Struct\***: `components/logo` marks and splash with their tokens, `stage/glass-empty-mark`, `layer-row`, `iso-level`, the
   `molstar` icon (registered by the app). `logo/theme-change` goes to `styles/`. `stage/placeholders` to `_stories/`.
3. **Neutral defaults**: the rail's icon, the canvas's kind, the histogram's units (the caller's; no σ), the command
   descriptor's words in comments ("sequences", "snapshots", "measurements"). Struct\* passes its own, and looks as before.
4. **One home**: `contributions` beside `contribution-list`; `card-width`, `pane-across`, `view-handle` with `handle-menu` merged
   into their users where that makes less code. Skip one that does not.

**Checks**: the touched tests, `check edit` for ui, struct and seq; Struct\*'s stories that show a moved part open.
**Rules**: the loop, Always; specs in the present tense. Moves by `git mv`.
**Report**, under 300 words: lines removed and moved, anything kept and why, what an app must now pass.
