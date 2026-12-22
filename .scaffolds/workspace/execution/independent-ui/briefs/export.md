# Lane EXPORT: picture and video export as parts

**Size**: normal; the first cut if the work grows too large. **Base**: the head the orchestrator gives (FIELDS merged), on
`upstream/export`, in a worktree of its own.

**Goal**: any app sizes, crops and encodes a picture or a video without Struct\* or the plugin's UI.

**Read first**: `reports/ui-c` section 2 "Picture export" and decision 7; `plan.md` item 16; Struct\*'s export view;
`packages/extensions/video-export`.

**Items**, a commit each, red test first:

1. **A module without DOM**: named sizes, print size kept in mm, dots an inch, the largest and smallest side, formats and what each
   can hold; the smallest side is the caller's.
2. **The crop** as a component: a rectangle over any picture, by mouse, touch and keyboard.
3. **Struct\*** uses both; a saved export setting still opens. What it calls the canvas's own size stays its word.
4. **The video encoder** (`backend`, `encoder`, `backends/`) importable without the package's UI and engine peers: an entry of its
   own that imports none of them; the peers optional where the package's rules allow, else said. No API of v5 breaks.

**Files**: `packages/ui/core/src/components/`, Struct\*'s export view, `packages/extensions/video-export`. Not: `packages/graphics`.
**Checks**: touched tests; `check edit` for ui and struct; `pnpm check:workspace`, `version:check`; a picture and a short video made in
the app by script and opened. **Rules**: the loop, Always.
**Report**, under 300 words: the entries and what each brings along, what a user sees differently, the changelog text.
