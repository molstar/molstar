# Lane SNAPSHOTS: the snapshot list, the Story card, Save, Open, share

**Model**: strong. **Owner**: a fresh agent. The area is unbuilt: the Snapshots tab is a stand-in
(`views.tsx`: `standIn('No snapshots. Add the current scene as one.')`). **Base**: `struct-viewer`, in the worktree
given at launch (already reset and installed). Branch `struct/snapshots`. Beside you: the lane named at launch.

**Why**: the slicing plan's SNAPSHOTS row (B, 4) covers:
- the snapshot list, the Story card, the unknown-hosts prompt, Save, Open and the share link (markdown.md, session.md);
- ui gaps: Markdown link states, focus and tap, an image's height bound, `StepCard` slots.

`Mocks/Snapshots` is the design shown. Slice-1's playback bar comes along. See [loop.md](../loop.md) › v5's fidelity,
Layout is checked.

**Read first**:
- `.scaffolds/struct/design/views.md` › Snapshots (optional) and the Story card, in full: two views, the editor, key
  renames, Remove with Restore, the Story card's title rule, the playback bar's place.
- `.scaffolds/struct/design/markdown.md` (links, the engine's dialect, blocked links and the unknown-hosts prompt).
- `.scaffolds/struct/design/session.md` (Save, Open, the share link, what a snapshot includes).
- `.scaffolds/struct/design/edge-cases.md` EC-58 and EC-180–181.
- The plugin's `models.snapshots`, `snapshot.*`, `session.*`, the playback model and its bar (slice-1's).
- ui's markdown, `StepCard`, `reorderRows`, `ViewRow` `lg`, `Segmented`.
- `Mocks/Snapshots` (to retire).
- v5's snapshot UI (`packages/plugin/ui/src/state/snapshots.tsx`: its list, its options, Save, Open, the share link
  and the state server), for fidelity.

**Items**, a commit at each, a test each that fails on the parent:

1. **The Snapshots tab**:
   - Add, with what it includes as a standing choice (data, scene, camera).
   - The compact and expanded views, switched in the toolbar and kept in the `layout` store.
   - Click or Enter applies a snapshot.
   - Retake on hover; "…" for Retake, Move up, Move down and Remove.
   - Drag to reorder (`reorderRows`, with Alt+↑/↓).
   - Play when there are two or more.
   - The current snapshot's editor below: name, key (a renamed key renames its `#key` links in the same edit),
     description in Markdown (its preview runs no links), and show-for duration.
   - Remove is "Removed View 3 · Restore", not an undo step; Clear all is only in the command menu.
   - Empty and duplicate-key behaviour per EC-180 and EC-181.

   Proof: Node model and jsdom view tests.
2. **The Story card**:
   - Titled by the current step. A description whose first heading repeats the title drops the title.
   - The description rendered with its command links (hover highlights, swatches); a `#key` to no snapshot is inert
     and muted; a blocked link carries its reason; the unknown-hosts prompt.
   - The playback bar as its step row, by `viewerSpec.playback.place`.
   - After an MVS load with snapshots, it opens on its own (EC-58).
   - Fill ui's gaps: Markdown link states, focus and tap, an image's height bound, `StepCard` slots.

   Proof: tests.
3. **Save, Open, share**: Save and Open a session with its snapshots (through `session.*`), and the share link per
   session.md, with v5's state-server upload where the plugin has it (EXPORT added `session.upload`). Every v5 option
   must be reachable. Proof: tests; a v5 table.
4. **Mock retired**: `Mocks/Snapshots` deleted, with `Viewer/Snapshots` stories (empty, eight, expanded, the editor, a
   story with links, unsafe and unknown links, narrow). **Specs**: the viewer's `_spec` › Snapshots and Story;
   ui's markdown and step-card specs; views.md where it changed. Proof: the Storybook's type check; the sections.

**How**:
- Headless first, with commands for every action.
- Reuse ui's markdown, rows and reorder.
- Follow the layout rules (`pnpm check:layout`; a labelled button at a `ViewToolbar`'s start is ghost or `sm`; no
  segmented control that wraps; every field labelled).
- Lazy: the tab's view and the Story card load in chunks on first open (Move's and Superpose's pattern). Nothing new
  goes into the plugin's minimal spec (+144.4 of +145 kB, so measure) or the app's start budget (4,880,000; about
  4,862,600 now).
- Code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/snapshots`. It touches:
- the viewer's Snapshots view and Story card (a new `views/snapshots/`, one line in `views.tsx`);
- ui's markdown and step card;
- the plugin's snapshots and session code, for a missing argument;
- their tests and specs;
- `Mocks/Snapshots` and the stories.

**Rules**:
- Headers: `@author David Sehnal <david.sehnal@gmail.com>`, year range to 2026.
- Hot files are never staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`.
- Never `git stash`. No network. No browser pane. Leave nothing running.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks), `pnpm check:layout` alone at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 400 words):
- commits;
- each item with its proof;
- the v5 table;
- checks;
- the changelog text;
- what to look at in the pane: add three snapshots, rename a key that another description links to, drag one up,
  Remove and Restore, play, then open the Story card on a story with links.
