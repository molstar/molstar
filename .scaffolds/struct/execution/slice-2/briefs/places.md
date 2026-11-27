# Lane PLACES: every extension place mounted, the stage pane, the fake plugin deleted

**Model**: strong. **Owner**: a fresh agent. The plugin's extension host and some places exist from earlier lanes
(Scene's other rows, inspector sections, Selection and Export sections, Settings sections, the command menu's
contributions); the rest are to build. **Base**: `struct-viewer`, in the worktree given at launch (already reset and
installed). Branch `struct/places`. Beside you: the lane named at launch.

**Why**: the slicing plan's PLACES row (B, 6): every place mounted with a stand-in extension; the fake plugin deleted
with the last view. `Mocks/StagePane` shows the stage pane's design. [loop.md](../loop.md) › Layout is checked.

**Read first**:
- `.scaffolds/struct/design/extensions.md` › The places (the table: each place's view type, what the UI draws, its
  lifecycle, its edge cases) and Consequences; `composition.md` › Closed places, Parts have ids, `PlaceOrder`.
- `.scaffolds/struct/design/views.md` › Extensions' places and Parts a custom UI can mount alone.
- `edge-cases.md`: EC-40, EC-42, EC-123, EC-202, EC-209, EC-220 … EC-229, EC-359.
- The plugin's extension host (`viewerSpec.places`, `PlaceContribution`) and the viewer's places as built.
- `Mocks/StagePane` (to retire) and `support/fake-plugin.ts` with everything that imports it
  (`_stories/extensions/command-language/`, `_stories/extensions/model-archive/`, `support/scene-mock/`,
  `support/mock-frame.tsx`, `support/real-plugin.ts`).

**Items**, a commit at each, a test each that fails on the parent:

1. **Audit first**: each place in extensions.md's table, built or not, mounted where, tested or not (a table in your
   report). Then build the gaps.
2. **The stage pane**: in the rightmost panel's place as a card (Back to the panel; its title alone with one pane, a
   tab strip from two) or floating over the canvas (movable, resizable, kept inside the stage, EC-359; the box kept
   per pane); the sheet when compact; `view.open`, `view.pop-out`, `view.dock`, `view.close`; closed when `when`
   turns false; marks owned by the pane cleared when it closes (EC-226). Proof: model and jsdom tests.
3. **Every other place** mounted with a stand-in extension in tests (one extension contributing to every place), and
   each place's edge cases tested once (the EC list above): canvas overlay corners (stacking,
   `viewerSpec.overlay.maxPerCorner`, hidden in export unless asked), canvas toolbar items (pill or More), atom menu
   rows, sequence tracks, Home import, command prefixes, editors and label lines, conditional rail tabs, cards. Order
   and overrides by id (`null` removes, a patch keeps the place). Proof: tests.
4. **The fake plugin deleted**: `support/fake-plugin.ts` and every story or support file that needs it. Stories that
   show something real move to the real plugin (`support/real-plugin.ts`); a mock of an extension not built yet
   (command language, Model Archive) is deleted unless its design is not in a doc (then say so, and keep the picture
   as a design story without the fake plugin). Proof: the Storybook's type check; nothing imports `fake-plugin`.
5. **Mock retired**: `Mocks/StagePane` deleted; `Viewer/Places` stories (the stand-in extension in every place, a
   stage pane docked and floating, two panes, narrow). **Specs**: the viewer's `_spec` › Places and Stage pane, the
   plugin's extension host spec, views.md and extensions.md where they changed. Proof: the sections.

**How**:
- Headless first; commands for every action.
- The stand-in extension lives in tests and stories only, never in a published package's sources.
- The layout rules (`pnpm check:layout`; no wrapped strips; every field labelled).
- Lazy: the stage pane's code in a chunk loaded on first open. Nothing new in the plugin's minimal spec (+144.6 of
  +145 kB: measure) or the app's start budget (4,910,000; close to it now: measure, and trim before you add).
- Code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/places`. Touches the viewer's places and stage pane, the plugin's extension host for a
missing argument, ui's shell for a missing option, their tests and specs, the Storybook's support and mocks.

**Rules**:
- Headers: `@author David Sehnal <david.sehnal@gmail.com>`, year range to 2026.
- Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`.
- Never `git stash`. No network. No browser pane. Leave nothing running; if you start background work, wait for it
  before ending your turn.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks). Run `pnpm check:layout --filter struct-viewer-places`
(your stories only; the full run is the orchestrator's at the merge), never beside a test run.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 400 words): commits; the audit table; each item with its proof; what the fake plugin's users became;
checks; the changelog text; what to look at in the pane (the stand-in in every place, a stage pane docked then
floating then docked, two panes' tabs, narrow).
