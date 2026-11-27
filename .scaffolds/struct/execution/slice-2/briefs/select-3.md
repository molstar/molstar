# Lane SELECT-3: Select mode adds and toggles, the selection seen, the picker's swatches

**Model**: strong. **Owner**: a fresh agent (SELECTION's and MOVE's agents are cold; rebuild from the SELECTION,
SELECTION-2 and MOVE rows in `findings.md` and the code). **Base**: `struct-viewer`, in the worktree given at launch
(already reset and installed). Branch `struct/select-3`. Beside you: the lane named at launch.

**Why**: the author, 2026-11-27: "selection mode should be additive by default imo and toggle on click. this needs
iteration too", and the color picker's lost swatches (screenshots); the orchestrator's walk of the core tasks the same
day (`fixes.md` › Open, the walk). [loop.md](../loop.md) › v5's fidelity, Layout is checked.

**Read first**:
- `fixes.md` › Open: "Select mode replaces instead of adding", "The color picker loses its swatches", and the walk's
  SELECT-3 lines.
- `.scaffolds/struct/design/selection.md` and `interaction.md` (clicks, modifiers, the selection mark), views.md ›
  Selection.
- The plugin's selection feature and its canvas behaviors (the Select mode click, `selection.*`), the viewer's
  `views/selection/` and the canvas toolbar's selection chip.
- ui's color picker.
- v5's selection mode (`packages/plugin/ui/src/structure/selection.tsx`, the `InteractivityManager` click and the
  `structure-selection` behaviors in `packages/plugin/core/src/`) for fidelity.

**Items**, a commit at each, a test each that fails on the parent:

1. **Select mode adds and toggles**: a click adds its part, or removes it when already selected; Shift extends a range
   (v5's); a click on nothing clears (as now). The chip, the summary and the band follow. One undo step a click if
   selection is a step today (keep whatever selection.md says). Proof: plugin and jsdom tests against v5's behavior,
   a table in the report.
2. **The selection seen**: the selection mark keeps its contrast on any color (not green on a green cartoon: the
   mark's color from the theme's selection color, or an outline, as `selection.md` decides; say which). A color
   applied to the selection shows at once: the status line's Undo, and the mark drawn so the new color reads under it
   (decide: a lighter mark, or the mark cleared after Apply; ask nothing, say why in the spec). Proof: a test of the
   resolved mark color against two themes; the Apply behavior's test.
3. **The status names what was colored**: "Colored 1 residue" (the selection's summary), not "Colored 1 structure".
   Proof: tests.
4. **The color picker's swatches**: after a pick the palette rows render (the blank band gone), fixed at its cause in
   ui. Proof: a jsdom test that picks and then reads the rows.
5. **Specs**: the viewer's `_spec` › Selection, the plugin's, ui's color picker; views.md where it changed.

**How**:
- Headless first; commands for every action.
- The layout rules; `pnpm check:layout --filter struct-viewer-selection` (your stories only), never beside a test run.
- Nothing new in the plugin's minimal spec (+144.8 of +145 kB: measure) or the app's start budget (4,914,000, about
  4,882,400 now: measure).
- Code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/select-3`. Touches the plugin's selection feature and canvas behaviors, the viewer's
selection views and the toolbar's chip, ui's color picker, their tests, specs and the `Viewer/Selection` stories. Not
the Escape key (TOOLBAR) or legends (LEGENDS).

**Rules**:
- Headers: `@author David Sehnal <david.sehnal@gmail.com>`, year range to 2026.
- Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`.
- Never `git stash`. No network. No browser pane. Leave nothing running; wait for any background work before ending
  your turn.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks).

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 300 words): commits; each item with its proof; the v5 table; checks; the changelog text; what to
look at in the pane (1TQN in the app: Select mode, click three residues and one again, Shift-click a range, color the
selection blue and see it).
