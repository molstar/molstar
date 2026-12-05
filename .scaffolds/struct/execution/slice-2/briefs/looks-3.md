# Lane LOOKS-3: previews that show what applies, swatches that show their theme, Export's crop state

**Model**: strong. **Owner**: a fresh agent (LOOKS-2's agent is cold; rebuild from the LOOKS, LOOKS-2 and EXPORT-2
rows in `findings.md` and the code). **Base**: `struct-viewer`, in the worktree given at launch (already reset and
installed). Branch `struct/looks-3`. Beside you: the lane named at launch.

**Why**: the author, 2026-11-27, with screenshots: "the previews don't really show what will be applied"; "and
tooltip is often in a way". The orchestrator's walk and looks the same day: the Element Symbol swatch painted as a
rainbow; Export's Auto-crop with no margin and no state shown. [loop.md](../loop.md) › Layout is checked.

**Read first**:
- `fixes.md` › Open: "Preset previews don't show what applies; the tooltip covers them", the walk's LOOKS-3 line,
  "Export's crop: Auto-crop has no margin, and no button says which crop is on", "Particles' inspector words".
- views.md › Looks (presets, previews, the color swatches); the viewer's `_spec` › Looks and Export.
- The plugin's look feature (presets, the preview path and its budget, `quality`), the viewer's preset menu and color
  swatches, ui's menu row and tooltip; the viewer's `views/export/` (Auto-crop, `image-options.ts`).

**Items**, a commit at each, a test each that fails on the parent:

1. **Previews at the applied quality**: a preview builds at the quality the preset applies; the budget is measured
   after the first build (or warmed), so a shader compile never makes a small structure's preview coarse; coarse only
   past a size gate, and coarse keeps the type's look (never a trace for a cartoon) with its "· coarse preview" note.
   Proof: a test that a small structure's preview runs at the applied quality; one past the gate is coarse and says so.
2. **The tooltip off the preview**: a row's full description in the menu's own detail line or a tooltip placed beside
   the menu, never over the canvas while a preview shows. Proof: a jsdom test of the placement; the layout check.
3. **Swatches show their theme**: each color swatch paints what it applies on the current structure (Element Symbol:
   its present elements' colors, not a rainbow; Chain Id: the chains'; uniform: the color), from the same source the
   legends read (LEGENDS: `ThemeInfo.legend` cut to what is drawn). Proof: tests per theme.
4. **Export's crop state**: Auto-crop leaves a margin (a config item, a few percent of the box, kept inside the
   frame); Auto-crop and Crop show which is on (pressed state); the first preview starts when Export › Image opens,
   not seconds later (find the delay's cause). Proof: tests.
5. **Particles' inspector words**: a failed target's line says why; a list's facts leave out kinds it has none of;
   the row label drops "(frame 0)" beside its frame row. Proof: tests.
6. **Specs**: the viewer's `_spec` › Looks, Export, Particles; views.md where it changed.

**How**:
- Headless first; commands for every action.
- The layout rules; `pnpm check:layout --filter struct-viewer-looks` plus export and particles, never beside a test
  run.
- Nothing new in the plugin's minimal spec (+145.1 of +147 kB: measure) or the app's start budget (4,914,000, about
  4,884,000 now: measure).
- Code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/looks-3`. Touches the plugin's look feature and previews, the viewer's preset menu,
swatches, Export's image options and Particles' inspector, ui's menu row and tooltip placement, their tests, specs and
stories. Not the canvas toolbar or keys (TOOLBAR, beside you).

**Rules**:
- Headers: `@author David Sehnal <david.sehnal@gmail.com>`, year range to 2026.
- Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`.
- Never `git stash`. No network. No browser pane. Leave nothing running; wait for any background work before ending
  your turn.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks).

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 300 words): commits; each item with its proof; why small previews were coarse; checks; the
changelog text; what to look at in the pane (1CBS in the app: rest on Polymer cartoon and Automatic in Preset, the
tooltip's place; the cartoon's swatches; Export › Image's Auto-crop margin and pressed state; a particles story's
failed target).
