# Lane VOLUME: volumes in Scene, their representations' inspectors, streamed density

**Model**: strong. **Owner**: a fresh agent. The plugin's volume feature and its streaming exist from slice-1
(`features/volume/`); the viewer's volume rows and inspectors are to build or finish. **Base**: `struct-viewer`, in the
worktree given at launch (already reset and installed). Branch `struct/volume`. Beside you: the lane named at launch.

**Why**: the slicing plan's VOLUME row (B, 5): the Volume controls, the levels control, the transfer function.
`Mocks/Volume` shows the design. The author's words are in views.md: "different volume should just be different nodes
in the scene tree", "volume slice should get controls to select the axis and a slider for the axis position", "i am
again missing the full params". QA-FIDELITY found that a density download had no default id and couldn't be
downloaded afterwards (fixed in HOME; recheck it). [loop.md](../loop.md) › v5's fidelity, Layout is checked.

**Read first**:
- `.scaffolds/struct/design/views.md` › Volume controls, in full: rows; the inspector's quick section; slice axis and
  position; the histogram and the level rows; the transfer function; the full form; Density's streaming form and its
  defaults.
- `.scaffolds/struct/design/edge-cases.md` for EC-38 and the volume rows.
- The plugin's `features/volume/`: `volume.*`, `volume.add-representation`, `volume.set-streaming`, levels, the
  transfer function, `config.volume.streaming.*`.
- Scene's tree and inspector, as merged (SCENE-2).
- ui's histogram, the color picker in place, the type strip, `FormGroup`.
- `Mocks/Volume`, to retire.
- v5's volume UI (`packages/plugin/ui/src/structure/volume.tsx`, the volume streaming controls, the isovalue control)
  for fidelity.

**Items**, a commit at each, a test each that fails on the parent:

1. **Audit first**: list what slice-1 and later lanes left, against views.md's Volume lines (a table in your report).
   Then build the gaps.
2. **Rows**: a volume is a node and each of its representations a node under it, showing its type, level, color mark,
   eye and "…". A volume's "…" adds a representation. A streamed density is its structure's Density node, with a
   channel per volume. Proof: Scene model and view tests.
3. **The representation's inspector**:
   - the quick section: Show as with icons (EC-38), swatches and Opacity;
   - a slice's Axis and Position, in grid mode;
   - the level: the histogram with its markers, σ | map units, and the level rows (a color tile opening the picker in
     place; negative levels enclose below);
   - for a direct volume, the transfer function editor with its palettes;
   - then the full form: Type, Color theme and Size theme, each with its params.

   Proof: tests per control, each edit one undo step.
4. **Density's streaming form**:
   - the eye toggles streaming, with Retry after a failure;
   - a changed request keeps the shown density until the new one arrives;
   - the defaults are as views.md lists them;
   - recheck QA-FIDELITY's download-density default id and the download afterwards.

   Proof: tests with a recorded stream (no network).
5. **Mock retired**: `Mocks/Volume` deleted. `Viewer/Volume` stories cover a map with isosurface and slice, a direct
   volume with its transfer function, streamed X-ray density with two channels, EM, and narrow. **Specs**: the viewer's
   `_spec` › Volume, ui's histogram and transfer function specs, and views.md where it changed. Proof: the Storybook's
   type check; the sections.

**How**:
- Headless first.
- Commands for every action.
- Reuse ui's histogram, the type strip, swatches and forms.
- The layout rules (`pnpm check:layout`; no wrapped strips; every field labelled).
- Lazy: the inspectors' code in chunks loaded on first open. Nothing new in the plugin's minimal spec (+144.4 of
  +145 kB: measure) or the app's start budget (4,880,000, about 4,877,000 now: measure, and say what you added).
- Code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/volume`. Touches:
- the viewer's Scene rows and inspectors for volumes (a new `views/volume/` for the inspectors);
- ui's histogram and transfer function;
- the plugin's volume feature, for a missing argument;
- their tests and specs;
- `Mocks/Volume` and the stories.

**Rules**:
- Headers: `@author David Sehnal <david.sehnal@gmail.com>`, year range to 2026.
- Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`.
- Never `git stash`. No network. No browser pane. Leave nothing running.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks), with `pnpm check:layout` alone at the end.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 400 words):
- commits;
- the audit table;
- each item with its proof;
- a v5 table;
- checks;
- the changelog text;
- what to look at in the pane: EMD-1832 with an isosurface and a slice, the slice's axis and position, drag a level on
  the histogram, a direct volume's transfer function, 1TQN's density with two channels.
