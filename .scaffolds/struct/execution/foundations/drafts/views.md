# Views: the default UI, a thin layer of views over the plugin's models and commands

**Provisional: for review with the other drafts.** Settled at gate 0 with [ux-principles.md](ux-principles.md) and the
mocks named below.

## Intent

The default UI of the Struct\* viewer (`@molstar/struct-viewer`): the shell's layout and every view in it, what each
shows, which models and commands it binds, and what it looks like empty, crowded, narrow and dark. Every view is thin:
it reads `plugin.models.*` and runs `plugin.commands`; nothing a view holds is state a host would miss if it replaced
the view. A host composes the views it wants through `StructViewerSpec` (panels, tabs, toolbar slots) or writes its own
UI over the same plugin ([composition.md](composition.md)); the default one should be very good on its own.

`createStructViewer(plugin, element, viewerSpec?)` mounts the shell into `element` over a `StructPlugin` already made;
it registers views, sections, rail items and toolbar items with `@molstar/ui`'s shell and stage, and returns a handle
whose `dispose` removes them. Features in [features.md](features.md); the rules every view follows in
[ux-principles.md](ux-principles.md).

## Precedents

- **`@molstar/ui`'s shell and stage**: taken whole: views in groups docked beside the main area (the rail is the right
  group's strip, head, strip and foot), sections in slots that features and extensions fill, cards and pages as the
  shell's layers, the split stage (a band docked above the canvas as a pane), compact and embedded modes, the stage's
  chrome (toolbar folding into one button, hover label, empty mark), the status line with tasks. Departs: nothing; what
  the viewer needs and the shell lacks is proposed in `packages.md`.
- **Inspector beside an outline** (Figma, Blender's outliner and properties): the scene panel's tree with the picked
  node's editor below it.
- **Contextual bars** (Figma's selection toolbar, Google Docs' link bubble): the selection bar on the canvas appears
  with a selection and offers what applies to it.
- **Export dialogs with a live preview** (Figma's export, macOS screenshot tool): the image export's preview, size
  presets and crop box.

## Decision

### The shell

```
desktop, something loaded                                         rail (the right group's strip)
┌──────────────────────────────────────────────┬──────────────────┬──┐
│ ░ sequence band: A ▸ MKTAYIAKQRQISFVKSHFSRQ… │ Scene         ⇲ ✕│⌂ │ head: Home (the star)
├──────────────────────────────────────────────┤ ⌕ search         │◈ │ Scene
│                                              │ ▾ 1CBS           │◎ │ Selection
│                                              │   3,624 atoms  👁…│▤ │ Snapshots
│                                              │  ▸ Entities      │  │
│                    canvas                    │  ▾ Components    │  │
│                                              │    Polymer   👁… │  │
│                                              │    Ligand    👁… │  │
│                                              ├──────────────────┤◷ │ foot: History
│ ✓ Shown as cartoon                           │ Polymer          │⚙ │ Settings
│ ⟳ Loading 4HHB ▬▬▬▭ Cancel  [12 res ▾][⟲⤢☼⇪] │ Cartoon · Chain  │? │ Help
└──────────────────────────────────────────────┴──────────────────┴──┘
  status column                 selection bar  toolbar                ⌘K corner
```

- **Main area**: the canvas (the stage's content) with the sequence band docked above it as a pane of the split stage
  (one band, shown while the followed structure has polymers; F-SEQ-1).
- **The right group**: one panel at a time, chosen on the rail; a click on the open one folds the group to the rail. Its
  views (top to bottom): Home (head), Scene, Selection, Snapshots, then extensions' conditional tabs; the foot: History,
  Settings, Help; the theme item under the foot; the command menu's button in the corner (F-SHELL-2, F-SHELL-4).
- **Docked panels** (A4): panels dock beside the main area; over the structure float only the stage's chrome and a
  popped-out stage pane (below). **Cards**: short tasks in the right panel's place (never floating): Export, Canvas
  settings, Story, Remote states, an extension's. One at a time, with Back to the panel; Escape, ✕ or Back closes (a
  persistent card, Story, stays) (F-SHELL-6).
- **The stage pane** (A4, revised by the author's play of the mocks: "should either replace the rightmost panel or be
  floating"): a plot that sits next to the structure (PAE, Ramachandran, RMSD over frames; extensions.md, place "Stage
  pane") opens **in the panel's place**, as a card does: the rightmost docked panel shows the pane, its tabs when
  several are open, and Back to the panel. Its title bar's **Pop out** floats it over the canvas (movable, resizable,
  the canvas live behind it; `viewerSpec.stagePane.floating`), and **Dock** puts it back in the panel's place. Never a
  third column: the canvas keeps its width. Below the compact width it is a sheet. The person's choice (docked or
  floating, the floating box) is kept per pane.
- **Pages**: the full main area, opaque, for what needs room: the state tree (expert), the Log when asked full size.
- **Over the canvas** (the stage's chrome only): bottom left the status column, bottom right the selection bar and the
  toolbar, the hover label in the corner or beside the pointer, the trajectory bar above the toolbar while frames play,
  the glass mark when empty (F-SHELL-1, F-SHELL-11, F-SHELL-13).
- **Overlays**: the drop overlay while files are dragged over the viewer (F-LOAD-4); the busy scrim for a blocking task
  (F-SHELL-12).

**Views are entries.** `StructViewerSpec` lists the panels (by id, with their dock and order), the toolbar's items and
each slot's sections; the default composition lists every view below. A view marked _optional_ may be left out and
nothing else breaks (its commands stay; the palette opens them where they live, or runs them inline); _core_ views are
the stage and its chrome, the scene panel and the command menu.

```
compact (< 720 px of the viewer, configurable: `viewerSpec.layout.compactBelowPx`; also when the viewer is under
`viewerSpec.layout.compactBelowHeightPx` tall, a landscape phone): a bottom sheet, or a side sheet when landscape
┌───────────────────────────┐
│ ░ band (one line)         │
│                           │
│          canvas           │
│ ✓ status    [sel▾][≡ Tools]│  toolbar folded to one button
├───────────────────────────┤
│ ⌂ ◈ ◎ ▤ ⋯           ⌘K   │  compact tab bar
│ Scene                     │  sheet: min(45 %, 420 px) (`viewerSpec.layout.sheet.height`)
│ ▾ 1CBS  3,624 atoms   👁 … │  rows 44 px
└───────────────────────────┘
```

### Stage chrome

- **Toolbar** (F-CANVAS-1, F-CANVAS-2; the author's direction, 2026-11-24: "the more compact toolbar was nice"): one
  compact floating pill at the canvas's bottom right, icon buttons only (32 px, 16 px icons, tooltips), its groups told
  apart by hairlines: [Spin] [Interact / Select, the picking level as a small badge on the icon's corner (a hexagon for
  Residue)] | [Camera: Reset, menu: Reset, Orient, Align axes] [Expand, menu: Expand viewport, Fullscreen] |
  [Illumination and look, Canvas settings] | [More: Export, Measure, XR (where present), features' and extensions'
  items: Animation, Story, Sequence style]. A button with a menu has a small corner triangle: a press runs it, a
  press-and-hold or the triangle opens the menu. The picking level's menu (from the Interact / Select button): Atom,
  Residue, Chain, Entity, Model, Operator, Structure, each with its icon, the current one in the picked state (the
  accent), then the muted heading "All instances" with Atom, Residue, Chain. The pill floats over the canvas, so it is
  rounded and elevated (visual-language.md, B7: the one place in the chrome a shadowed pill is right). Shown once
  something is loaded; folds to one "Tools" menu on a narrow stage. Binds `camera.*`, `view.*`, `selection.set-mode`,
  `selection.set-granularity`, `canvas.*`.
- **Selection bar** (F-SEL-10): while something is selected: the summary as a menu button ("12 residues ▾": Focus, Show
  in Scene, Make a component, Measure, Clip…, extensions' rows, More in Selection), then the common actions as buttons:
  **Color** and **Show as** (each opens the Selection tab with its section expanded: the exception to the command-menu
  rule, ux-principles.md 3), **Hide**, then Unfocus (while focused) and Clear. Clear (and any clear) leaves
  "Selection cleared · Restore" in the bar's place for `config.selection.restoreToastMs` (A5). Binds
  `plugin.models.selection`, `plugin.models.focus`; runs `representation.color`, `representation.set`,
  `representation.hide`, `selection.clear`, `selection.previous`.
- **Tools** (F-MEAS-4): the toolbar's Measure button (M) starts the measure tool (`tool.set`): a hint over the canvas
  ("Click two atoms for a distance · three for an angle · four for a dihedral · Escape to end"), picks that add points
  instead of selecting, the measurement made as the points complete; Escape or the button ends it. An extension's tool
  uses the same place (extensions.md, "Tool mode").
- **Menus on the canvas** (A5): right-click (a long press on touch) on an atom: the atom menu (ux-principles.md); on
  empty canvas: the canvas menu (Reset camera, Back, Select all, Clear selection, Screenshot).
- **Status column** (F-SHELL-11, F-LOG-2): the latest message (fades after 4 s, held while hovered; errors stay until
  dismissed; a click opens the Log filtered), each running task with progress and Cancel. Binds `plugin.models.log`,
  `plugin.models.tasks` through `@molstar/ui`'s `StatusModel`.
- **Hover label** (F-FOCUS-6): what is under the pointer in Mol\* words, cut at 16 rem with a fade, never taking the
  pointer. Binds `plugin.models.hover`.
- **Trajectory bar** (F-TRAJ-3): the playing structure's frames: a chip while its row is on screen, the full bar
  (scrubber, previous, next, play, mode) when not.
- **Empty mark**: the glass splash (`GlassEmptyMark`), only.
- **The canvas** is attached before the first load (until the engine change, plugin-context.md, Lifetime): the stage
  creates its view with `domCanvasHost()` when it mounts, and the viewer passes `domPorts()` to the plugin.

**Defaults**: empty: only the glass and, if the host opens it, Home; nothing on the toolbar. Crowded (selection, a
playing trajectory, two tasks): the bar and the toolbar share the bottom row; the status rises above them; on a stage
under 560 px wide (configurable: `viewerSpec.layout.cornerRowBelowPx`) the corner takes its own row. Dark: the chrome's
ink follows the canvas's color, not the theme. **Mock**: `Struct*/Viewer/Design/Mocks/Stage` (empty, loading, selection,
playing, narrow; light and dark canvas).

### Home (optional)

Shows (F-HOME-1, F-LOAD-1 to F-LOAD-9): the current session as one line while something is loaded ("1CBS · 3,624 atoms"; nothing loaded, no line: the
load actions are the empty state), with
Clear only while something is loaded (no confirm: Undo, ux-principles.md 4); no Open or Save buttons of its own (opening
is the actions below; saving is a file action, mod+S, in the command menu); the annotation offer line (F-LOAD-12); then
**every load action the composition has, each a well titled by its action with its one-line description muted after the
title** (the first open, the others folded): Download structure (ids with the source, its other params as the form's own
groups, never a bold sub-fold), Open files (a picker and a drop target, the readable formats in its tooltip), Download
density, Download file (a URL), Load trajectory, Download (string or binary data), then
extensions' actions (G3D, Zenodo, remote states): the list is the registry's `data.load-*` and the extensions' import
entries, not a fixed set (the author: "in general we should show the actions that are already present"); MolViewSpec
and SeqViewSpec are formats of Open files, Download file and Download, not wells of their own (`data.load-mvs` and
`data.load-svs` stay for a host and the command menu); a footer
"Search every command ⌘K". Binds `data.load-*`, `session.open` (mod+O), `session.clear`, `plugin.models.session`. On an
empty viewer the entry field has the focus, so opening an entry is two steps (ux-principles.md, Core tasks). A load
started here, when Home is still open, opens Scene (F-HOME-3).

```
┌ Home ────────────────────┐
│     ✦ Mol*  (glass)      │
│ ▾ Download structure  Lo…│
│   Source       [ PDB   ▾]│
│   Ids          [ 1cbs   ]│
│   Provider ›             │
│   Options ›   [Download] │
│ › Open files  Structure… │
│ › Download density  Lo…  │
│ › Download file  Load …  │
│ › Load trajectory  Lo…   │
│ › Zenodo                 │
│ Search every command ⌘K  │
└──────────────────────────┘
```

**Defaults**: empty as above; a load in flight shows the button busy and the task in the status; a failure keeps the
form with the error under it and its hint (EC-51, EC-52). Narrow: the sheet, the first action open. **Mock**:
`Mocks/Home`.

### Scene (core): the tree and the inspector

Shows (F-SCENE-1 to F-SCENE-9, F-STRUCT-_, F-COMP-_, F-REPR-1 to F-REPR-3, F-LOOK-1): a toolbar under the header with
**Preset** and **Styles** (icon and word; each opens the command menu at its group, `structure.apply-preset` and
`structure.apply-style`, for the picked structure or all; ux-principles.md 3), then, at its end, **Search** (the filter
field opens in the toolbar's place) and **Component options** (a gear: the look defaults of F-LOOK-1, hydrogens, visual
quality, ignore light, solid surface, material, clip objects, non-covalent interactions, interior, animation, as a
params form in a popover under the toolbar, `look.set`); then one virtual tree: each structure with its trajectory row
(when it has frames), Entities (lazy), Sequence, Components (each with its representations), Other (unit cell, density
streaming, extension rows); then Volumes, Particles, Shapes, Measurements. A row: icon, label, one line of facts, the
eye, "…"; a dot when it carries its own look. Below, the inspector of the picked row at a fixed height: header (title,
renamable for components; its kind muted; eye), facts, the quick section (the type strip at full width and the color
swatches, each under a caption naming its value; opacity, size), the full form (a select per choice with its params
button), contributed sections.

Binds `plugin.models.scene` (the tree as data: nodes, labels, facts, visibility), `plugin.models.hover` (row hover),
commands `structure.*`, `component.*`, `representation.*`, `contents.*`, `volume.*`, `look.*`, `focus.set`.

```
┌ Scene ───────────────────────────┐      crowded: mesoscale, 2,000 chains
│ ⧉ Preset  🖌 Styles          ⌕ ⚙ │      ┌──────────────────────────────┐
│ ▾ 1CBS                    👁  …  │      │ ▾ HIV capsid                 │
│   3,624 atoms · 2 chains         │      │   41 entities · 2,086 chains │
│   ▸ Entities                     │      │   ▾ Entities                 │
│   ▸ Sequence  Tracks · chain A   │      │     ● capsid protein   1,152 │
│   ▾ Components               …   │      │     ● … 7 more               │
│     Polymer              👁  …   │      │     Show all (41)            │
│       Cartoon · Chain ID 👁  …   │      │   ▸ Components               │
│     Ligand REA           👁  …   │      └──────────────────────────────┘
│       Ball & stick · Elem 👁 …   │      same names
│   ▸ Other                        │      │ ▾ 1CBS                 👁 … │
│ ▸ Measurements (2)        👁     │      │ ▾ 1CBS (2) · Assembly 1 👁 … │
├──────────────────────────────────┤
│ Polymer         Representation 👁│      long names fade: "Cellular retinoic acid-bi…"
│ Type  Cartoon                    │      with the full name as the tooltip
│ [▣ | ▢ | ▢ | ▢ | ▢ ]             │      the inspector: visual-language.md, Defaults
│ Color  Chain ID                  │
│ ▓▓ ▓▓ ▓▓ ▓▓ ◙                    │
│ Opacity  ━━━━━━━━━━━━●     100 % │
│ Size     ━━━━━●━━━━━━     1.00 × │
│ Type          Cartoon     ▾  ⚙   │
│ Color theme   Chain ID    ▾  ⚙   │
│ Size theme    Uniform     ▾  ⚙   │
└──────────────────────────────────┘
```

**The structure menu** ("…" on a structure row): Preset (the preset registry by group, each with a painted thumbnail and
its description; a pure preset previews on hover after the browse delay, a wrapped one (an engine preset, presets.md,
A3) shows its thumbnail and description only; the mode toggle when the structure has the person's components), Assembly,
Crystal symmetry, Stream density, extensions' offers, Save look as preset, Reset transform, Remove (F-STRUCT-1,
F-STRUCT-5). **Mock**: `Mocks/Presets`.

**Defaults**: empty: "Nothing loaded. Open Home or drop a file here." with the Home command; a search with no match:
"Nothing matches 'xyz'." with Clear. Loading lazy contents: a Loading row in place (EC-36). Crowded: first eight
(configurable: `scene.showAllAfter`) children and Show all (N) (EC-35); the tree is virtual. Same names (EC-32, EC-33)
and long names (EC-31) as sketched. A type change re-renders the form in place, focus on the type strip (EC-38). An
inspector edit is never overwritten mid-edit (EC-42); a picked node that goes closes the inspector (EC-37). Narrow: the
inspector becomes a section under the row in the sheet. Dark: the color tiles keep their colors on a raised surface.
**Mock**: `Mocks/Scene` (one structure; mesoscale; same names; lazy expand; type change; an extension row with a fetch).

#### The inspector's form

The inspector edits the picked node with the one form and editor registry ([commands.md](commands.md), Parameter UI
everywhere); it draws no control of its own. From the top:

- **Identity**: the title names the node the inspector is for (a representation: its component, "Polymer"), its kind
  muted on the header's right ("Representation"), then the eye; the current type and theme are named once, by their
  captions below (visual-language.md, B3).
- **The quick section**, from the node's providers' quick views: a representation's type strip (the common types,
  `viewerSpec.inspector.commonTypes`, a full-width strip of equal segments, large icons, the current one raised) under a
  caption naming the current type ("Type **Cartoon**"); its color theme's swatches (the common themes,
  `viewerSpec.inspector.commonThemes`, the picked one ringed, a single-color theme dotted) under "Color **Chain ID**";
  then opacity and size as sliders with their value and unit on the trailing column (visual-language.md, B1). The strip
  and the swatches are shortcuts: a type or theme without one is still named by its caption and picked in the full form.
  An extension's theme or representation shows its own quick view here (a PAE theme: its cut-off beside a small plot);
  one without shows its name and the generic summary.
- **The full form**, the regular params form: a select per choice (Type, Color theme, Size theme) listing every type or
  theme, a params button beside each that opens that choice's own params in place under its row (drawn by its provider's
  editor if it has one, else the generic form); no fold of its own, no "N changed". Nested groups fold; past two levels
  a group opens as a page within the fold with a back row (EC-251).
- **Contributed sections** (`inspector` slot, [extensions.md](extensions.md)).

Every change runs the node kind's update command with the changed path: a slider coalesces to one undo step at release,
a mapped switch (type, theme) keeps what carries over and re-renders in place with the focus on the switch (EC-38,
EC-249). An edit in flight wins over a change from elsewhere until it is applied or dropped (EC-42).

```
┌ Polymer ────── Representation 👁 ┐    a theme from an extension, with its own editor
│ Type  Cartoon                     │    ┌──────────────────────────────────┐
│ [▣ | ▢ | ▢ | ▢ | ▢ ]              │    │ Polymer        Representation 👁 │
│ Color  Chain ID                   │    │ Color  PAE                       │
│ ▓▓ ▓▓ ▓▓ ▓▓ ◙                     │    │ ▓▓ ▓▓ ▓▓ ▓▓ ◙   (PAE: no tile)   │
│ Opacity  ━━━━━━━━━━━━●     100 %  │    │ Cut-off   ●─────────────   5 Å   │
│ Type         Cartoon      ▾  ⚙̲    │    │ Color theme   PAE        ▾  ⚙̲    │
│   Quality      Auto ▾             │    │   [plot, drag the cut-off]       │
│   Aspect ratio ●──────── 5.0      │    └──────────────────────────────────┘
│ Color theme  Chain ID     ▾  ⚙̲    │    no editor claims a param: its value, read-only,
│   Palette      Many distinct ▾    │    "Edit in Measurements ›"
│ Size theme   Uniform      ▾  ⚙    │
└───────────────────────────────────┘
```

**Mock**: `Mocks/Inspector` (a cartoon's full options; switching type and theme; a color-list; an object list; an
extension theme with its own editor; a provider with none; deep nesting at the narrow width; a param no editor claims).

### Selection (optional): the selection and what you do with it

The author (playing the mocks): "combine the "selections" with the actions on them". One panel: what is selected on top,
then what to do with it, each action acting on the selection as its target (F-SEL-11, F-REPR-5, F-MEAS-_, F-SUP-_,
F-CLIP-2, F-MOVE-1, F-SEL-17).

- **The summary** (the head block): what is selected in Mol\* words ("8 residues · 64 atoms", "REA 200 | A"), a line per
  structure (the first three named, the rest counted; `viewerSpec.selection.namedStructures`), Focus and Clear. Its menu
  (…) holds the history ("Previous selection", the earlier ones by summary), the named selections (Apply, Save as…,
  Remove) and Invert, Expand, Around: kept out of the panel's body, so the body stays the actions. Empty: the hint by
  mode, in Interact mode "Clicks on the canvas focus now. Switch to Select to pick atoms and residues, or pick residues
  in the sequence." with **Select on the canvas** (switches the mode), in Select mode "Click atoms or residues, or type
  a target (⌘K)."
- **The actions**, folded sections in this order, each with its form and one Apply (its command with
  `target: selection`), shown greyed with the reason when nothing is selected or the need is unmet:
  - **Color, transparency, glow**: Change [Color | Transparency | Glow | Material], the value, Apply; below, the style
    layers already applied (`plugin.models.layers`: swatch, where, value, remove; Clear all).
  - **Show as**: the representation types as the type strip, Add or Replace on the selection.
  - **Make a component**: a name (from the selection's words), a type (none allowed), Add.
  - **Measure and label**: the points picked (from the selection's order), the kinds enabled by count (distance 2, angle
    3, dihedral 4, label 1), Add; the measurements made below.
  - **Clipping**: clip to the selection, or exclude it.
  - **Superpose** (two or more structures): the methods, each structure's contribution and reason.
  - **Focus**: Focus, Keep this view (`focus.keep`).
  - Extensions' sections (the "Selection section" place).
- **The selection bar** over the canvas stays the quick subset (Color, Show as, Hide, Clear, the summary as a menu);
  Color and Show as on it open this panel with their section expanded (`view.show-section`), and the summary menu's
  "More in Selection" opens this panel.

Binds `plugin.models.selection` (the summary, `history`, `named`), `plugin.models.focus`, `plugin.models.layers`,
commands `selection.*`, `representation.add-layer`, `representation.set`, `component.add`, `measurement.*`,
`clipping.*`, `superposition.*`, `focus.*`.

```
┌ Selection ─────────────────────── … ┐   empty, Interact mode
│ 8 residues · 64 atoms               │   ┌──────────────────────────────────┐
│ 1CBS  A 10–17                       │   │ Nothing selected                 │
│ Focus   Clear                       │   │ Clicks on the canvas focus now.  │
├─────────────────────────────────────┤   │ Switch to Select to pick atoms   │
│ ▾ Color, transparency, glow         │   │ and residues, or pick residues   │
│   Change   [Color ▾]                │   │ in the sequence.                 │
│   Color    ■ 224 82 58              │   │ ⌖ Select on the canvas           │
│                             Apply   │   └──────────────────────────────────┘
│   ■ A 10–17        red          ✕   │
│ ▸ Show as                           │
│ ▸ Make a component                  │
│ ▸ Measure and label                 │
│ ▸ Clipping                          │
│ ▸ Superpose                         │
│ ▸ Focus                             │
└─────────────────────────────────────┘
```

**Defaults**: as sketched; sections flat with a chevron, one open at a time by default (`viewerSpec.selection.oneOpen`);
a section whose need is unmet says what to select ("A distance needs 2 points, 1 picked", EC-90; "5 chains: select one",
EC-93); across structures named then counted (EC-72); lists past the section's height scroll inside; Restore after a
clear (A5, EC-340 and the bar). **Mock**: `Mocks/Selection` (empty in both modes, selected with Color applied, the
summary's menu with history and named selections, measure flow, superpose reasons, many layers, cleared and restored,
narrow).

### Focus and measurements

Focus has no panel: the camera, Unfocus on the bar, Focus again… in the palette (F-FOCUS-1 to F-FOCUS-3). Focus is
transient, so the bar offers **Keep this view** while focused (`focus.keep`): the focused residue and its surroundings
become a component with the focus look, a commit a session keeps (F-FOCUS-8; EC-186). Saving a session while focused
says once that focus is not saved, with Keep this view as the action. Measurements are made with the Measure tool (Stage
chrome, Tools) or from the selection's Measure section, and live in Scene (their group: eye, style, remove) (F-MEAS-1 to
F-MEAS-4); the labels in 3D follow the measurement options. **Mock**: part of `Mocks/Selection`.

### Trajectory (optional with the trajectory feature)

The frame row first under a structure with frames ("Model 3 of 10", scrubber, previous, next, play), its inspector
(mode, seconds per pass, the periodic box menu), the canvas bar (F-TRAJ-1 to F-TRAJ-5). Binds `trajectory.*`. One frame
request in flight, the latest wins (EC-111). **Defaults**: one frame: no row (EC-110); a hundred thousand frames: the
scrubber by fraction, the label exact. **Mock**: `Mocks/Trajectory` (row on screen and off, playing, NMR models).

### Volume controls (optional with the volume feature)

A volume is a node of the scene tree and each of its representations a node under it (the author: "different volume
should just be different nodes in the scene tree"): a representation row is its type, its level in the shared unit, its
color as a mark, the eye and "…"; a volume's "…" adds a representation (Isosurface, Direct volume, Slice, Dot). A
streamed density is its structure's Density node with a volume node a channel (2Fo-Fc, Fo-Fc) under it. The picked
volume's inspector: its facts as one muted line (grid, voxel size, σ), and for a streamed channel where it streams from.
The picked representation's inspector: the title (its type) and kind with the eye; for a slice its plane first, Axis (X
| Y | Z, a strip of words under its caption) and Position (a slider and a field, of the grid's planes along that axis:
the author, "volume slice should get controls to select the axis and a slider for the axis position"; grid mode only,
a frame or plane slice is placed by its form); then its level (the histogram with its one marker, σ | map units, and
the level row: the color tile, which opens the color picker, the quick color change, the name, the value in the other
unit and a field in this one; negative levels enclose below), or for a direct volume the transfer function editor with
its palettes; then the full form (Type, Color theme, Size theme, each with its params button: the author, "i am again
missing the full params"). Density's inspector is the streaming form (F-VOL-1 to F-VOL-6). Binds `volume.*`.

```
│ ▾ EMD-1832  80 × 100 × 144 · 0.96 Å   │
│   ◎ Isosurface 1.50 σ             ■   │
│   ▤ Slice 1.79 σ                  ■   │
│ Slice                Volume rep.  👁   │
│ Axis X   [ X | Y | Z ]                 │
│ Position ━━━●━━━━━━━  [ 40 ] of 80     │
│ ▁▂▅█▇▅▃▂▁▁▁   histogram (log)  σ | abs │
│ ■ Slice 0.572             [ 1.79 ] σ   │
│ Type [Slice ▾] ⚙  Color theme [Uniform ▾] ⚙ │
```

**Defaults**: streamed density before it arrives: the histogram's place says "Waiting for density" (EC-116); a drag is
one step (EC-134). **Mock**: `Mocks/Volume` (one map, two surfaces, a direct volume and a slice, streaming, a failed stream).

### Snapshots (optional) and the Story card

Snapshots tab (F-SNAP-1 to F-SNAP-6): Add (with what it includes), numbered rows in two views (styles §8.5), switched
by an icon-only `Segmented` at the toolbar's end and remembered as a per-viewer preference (never in a session or a
snapshot): **compact** (the default) one line a snapshot, its name, `#key` and first line of the description, no
picture, the slot kept empty so every name starts on one column; **expanded** `ViewRow` `lg`, the thumbnail 64 × 44 in
the media slot, the name over `#key` · first line (a picture is optional: a snapshot without one keeps its space, the
names still on one column). Why: at 16 px a thumbnail cannot be read; a list of pictures is read by its pictures. In
both, click or Enter applies, a Retake snapshot button (the current scene replaces the snapshot's; on hover, as every
row action) and "…" (Retake snapshot, Move up, Move down, Remove), drag to reorder (`@molstar/ui`'s `reorderRows`:
the whole row is the handle past the click slop, the drop line where it lands, Alt+↑/↓ by keyboard), play when two or
more, the current one's editor below (name, key, description in Markdown, show for). A renamed key renames the `#key`
links to it in every description (the same edit). The editor's preview renders links but never runs them (no click, no
hover highlight): a description being written runs nothing. Story card: titled by the current step in its header (one
title, not "Story" over the step's title), the description rendered with its command links (the engine's dialect, hover
highlights, inline swatches: [markdown.md](markdown.md)), step and play, the transition scrubber, the audio bar in its
footer. Binds `plugin.models.snapshots`, `snapshot.*`.

**Defaults**: empty: "No snapshots. Add the current scene as one." with Add (EC-180); a duplicate key is refused inline
(EC-181); after an MVS load with snapshots the Story card opens on its own (EC-58). **Mock**: `Mocks/Snapshots` (empty,
eight snapshots, expanded, editor, story card with links).

### Export (optional): one frame, an image or an animation

The author (playing the mocks): "the video/image toggle should be on top, as they both share the "viewport" ... so this
will be specialized UI"; then, showing an earlier viewer's export (2026-11-24): "the export animation tab etc". A card
in the panel's place (F-EXPORT-1 to F-EXPORT-12, F-EXT-VIDEO-1), opened by the toolbar's export button or mod+E:

1. **Image & animation**, the card's first section: a two-tab segmented control at full width, icon and word, **Image |
   Animation** (Animation only when an exporter for it is composed, the video export extension's viewer part). The
   choice is kept.
2. **The frame**, shared by both, **previewed in the card**: the picture on its surface at the card's width, a dashed
   crop box over it and an "Auto-crop" chip at its corner (Auto claims the content box once the view settles; the box is
   dragged and resized on the preview, moved by keys). The canvas shows the frame's outline while the card is open (the
   area outside dimmed), so the person sees what is cut while turning the structure.
3. **The output's options**: Image: Resolution (a select: Viewport, HD, Full HD, 4K, 8K, Custom, Print; Custom shows
   width × height in px, Print width × height in mm or in at a DPI and the pixels it makes), Format (a select: PNG,
   JPEG, WebP; quality), Transparent (a switch), Axes (a switch), then Scale, Legend (the color themes in use), Name.
   Animation (the extension): the animation (spin, rock, the snapshots, the trajectory) and its params, duration, frame
   rate, format (MP4, WebM), quality, Name.
4. **The footer**, one row: an icon and the output line, muted ("867 × 1290 px · PNG"), then Copy (plain) and Download
   (the accent, the one primary action); Animation: the same row, Render, then progress ("Frame 120 of 300") and Cancel.
5. **Camera** (a fold below): information, never a setting (the canvas sets the camera): position, target, distance, up
   and field of view as read-only facts, live; its footer copies it as a MolViewSpec camera (`camera.snapshot`) and
   saves or loads the viewport state as a file (F-EXPORT-8, F-EXPORT-9).

```
┌ Export ─────────────────────────── ✕ ┐
│ Image & animation                    │
│ [ ▣ Image  |  ▶ Animation ]          │      the full width, icon and word
│ ┌──────────────────────────────────┐ │
│ │      ┌ ─ ─ ─ ─ ─ ─ ─ ─┐ Auto-crop │ │      the preview: the frame on its surface,
│ │      ╎  the structure  ╎          │ │      the dashed crop box, the chip at its corner
│ │      └ ─ ─ ─ ─ ─ ─ ─ ─┘           │ │
│ └──────────────────────────────────┘ │
│ Resolution   Viewport            ▾   │
│ Format       PNG                 ▾   │
│ Transparent                     ( )  │
│ Axes                            ( )  │
│ ▸ Camera                             │
├──────────────────────────────────────┤
│ ▣ 867 × 1290 px · PNG  Copy Download │      Download: the one accent
└──────────────────────────────────────┘
```

Binds `export.image` (`size`, `print: { width, height, unit, dpi }`, `crop`, `legend`), `export.copy-image`,
`export.viewport`, the animation exporter's `video.export` and `video.cancel`, the preview and the frame outline from
the view (`StructView`); the frame is the image path's frame (canvas.md), so what the preview shows is what renders. A
print size is converted to pixels at its DPI and follows the pixel rules; any size within
`config.export.image.maxPixels` renders off screen (EC-190), tiled past the device's limit (EC-305,
[canvas.md](canvas.md)); out of range is refused with the range (EC-191). The frame overlay settles after a rest
(`viewerSpec.export.frame.restMs`); Auto crop claims a box only once settled (EC-195). Copy without a clipboard says
"Download instead" (EC-192). One export at a time (EC-194). An export is not a step (F-EXPORT-7).

**Saving the session is not here**: Save (mod+S), Save as (mod+shift+S) and Open (mod+O) are the file actions, in Home's
head (Open, Save, Save as, the recent files) and the command menu; Save's options (data held or by address, what to
include) are its own small form (F-SESS-2, EC-144, EC-145).

**Defaults**: as sketched; the card at the panel's width (the preview at its width, the frame's aspect); dark: the
preview keeps the picture's own background, the dimmed outside on the canvas follows its luminance; narrow: the sheet,
the preview at the sheet's width. **Mock**: `Mocks/Export` (image with the preview and the crop box, crop drag, print
size, custom, huge and tiled, settling, the Animation side with an animation and Render, no animation exporter composed,
narrow).

### Settings (optional) and Canvas settings

Settings (foot tab, F-SET-1 to F-SET-3, F-STORE-3): grouped forms (Appearance, Camera, Interaction, Performance, Viewer,
Behaviors, Advanced), extensions' settings sections, then the Storage view (what this browser keeps, Forget, Forget
everything: `storage.list`, `storage.forget`, `storage.clear`). The plugin keeps nothing by default; the Storage view
shows only when the composition passes a store (the app's `browserStorage()`, persistence.md), else it says "This viewer
keeps nothing between visits". Canvas settings card (F-CANVAS-5, F-CANVAS-6): Background, Lighting & effects, Camera,
Clipping, XR, Advanced, Graphics backend (only when there are two). The look's edits are `canvas.set` commits (undone,
saved); device settings are marked "This device" and are neither undone nor saved in a session ([canvas.md](canvas.md)).
Edits debounce into one step (`viewerSpec.settings.debounceMs`); a form follows the canvas when it changes elsewhere,
never mid-edit (EC-42). Binds `plugin.models.settings`, `settings.set`, `canvas.*`. **Mock**: `Mocks/Settings` (both, an
extension section, storage empty and full).

### Command menu (core)

`@molstar/ui`'s command menu (F-CMD-1 to F-CMD-13): Recent, groups, commands; search; the sentence with completions, its
own form or the non-flat params' form in its fold, Run and Open where it lives (Alt+Enter); prefixes; the Select group's
shared mode. Binds `plugin.commands`. Rules for forms and edge cases are [ux-principles.md](ux-principles.md), section 7
(EC-1 to EC-13).

```
┌──────────────────────────────────────────────┐
│ ⌕ show as                                    │
│ Show  [Polymer ▾]  of [1CBS ▾]  as  ▸        │
│ ▢  ▢  ▣  ▢  …                                │  its own form: the type strip, no label (visual-language B1)
│ Size     ━━●━━━━━━━━━━━━━━━━━━━━━━━━   0.2   │
│ Opacity  ━━━━━━━━━━━━━━━━━━━━━━━━━━━●  1.00  │
│ Options                          ›  Run ⏎    │  non-flat params unfold here; meta only when something changed
└──────────────────────────────────────────────┘
```

**Defaults**: nothing loaded: structure commands listed greyed "Nothing is loaded." (EC-6); a failed run keeps the
sentence with the error (EC-8). Narrow: full width, the form below. **Mock**: `Mocks/Commands` (a flat sentence, its own
form, non-flat params, a blocked command, a failed run, a prefix).

### Help (optional)

Basics (load, select, focus, commands, undo), the command keys with Change keys mode (record, clear, reset, give a key,
conflicts listed), the canvas bindings (F-CMD-12 to F-CMD-14). **Mock**: `Mocks/Help` (a conflict, remapping).

### History and Log (optional)

History (F-HIST-1 to F-HIST-5): steps newest first (origin icon, what it targeted and changed), Undo and Redo with what
they do, undone steps struck through, "Too old to undo", the large-scene notice; Log (F-LOG-1): every message with its
detail, filters (All, Messages, per source, Problems), a text filter; both virtual. Through `@molstar/ui`'s history and
log views over `plugin.models.history`, `plugin.models.log`. **Defaults**: empty: "Nothing has happened yet."; the Log
alone when History is left out. **Mock**: `Mocks/History`.

### Sequence band (optional with the sequence feature)

The Seq\* viewer as a pane above the canvas: the followed structure's sequence in Tracks or Text, linked to hover,
selection and focus (F-SEQ-1 to F-SEQ-7); the Sequence node in Scene and its inspector (tracks, style, letters, chains);
a toolbar item (None, Text, Tracks, Edit in Scene). The band is only the sequences, on the canvas's background: the
complex as a SeqViewSpec lays it out (every chain the inspector's Chains shows, one block a chain, named by its chain
id), no head and no controls of its own; what it shows (style, letters, chains, tracks) is set in the Sequence node's
inspector, so the canvas stays clean (the author: "perhaps should have the sequence section in scene instead for these
controls to keep the view as clean as possible"). Binds Seq\*'s viewer through the plugin's sequence adapter; its
edits on the one undo stack (F-HIST-2). **Defaults**: no polymer: no band (EC-44); chains set to none: no band until one
is shown (EC-124); past the size gate whole chains light (EC-125). **Mock**: `Mocks/Sequence` (follow, Text and Tracks,
hidden tracks hint).

### State tree (optional, expert, a page)

The plugin's cells as a virtual tree with updates and actions per cell (F-TREE-1). Off the default rail; opened by its
command. **Mock**: `Mocks/State tree` (batch 2: the page, a cell's form, an update, a failed cell).

### Extensions' places

Where an extension's UI goes is [extensions.md](extensions.md)'s one place list; the views above offer them: Home
import, Scene rows, inspector sections, the **stage pane** (in the panel's place, or floating), cards (in the panel's
place), the **canvas overlay** (corners), **tool modes** (the toolbar), the **atom menu**'s rows, Selection and Export
sections, Settings sections, conditional rail tabs, toolbar items, command prefixes, sequence tracks, editors and label
lines.

### Parts a custom UI can mount alone

A host that builds its own UI still wants some of ours: each of these is an export of `@molstar/struct-viewer`, mounted
on any element with the plugin and its own small context, no shell needed.

| Part                                             | Export                                                   | Mounts with             |
| ------------------------------------------------ | -------------------------------------------------------- | ----------------------- |
| the scene tree (rows, eyes, menus)               | `mountSceneTree(plugin, element, { filter? })`           | the scene model         |
| the inspector's form for a node                  | `mountInspector(plugin, element, { node })`              | the editor registry     |
| the theme picker ("Color by" with painted tiles) | `mountThemePicker(plugin, element, { target, onPick? })` | themes, previews        |
| the type strip ("Show as")                       | `mountTypeStrip(plugin, element, { target })`            | representation registry |
| the sequence band                                | `mountSequenceBand(plugin, element)`                     | the `sequence` feature  |
| the command menu                                 | `mountCommandMenu(plugin, element)`                      | `@molstar/ui`'s menu    |
| the image export section                         | `mountImageExport(plugin, element, { view? })`           | the image path          |

Each takes the viewer's editor registry and theme from `createStructViewer`'s spec when there is one, else the defaults;
each returns `dispose()`.

### A custom panel in 50 lines

The mock a host writes against the public surface only (models as `ReadonlyState`, one `Target` shape, typed results):

```ts
import { createStructPlugin, DefaultStructPluginSpec, type Target } from '@molstar/struct-plugin';
import { domPorts, domCanvasHost, mountThemePicker } from '@molstar/struct-viewer';
import { watch } from '@molstar/core/reactive';

const plugin = await createStructPlugin(DefaultStructPluginSpec(), domPorts());
await plugin.attachCanvas(domCanvasHost(canvasEl));              // before the first load (plugin-context.md)
const r = await plugin.api.data.loadEntry({ source: 'pdb', ids: ['1cbs'] });
if (!r.ok) showError(r.message);                                  // typed: r.value.structures on success

// One way to read state: a model is a ReadonlyState; `watch` calls back now and on change.
const structure = r.ok ? r.value.structures[0] : undefined;
watch(plugin.models.scene.facts(structure!), (facts) => {          // chains, ligands, entities (scene-model.md)
  list.replaceChildren(...facts.chains.map((c) => row(c.label, { chain: c.id, structure: structure! })));
  ligands.replaceChildren(...facts.ligands.map((l) => row(l.label, { ligand: l.name, structure: structure! })));
});

// One target shape everywhere: commands, events and models take the same `Target`.
function row(label: string, select: Target['select'] & object) {
  const el = document.createElement('button');
  el.textContent = label;
  const target: Target = { structure: select.structure, select };
  el.onclick = () => plugin.commands.run('selection.set', { target });
  el.onmouseenter = () => plugin.commands.run('hover.set', { target });
  el.onmouseleave = () => plugin.commands.run('hover.clear');
  return el;
}
watch(plugin.models.selection.summary, (s) => (summary.textContent = s.label));
plugin.on('click', (e) => e.target && plugin.commands.run('focus.set', { target: e.target }), { surface: 'canvas' });

// One default part, alone.
mountThemePicker(plugin, pickerEl, { target: { selection: true } });
```

**Mock**: `Struct*/Viewer/Viewer/Custom UI` (this panel beside the canvas, with the theme picker; its twin runs it
headless with `testStructPlugin()`).

## Defaults

Each view above has its Defaults (empty, crowded, narrow, dark) and its mock. Every mock is played at 1440 × 900 and
1280 × 800 desktop, 390 × 844 compact, 844 × 390 landscape phone, light and dark, with the fake data of
`@molstar/struct-storybook`'s fixtures (1CBS, 4HHB, a mesoscale summary, an NMR ensemble, a map with two levels).

**Mock**: `Struct*/Viewer/Design/Mocks/Shell` (the whole layout with the views above as stand-ins: rail, sheet, cards in
the panel's place, the stage pane in the panel's place and floating, pages, band) and one story per view as named.
Besides the views, the gate plays **task mocks** (review 1): `Mocks/Tasks/Open an entry`, `Color a chain`,
`Ligand surroundings`, `Measure`, `Make a figure`, `Save and share` (each the steps of ux-principles.md's Core tasks,
timed), `Mocks/Tasks/Recover` (a lost selection restored, a camera stepped back), `Mocks/Touch` (selection without
modifiers, the atom menu by long press), `Mocks/Keyboard only` (every core task without a pointer).

**Batches.** Batch 1 (played): Shell, Scene and Inspector, Selection, Commands, Export, Stage pane. Batch 2: State tree,
Home and drop, Presets, Snapshots and Story, Settings and canvas look, History, Help and keys, Sequence band, Volume,
Trajectory, Measurements, Extension places; then the task, touch and keyboard-only mocks. Every mock follows
[ux-principles.md](ux-principles.md)'s Visual language and its checks. **Precedent**: `@molstar/ui`'s shell stories for
the layout.

## Configuration

| Item                                                     | Default                                                                                                                                             | Why                                                                                    | Alternatives                                            |
| -------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------- | ------------------------------------------------------- |
| `viewerSpec.panels`                                      | Home, Scene, Selection, Snapshots; History, Settings, Help in the foot                                                                              | the work at the top, the app at the bottom                                             | any subset, order, dock                                 |
| `viewerSpec.toolbar`                                     | one pill: spin, mode (with the picking level) · camera, expand · illumination, canvas settings · more (export, Measure, XR (auto), features' items) | the tools a person reaches for over the canvas, compact                                | per item off, added, or moved between the pill and More |
| `viewerSpec.slots`                                       | the built-ins, then extensions' by order                                                                                                            | one place per kind of task                                                             | any subset                                              |
| `viewerSpec.home.atStart`                                | when nothing is loaded and the host loads nothing                                                                                                   | an empty viewer says what to do                                                        | never, always                                           |
| `viewerSpec.layout.mode`                                 | `auto` (compact under the widths below)                                                                                                             | the shell's                                                                            | `desktop`, `compact`, `embedded`                        |
| `viewerSpec.layout.compactBelowPx`                       | 720 (of the viewer's own width)                                                                                                                     | the shell's rule for the bottom sheet                                                  | any                                                     |
| `viewerSpec.layout.compactBelowHeightPx`                 | 480 (of the viewer's height)                                                                                                                        | a landscape phone is compact too: a side sheet                                         | any                                                     |
| `viewerSpec.layout.cornerRowBelowPx`                     | 560 (stage width)                                                                                                                                   | under it the corner takes its own row                                                  | any                                                     |
| `viewerSpec.layout.sheet.height`                         | min(45 %, 420 px)                                                                                                                                   | the canvas stays visible over the sheet                                                | any                                                     |
| `viewerSpec.stateTree.onRail`                            | off (a page by its command)                                                                                                                         | expert words                                                                           | on                                                      |
| `viewerSpec.sequence.style`                              | Tracks, when the followed structure has polymers                                                                                                    | the most-used view of a protein                                                        | Text, none                                              |
| `viewerSpec.scene.showAllAfter`                          | 8 children                                                                                                                                          | a long list shows its first eight and "Show all (N)"                                   | any count                                               |
| `viewerSpec.inspector.commonTypes`                       | cartoon, ball & stick, spacefill, molecular surface, putty                                                                                          | the type strip's shortcuts: the types most picked; every type stays in the Type select | any list (an extension's type too); empty: no strip     |
| `viewerSpec.inspector.commonThemes`                      | chain ID, element symbol, secondary structure, hydrophobicity, uniform                                                                              | the swatches' shortcuts; every theme stays in the Color theme select                   | any list; empty: no swatches                            |
| `viewerSpec.selection.namedStructures`                   | 3                                                                                                                                                   | the summary names the first three structures, counts the rest                          | any                                                     |
| `viewerSpec.export.frame.restMs`                         | 250 ms                                                                                                                                              | the frame overlay and Auto crop wait for a rest                                        | any                                                     |
| `viewerSpec.export.output`                               | Image (the last choice kept)                                                                                                                        | the common case                                                                        | Animation when composed                                 |
| `viewerSpec.selection.oneOpen`                           | on (one action section open at a time)                                                                                                              | the panel stays short                                                                  | off                                                     |
| `viewerSpec.export.image.default`                        | Viewport, PNG, auto-crop                                                                                                                            | what is on screen                                                                      | any preset                                              |
| `config.export.image.maxPixels` ([canvas.md](canvas.md)) | 8,192² (256 MB as RGBA)                                                                                                                             | memory; past the device's limit by tiling                                              | a host's; per call                                      |
| `config.export.image.dpi`                                | 300                                                                                                                                                 | a print size's default resolution                                                      | any; per call                                           |
| `viewerSpec.settings.debounceMs`                         | 150 ms                                                                                                                                              | a settings edit is one step, not one per keystroke                                     | any                                                     |
| `config.snapshots.playDelayMs`                           | 1,500 ms                                                                                                                                            | a story reads at that pace (F-SNAP-3)                                                  | per list or per snapshot; per call (`snapshot.play`)    |

## Rejected alternatives

- **A left panel for the tree and a right one for settings** (two columns): rejected; one panel at a time with the
  inspector below the tree keeps the canvas wide, and the shell can still dock a second group where a host wants it.
- **The selection tools as a floating toolbox on the canvas**: rejected; the selection bar holds the frequent three, the
  rest are sections in Selection.
- **A modal export dialog**: rejected; the export card keeps the canvas live so the preview follows the scene.

## Consequences

- `@molstar/ui` additions proposed in `packages.md`: the tree view (virtual rows with eye, menu, Show all, lazy
  children, search filter), the grouped selectable list (layers, measurements, superposed, snapshots), a params form
  taking custom editors and non-flat params in the palette, a toast with an action, a per-element drop target, the
  export preview card's crop box.
- `@molstar/struct-plugin` exposes every model these views bind (`scene`, `selection`, `focus`, `hover`, `camera`,
  `snapshots`, `session`, `history`, `log`, `tasks`, `settings`) and every command they run.
- `storybook.md`: the mocks above under `Struct*/Viewer/Design/Mocks/`, one story per view and state.
- The edge cases cited per view are each named by a test of that view when built.

## Tensions

- **One panel at a time vs Scene and Selection together.** Editing a component from the selection means switching tabs;
  the selection bar's menu and the inspector's "Make a component" answer most of it. A host can dock Selection as its
  own group. Revisit at the novice pass.
- **The export card's width.** A preview at the panel's width (about 340 px) is small for a crop; the card may widen
  while it shows. Settled by the mock.

## Self-check

The claim: every view is thin, so a host's UI over the same plugin behaves the same. Negated: a view holds state the
plugin lacks. The negated world explains what must move into the plugin: the export preview's settings (kept by
`export.image`'s params, the preview is view-only), the tree's expanded nodes and search (view state, deliberately not
the plugin's), the inspector's in-flight edit (view state). Each is listed as view state in its view's spec section;
everything else is a model.

## In the specs

| Decision                               | Where                |
| -------------------------------------- | -------------------- |
| the shell layout and the views' places | viewer › Layout      |
| each view's models and commands        | viewer › Views       |
| views as spec entries                  | viewer › Composition |
| the models the views bind              | plugin › Models      |
