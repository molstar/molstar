# Extensions: a plugin part and a viewer part, placed in a fixed set of places

## Intent

Mol\*'s extensions (`packages/extensions/*`) add formats, representations, themes, properties, analyses, exports and
panels. Each that a person sees gets a Struct\* entry: a **plugin part** (commands, models, registry entries, formats,
session translators; headless) and a **viewer part** (its views, placed in one of a fixed set of places in the default
UI). A host composing its own UI takes the plugin part and writes its own views; a minimal composition takes neither
(F-COMPOSE-2). Every control an extension shows calls one of its commands (F-API-2), so every click is one undo step and
every action is reachable from the palette and from a host.

This design says how an extension plugs in, the places it may use (each a contract with its edge cases), and, for each
supported extension, what it adds and where. **In the first version**: every planned extension below; those with no UI
today (interactions, tunnels, connections, volume and segmentation with meshes) in a late slice of their own; volume
tools, molecular orbitals and the ligand editor deferred (Deferred, below).

## Precedents

- Mol\*'s plugin behaviors and registry entries (custom properties, representations, themes, format providers): taken as
  what the plugin part registers on the wrapped engine, through one hook; not taken, an extension reaching the engine
  from anywhere else.
- Seq\*'s viewer extensions (`defineViewerExtension`: an extension is data the spec lists, its parts registered by the
  viewer): taken as the shape of the entry.
- Editors with extension points (a code editor's contributions: commands, menus, views in named containers, activated
  lazily on first use): taken, the fixed set of places and lazy activation from a declared stub; not taken, arbitrary
  places (an extension never draws outside its place).

## Decision

### Two entries

- An extension package exports `./struct-plugin` (`src/struct-plugin.ts`) and `./struct-viewer`
  (`src/struct-viewer.tsx`). The first exports a `StructExtension` plugin part; the second its viewer part. The viewer
  part imports the plugin part's models and command ids only; never the engine, never another extension.
- A composition lists them in its specs: `createStructPlugin({ features, extensions: [Anvil, …] })` and
  `createStructViewer(plugin, element, { extensions: [AnvilViews, …] })`. A viewer part whose plugin part is missing
  fails creation, naming it (EC-221).

```ts
import type { ReactiveModel } from '@molstar/core/reactive';
import type { PlaceContext } from '../api/index.js';
import {
  type PluginRegistryEntry,
  type Ref,
  type SessionKind,
  type StructCommand,
  type StructExtension,
  type StructFeatureContext,
  type StructViewerExtension,
  sceneOtherRow,
  type V5Translator,
} from '../api/index.js';
import type { ViewRenderer } from '@molstar/ui/dom';

interface MembraneModel extends ReactiveModel {
  applies(structure: Ref): boolean;
}

declare const anvilShow: StructCommand;
declare const anvilHide: StructCommand;
declare const anvilFit: StructCommand;
declare const anvilLook: StructCommand;
declare const anvilInfo: StructCommand;
declare function createMembraneModel(ctx: StructFeatureContext): MembraneModel;
declare const AnvilProperty: PluginRegistryEntry;
declare const MembraneRepresentation: PluginRegistryEntry;
declare const MembranePreset: PluginRegistryEntry;
declare const AnvilMembraneKind: SessionKind;
declare const translateMembrane: V5Translator;
declare const MembraneRow: ViewRenderer<PlaceContext & { structure: Ref }>;

// @molstar/anvil/struct-plugin
export const Anvil: StructExtension = {
  id: 'anvil',
  title: 'Membrane orientation',
  commands: (_ctx) => [anvilShow, anvilHide, anvilFit, anvilLook, anvilInfo], // `anvil.show`, `anvil.fit`, …
  models: (ctx) => ({ membrane: createMembraneModel(ctx) }),
  engine: { registry: [AnvilProperty, MembraneRepresentation, MembranePreset] },
  session: { kinds: [AnvilMembraneKind], translate: [translateMembrane] },
};

// @molstar/anvil/struct-viewer
export const AnvilViews: StructViewerExtension = {
  id: 'anvil',
  places: [
    sceneOtherRow<{ membrane: MembraneModel }>({
      id: 'anvil.row.membrane',
      label: 'Membrane',
      when: (s) => s.models.membrane.applies(s.structure),
      view: MembraneRow,
    }),
  ],
};
```

Compiled in the storybook package's `packages/struct/storybook/src/_stories/design/code/examples/extensions.ts`.

### Lazy loading

- An extension may be lazy: its stub (part of the eager bundle) declares its id, command ids with their titles,
  params' shapes and (optionally) effects (a menu pick then opens the form, and an effect makes a menu or key run one
  run with one outcome), the formats it owns, its session kinds and v5 transformer ids, its behaviors' ids and labels, and
  each place with its `when` predicate and label (a viewer part's in `LazyStructViewerExtension.stub.places`: its Scene
  other rows so far). First use (a command, a file of its format, a session node of its kind, a place shown and opened)
  loads it, checks it against the stub, and replays the call (F-COMPOSE-5).
- Failure is all or nothing: the stub is put back, a status error says why, the place shows a Retry, a later call
  retries (EC-220). A stub's place never draws anything but its label, a placeholder and Retry.
- A stub costs at most 2 kB of the app's start; past it the stub trims, or the author raises the allowance, named in
  the raise's commit. Why: three unplanned start raises in slice-3. Raised: Model Archive 3.2 kB (the author,
  2026-11-29: "Yes, raise it"; three commands, two presets, two themes, the track, four places and its glyph).
- A stub's preset may run the part's commands after its nodes (`after`; applying it loads the part) and may be offered
  narrower than it applies (`offered`). Preset ids take no dot (`ext:<name>`); a renamed one keeps its earlier ids as
  `aliases`.

### The engine hook

- `engine` (declarative registry entries) and `engineHook?(ctx)` (the imperative rest) are the only ways an extension
  reaches the wrapped engine: it registers engine behaviors, custom properties, representations, themes, transforms and format
  providers there. It runs once, at creation or on lazy load, and its registrations are undone on disposal. The list of
  extensions with a hook is the list of what must move when the engine is replaced piece by piece
  ([plugin-context.md](plugin-context.md)).

### Behaviors

- What an extension does on its own is a behavior ([composition.md](composition.md), Behaviors), never a subscription
  in its `init`: listed in its `behaviors`, or registered through its context (`ctx.behaviors.register`, its own ids
  only), ids `<extension>.behavior.<name>`, unregistered with it. A host switches, patches, removes or replaces them by
  id as it does the built-ins'.

### Sessions

- An extension's nodes in the session tree have kinds in its namespace (`anvil:membrane`), described by its plugin part;
  a session naming a kind loads the owning lazy extension first, and a kind with no owner is reported, its subtree left
  out, the rest opened (EC-140, EC-160).
- An extension translates its own v5 transformer ids (`session.translate`, by id); an id with no translator is dropped
  with one issue for all its nodes (EC-160).

### Commands

- Every action is a command, `<extension>.<verb>` (`anvil.fit`, `pae.fetch`, `zenodo.list`). A control calls it; a host
  calls it; the palette lists it. Exports and fetches of information (`*.info`, `zenodo.list`) are not undo steps;
  everything that changes the scene is one.
- A command with parameters that need a view of their own (a color map editor, an orbital picker) supplies an editor
  (the place "Editor" below; the one registry of commands.md); without it, the params form shows the parameter with its
  generic control (EC-1, EC-250).
- **Reads**: every fetch goes through the plugin's asset manager and so through the read policy (security.md). An
  extension whose reads today bypass the manager (a validation report, a service fetched directly) is listed in its
  section below with "reads moved onto the manager in its lane"; until then its fetches are refused for `url` and `file`
  origins with the reason (EC-344).
- **The extension context** (the author, 2026-11-29, as recommended): `commands` (run, group, registered: not the
  whole command manager) and `checkpoint.add` (an undo level for state outside the tree); a stub's `prefixes` (a
  command menu prefix is a declared place); the files dispatcher sends a script to its format's command; `@molstar/ui`'s
  `CommandMenuPrefix.changed`.
- **Wrapped presets** (the extensions' presets that build through the engine: membrane, quality, NtC, chemical
  components) apply for real as one undo step and have no hover preview (presets.md, A3).

### The places

One list of places. Each is a contract: what the extension gives (its **view type**: a `@molstar/ui/dom` view over the
plugin's models, given the place's context; `View<X>` below is `@molstar/ui/dom`'s `ViewRenderer<PlaceContext & X>`,
`PlaceContext` holding the plugin), what the default UI draws around it, its **lifecycle** (when it mounts and
unmounts), and the edge cases the place handles for every extension. A place outside this list is a change of the viewer
spec, asked for by an extension's design (composition.md, Closed places). The default UI's own parts are entries in the
same places (the viewer spec's `places`), spelled the same; the code's `place` is the name below in kebab case
(`'scene-other-row'`, `'atom-menu'`, `'selection-section'`). Every entry has an `id`, so an override reaches it
(composition.md, Parts have ids). The rail's tabs, the cards and the canvas toolbar's items are shown and ordered by
the viewer spec's `tabs`, `cards` and `toolbar` (lists of ids); every other place by the built-ins, then extensions'.
The six places marked _drafted_ (`selection-section`, `canvas-section`, `scene-row-part`, `summary-menu`, `node-menu`,
`canvas-toolbar`) are accepted as drafted (GATE 1, the author, 2026-11-25), each amended when slice 2 builds it.

| Place                                                              | The extension gives (view type)                                                                                                                                                                                                              | The default UI draws                                                                                                                                                                                                                   | Lifecycle                                                                                                                                                                                                                                                       | Example                                                              | Cases                                                                                                                                                                         |
| ------------------------------------------------------------------ | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| **Scene other row** (a row of a structure's "Other" group)         | `id`, `when(structure)` (a boolean, or a state followed), label, a reactive description line, an optional eye (its state and a command), an optional `opens` (the view it has elsewhere: a stage pane, a card, a panel section, by its open command, which may be async: fetch, then open; its title), a folded body (`View<{ structure }>`, with a debounced `edit`), an optional compact body (`compact`: `View<{ structure }>` with `edit`), one row high, under its row in the tree | the row with eye, label and line, busy while its command runs (an async `opens` until it settles); with `opens`, an Open button on the row (`panel-right`, the icon of whatever opens a view; the row's own icon is the extension's) and Enter or double-click running it; picked, its inspector: the row, the fold holding the body (a tree row is one row high), and the primary action "Open the PAE plot"; the compact body under the row whenever the row shows (the row does not open and keeps its icon; folded with the Other group), its controls' presses its own, never empty | mounted while its structure is and `when` holds; the body only while picked and unfolded; the compact body while drawn, its `edit` wait shared with the body's per row and command | Membrane, Assembly symmetry, PAE, Interactions, Connections, Tunnels | not shown when `when` is false (EC-222); re-asked when outside state changes (EC-40); a pending edit cancelled when the structure goes or the body folds (EC-224); long labels cut |
| **Inspector section**                                              | `when(node)`, a title, `View<{ node }>`                                                                                                                                                                                                      | a folded section of the picked node's inspector                                                                                                                                                                                        | while that node is picked                                                                                                                                                                                                                                       | G3D resolution, charge set                                           | a node changed elsewhere while edited (EC-42)                                                                                                                                 |
| **Stage pane** (in the panel's place, or floating; A4 as revised)  | a title, an icon, `View<{ view, structure }>` (the structure it is about, its picker's choice), `when(plugin)`                                                                                                                              | the pane in the rightmost panel's place (as a card, with Back to the panel; its title only with one pane, the tab strip from two), or popped out floating over the canvas (movable, resizable, the canvas live behind it, on top until closed); the sheet over the canvas when compact, the structure visible above; never a third column | while open; opened from its scene other row's Open (the row that holds its data), its toolbar button or its command ("Open the PAE plot" in the command menu), by `view.open`, `view.pop-out`, `view.dock`, `view.close`; closed by the person or when `when` turns false; docked or floating and the floating box kept per pane | PAE plot, Ramachandran, RMSD over frames                             | a large matrix as an image, pointer events once a frame (EC-225); the person's selection changed only by a click on a cell (an act, with Restore), never by hover or drag (EC-226); its crosshair is `hover.set`, its marks `highlight.mark` owned by the pane, cleared when it closes, kept across tabs; a failed fetch keeps the pane's offer, the failure in the status line; a floating pane kept inside the stage (EC-359) |
| **Card** (one short task, in the panel's place, A4)                | a title, `View<{}>`, its command                                                                                                                                                                                                             | the card in the right panel's place with a title bar, Back and close; never floating                                                                                                                                                   | while open; Escape or Back returns to the panel                                                                                                                                                                                                                 | Export, Canvas, a "Fit membrane" form                                | one card at a time; at phone width a full sheet                                                                                                                               |
| **Canvas overlay** (a corner of the stage)                         | `View<{ view }>`, a corner, `when`                                                                                                                                                                                                           | a small overlay in that corner (legends, a scale bar), never over the center; stacked with the stage's own chrome                                                                                                                      | while `when` holds; hidden in the image export unless asked (the export's legend option)                                                                                                                                                                        | a color legend, a PAE scale                                          | two overlays in one corner stack; at narrow width only the first, the rest behind a button                                                                                    |
| **Tool mode** (claims canvas clicks)                               | a tool id, its cursor, `onPick(target)` handlers, a hint line, a toolbar button                                                                                                                                                              | the toolbar button (pressed while active), the hint over the canvas, Escape ends it                                                                                                                                                    | from `tool.set` to `tool.clear`, Escape, or another tool                                                                                                                                                                                                        | Measure (built in), a polygon mask, a picking tool                   | one tool at a time; a tool's clicks never change the selection (EC-345)                                                                                                       |
| **Atom menu rows**                                                 | rows with a label, `when(target)` and a command                                                                                                                                                                                              | rows in the atom menu (right-click, long press) under its heading row (the target's label), after the built-in ones                                                                                                                  | built when the menu opens                                                                                                                                                                                                                                       | "Show in PAE", "Charge details", "Validation for this residue"       | a row whose `when` throws is left out with a warning                                                                                                                          |
| **Export output** (a side of the export card's Image \| Animation) | a title, `View<{ frame }>` (the shared frame: size, crop), its command, its encoder's constraints (`{ evenSize?, alpha?, maxFrames? }`: an even size and no alpha for MP4, a frame cap) so the card refuses a request before Render | the output's options under the shared frame, and its footer (Render or Download, progress, Cancel)                                                                                                                                     | while the export card shows that output                                                                                                                                                                                                                         | Animation (the video export extension); Image is built in            | unavailable with a reason (EC-192, EC-196); one export at a time (EC-194, EC-197)                                                                                             |
| **Export section** (other exports)                                 | title, `View<{}>`, its command, whether it needs a canvas                                                                                                                                                                                    | a folded section of the export card under the outputs                                                                                                                                                                                  | while the export card is open                                                                                                                                                                                                                                   | Geometry, Models                                                     | as above                                                                                                                                                                      |
| **Home import section**                                            | title, `View<{}>`, its commands                                                                                                                                                                                                              | a section of Home's load area, folded unless the first                                                                                                                                                                                 | while Home is open                                                                                                                                                                                                                                              | Zenodo, Tunnels, Chemical component, Volume and segmentation         | a fetch: busy, then the result or an error naming the service (EC-223); untrusted text plain (EC-229)                                                                         |
| **Load option**                                                    | formats, a load form's extra fields                                                                                                                                                                                                          | the field in Home's forms, the format in the drop overlay                                                                                                                                                                              | always (from the stub when lazy)                                                                                                                                                                                                                                | G3D, JSON-CIF, scripts                                               | the format known only after the lazy load (EC-57)                                                                                                                             |
| **Conditional rail tab**                                           | `id`, icon, label (its own, the tab's tooltip), `rail` (`'head' \| 'strip' \| 'foot'`, default `strip`), `when(plugin)` (optional: without it the tab always shows), `View<{}>`, open on appearance                                                                                                    | the tab on the rail while `when` holds (always, without one)                                                                                                                                                                           | while `when` holds                                                                                                                                                                                                                                              | Kinemage, Console, Volume and segmentation                           | `when` false while open: the previous tab shows (EC-209); a kept layout keeps its place (EC-202)                                                                              |
| **Palette prefix**                                                 | a prefix, a row provider                                                                                                                                                                                                                     | the prefix's rows in the command menu                                                                                                                                                                                                  | while the menu is open                                                                                                                                                                                                                                          | `pymol `, `vmd `, `!`                                                | IME composing owns the keys; a failing line rolls back (EC-228)                                                                                                               |
| **Sequence track**                                                 | a Seq\* track provider, its legend, a coloring command                                                                                                                                                                                       | the track in the band, its menu and legend                                                                                                                                                                                             | while the band shows its structure                                                                                                                                                                                                                              | Confidence under the letters                                         | a provider that throws is left out with a warning (EC-123)                                                                                                                    |
| **Registry entries**                                               | representations, themes, presets, bond providers, background styles                                                                                                                                                                          | the entries in the shared pickers with their forms and legends                                                                                                                                                                         | while composed                                                                                                                                                                                                                                                  | NtC tube, quality themes, clashes                                    | a param with its own view needs an editor (next row) (EC-1); none: the generic form (EC-250)                                                                                  |
| **Description links and inline renderers**                         | `StructExtension.links` (a link key mapped to one of its commands), `StructViewerExtension.markdown` (an inline renderer for the image form)                                                                                                 | the link runs the command with origin `link` if it is safe; the renderer's node inline                                                                                                                                                 | while composed                                                                                                                                                                                                                                                  | any extension whose stories link to it                               | an engine Markdown extension without a link entry is text (EC-363); no renderer: the alt text (EC-365) ([markdown.md](markdown.md))                                           |
| **Editor** (commands.md, Parameter UI everywhere)                  | for a provider (`representation:<name>`, `color-theme:<name>`, `size-theme:<name>`, `volume-representation:<name>`, `custom-property:<name>`, `preset:<id>`): a quick view and/or an editor; for a format or type: a control                 | wherever those params are drawn (inspector, "Show as", "Color by", Style section, Settings, Options fold)                                                                                                                              | while a form draws that param                                                                                                                                                                                                                                   | the confidence legend; NtC classes; a charge set                     | an editor that throws: the generic form, with a warning (EC-250); a provider removed while open (EC-249)                                                                      |
| **Label line** (interaction.md)                                    | a `LabelProvider` (id, priority, group, `line`)                                                                                                                                                                                              | the hover label and Seq\*'s card                                                                                                                                                                                                       | per hover, lazily                                                                                                                                                                                                                                               | PDBe validation, SB-NCBR charge, G3D position, DNATCO class          | a provider that throws or overruns is skipped (EC-321); plain text                                                                                                            |
| **Settings section**                                               | title, `View<{}>`, `when`                                                                                                                                                                                                                    | a section of Settings                                                                                                                                                                                                                  | while Settings is open and `when` holds                                                                                                                                                                                                                         | Debug helpers                                                        | hidden unless `when`                                                                                                                                                          |
| **Selection and Canvas sections** · _drafted_                      | title, `View<{}>`                                                                                                                                                                                                                            | a folded section of the Selection tab or the Canvas card                                                                                                                                                                               | while that tab or card is open                                                                                                                                                                                                                                  | Measurements, Superposition, Clipping, Move (built in)               | as Settings section                                                                                                                                                           |
| **Scene row part** · _drafted_                                     | `when(node)`, `View<{ node }>`                                                                                                                                                                                                               | a part of the scene-tree rows `when` holds for: an eye, a badge, a value                                                                                                                                                               | while the row is drawn                                                                                                                                                                                                                                          | the built-in eye and facts                                           | long values cut                                                                                                                                                               |
| **Summary menu rows** (the selection bar's summary) · _drafted_    | rows with a label, `when(target)` and a command                                                                                                                                                                                              | rows in the selection summary's menu ("12 residues ▾", views.md), before More in Selection                                                                                                                                            | built when the menu opens                                                                                                                                                                                                                                       | "Show in PAE"                                                        | as Atom menu rows                                                                                                                                                             |
| **Node menu rows** · _drafted_                                     | rows with a label, `when(node)` and a command                                                                                                                                                                                                | rows of a node's menu, after the built-in ones                                                                                                                                                                                         | built when the menu opens                                                                                                                                                                                                                                       | "Open the PAE plot" on a structure                                   | as Atom menu rows                                                                                                                                                             |
| **Canvas toolbar** · _drafted_                                     | an item: a `command` with a face, a `menu` of commands, or its own `View<{}>` (optional); its own icon (a glyph, `IconRef`: never `panel-right`, which is the open and dock affordance, not an identity); its `group` (hairlines in the pill) and `where` (`pill`, default, or `more`)                                                                       | the item in the canvas toolbar, in the pill or under More                                                                                                                                                                              | while composed                                                                                                                                                                                                                                                  | a stage pane's toolbar button (PAE)                                  | folds under More at narrow width                                                                                                                                              |

An extension may use several places (PAE: a stage pane with its toolbar button (in the panel's place or floating), a
scene other row, a sequence track, a canvas overlay for its scale, atom menu rows).

### The supported extensions

Status is the features list's; ids cite it. Each mock is `Struct*/Extensions/<Name>/Mock`.

#### Anvil (membrane orientation) — planned, F-EXT-ANVIL-1

- **Adds**: a computed membrane (center, normal, thickness), its representation (planes, rims), a preset, a "Residues
  embedded in membrane" query.
- **Place**: scene other row "Membrane" under protein structures (chains of 15 residues or more).
- **UI**: eye shows the planes; line "30.2 Å thick" / Off; body: Planes, Rims, Dashed rims, Opacity (one step at
  release); "Fit…" opens the algorithm's settings as a command form; a note that it is computed locally; busy while
  computing.
- **Mock**: `Struct*/Extensions/Anvil/Mock`.

#### Assembly symmetry — built, F-EXT-SYMM-1

- **Adds**: symmetry annotations of PDB assemblies (fetched), axes representation, cluster color theme, preset.
- **Place**: scene other row "Assembly symmetry" under PDB assemblies.
- **UI**: eye shows the axes; line "C2 axes" / "3 symmetries" / "From RCSB PDB"; body: a symmetry select (C1 left out;
  `D3 · global · A3B3`), Color by cluster; a hint before the fetch, an empty state "RCSB PDB lists no symmetry but C1";
  busy and error naming the service (EC-223).
- **Reads**: on the asset manager (the run's, judged by its origin); EC-344 lifted.
- **Built**: both entries lazy; the package's `_spec`.

#### Backgrounds — planned, F-EXT-BG-1

- **Adds**: background styles (radial gradient, an image, a skybox) with lightness, saturation, opacity, blur.
- **Place**: registry entries in Canvas settings' background choice.
- **UI**: a gallery of styles with thumbnails; the image parameters below.
- **Mock**: `Struct*/Extensions/Backgrounds/Mock`.

#### Bond orders — planned, F-EXT-BOND-1

- **Adds**: a bonds provider "Bond order perception", modes auto and force.
- **Place**: registry entry in a structure's Bonds field (inspector).
- **UI**: the provider in the select, the mode with a one-line description; busy on large structures.
- **Mock**: none (a field of the inspector mock).

#### Command language (PyMOL and VMD) — built, F-EXT-CMDL-1 … 3

- **Adds**: two dialects compiled to the plugin's commands, `script.run` (a submission is one step, all or nothing),
  script files, a VMD look preset.
- **Places**: a Console rail tab (always: no `when`; its tooltip "Console"); palette prefixes `pymol `, `vmd `, `!`; load
  option for `.pml`, `.tcl`, `.vmd` (a script from Open files opens the Console with it in the composer).
- **UI**: transcript entries (status, dialect, the command, time, output lines with hints, wrapping when an error,
  edit and run again), a one-line empty state with examples, a composer (`ViewToolbar` with its growing multi-line
  field, the focus kept when it grows) with the live line "Enter will …", completions (Up/Down/Tab/Enter/Esc; Mod+I the
  full list), history, Shift+Enter newline, file drop (a dropped script's files as chips in the composer until Enter).
  Enter on a line whose live line is an error keeps the line and runs nothing. A console run posts no toast (the
  transcript says it); the command menu's runs are not in the transcript. The dialect switch, Clear and Import are the
  Console's view state, not commands. Compact: the composer and the last entry.
- **Details** (from the deleted mock; the author, 2026-11-27: "Keep them"): the tab's label "PyMOL / VMD console" (the mock's; "Console" alone
  reads as a log); empty: one muted line, then the dialect's lines under "Examples" as options (a press puts the line
  in the field, nothing runs; PyMOL | VMD swaps them and the placeholder); the live line, while the field is empty,
  says the keys ("Enter runs", Shift+Enter, Tab, ⌘I, ↑ ↓); Run greyed with its reason, Clear greyed "Nothing to
  clear"; a completion card above the field (the usage of the command typed, "color color, selection", then the
  options, a color's swatch trailing), the field and the live line never moving as it opens; ↑ ↓ walk the history
  while no card is open; the field grows a line at a time from two to eight, then scrolls; a script with several
  errors says them all before anything runs, a runtime failure names its line and says the lines before were undone;
  the drop overlay's words ".pml, .tcl, .vmd open in the Console"; in the menu, `!` with no default dialect offers
  "Read ! as PyMOL" and "Read ! as VMD", its last row the other dialect, a line that does not read an error row that
  keeps the menu open, "?" lists the prefixes; at 180 px the dialect strip keeps both words.
- **Mock**: deleted with the fake plugin (slice 2): this section is the design; the places it played are in
  `Viewer/Places`.

#### Debug helpers — planned, F-EXT-DEBUG-1

- **Adds**: developer overlays (bounding spheres, clip shapes, normals, edges).
- **Place**: Settings section, shown only in debug mode.
- **UI**: eight checkboxes, off.
- **Mock**: none (a section of the settings mock).

#### DNATCO (NtC annotations) — planned, F-EXT-DNATCO-1

- **Adds**: confal pyramids and NtC tube representations, NtC color themes, presets, hover text.
- **Place**: registry entries; an annotation in the scene's annotations (F-ANNOT-1) when the structure carries it.
- **UI**: the theme's per-class color map editor (a field view) and its legend of classes.
- **Mock**: `Struct*/Extensions/DNATCO/Mock` (the color map field and legend).

#### G3D (genome models) — planned, F-EXT-G3D-1

- **Adds**: the `.g3d` format, a trajectory per resolution, haplotype components, genomic position in hover labels.
- **Places**: load option; inspector section "Resolution" on the model.
- **UI**: a resolution select; haplotypes as ordinary components.
- **Reads**: on the run's asset manager (the AlphaFold DB API and file, Model Archive's associated file), judged by the
  run's origin (EC-344 lifted); the package's `_spec` › Plugin part.
- **Mock**: none (a section of the inspector mock).

#### Geometry export — planned, F-EXT-GEO-1

- **Adds**: `geometry.export` (GLB, STL, OBJ, USDZ; visible objects only).
- **Place**: export section "Geometry".
- **UI**: format select with what each keeps, file name, Download with progress "Exporting object 3/12" and Cancel;
  `blocked` with nothing shown or no canvas (EC-196, EC-192).
- **Mock**: `Struct*/Extensions/Geometry export/Mock`.

#### Interactions — planned, F-EXT-INTER-1

- **Adds**: computed non-covalent contacts and custom interactions, an interactions shape with per-kind styles.
- **Place**: scene other row "Interactions" under structures; inspector section for its settings.
- **UI**: kinds (multi-select), style per kind (color, size, dashed, arrow), thresholds, Compute with progress, counts
  per kind with an eye each; an explicit "No interactions found".
- **Mock**: `Struct*/Extensions/Interactions/Mock`.

#### JSON-CIF — planned, F-EXT-JSONCIF-1; ligand editor deferred, F-EXT-JSONCIF-2

- **Adds**: the JSON-CIF format.
- **Place**: load option.
- **UI**: none beyond the format.

#### Kinemage — planned, F-EXT-KIN-1

- **Adds**: the `.kin` format and its graphics; views, frames, masters, groups.
- **Place**: conditional rail tab "Kinemage" while one is loaded, opened when one loads.
- **UI**: "Next frame" (a menu when several sequences), a tree: kinemage, Views (click applies), Frames, Masters, groups
  and subgroups with eyes; empty state "No kinemage is loaded. Open a .kin file."; each control one step.
- **Mock**: `Struct*/Extensions/Kinemage/Mock`.

#### Meshes (mesh streaming) — planned, F-EXT-MESH-1

- **Adds**: streamed segment meshes with Off, Select, All and detail levels.
- **Place**: inside the Volume and segmentation tab.
- **UI**: mode, detail sliders, the segment list (shared with volume and segmentation).
- **Reads**: on the run's asset manager (the AlphaFold DB API and file, Model Archive's associated file), judged by the
  run's origin (EC-344 lifted); the package's `_spec` › Plugin part.
- **Mock**: part of `Struct*/Extensions/Volume and segmentation/Mock`.

#### Model Archive (quality, PAE) — built, F-EXT-MA-1 … 4

- **Adds**: confidence and QMEAN themes, an automatic quality preset, a confidence sequence track, PAE read or fetched.
- **Places**: registry entries (the confidence theme with its fixed bands as its quick view and legend; QMEAN; no PAE
  color theme: the PAE is the pane's); sequence track; stage pane "Predicted aligned error" with a toolbar button;
  scene other row "PAE" (Open, `panel-right`); atom menu row "Show in PAE".
- **UI**: the pane: a structure picker listing the structures that have or can fetch a PAE, the heat map with its
  diagonal, axes and a ticked scale (the extension's own until a second plot needs them in `@molstar/ui`), chain bands,
  confidence strips with a toggle (`pae.set-strips { on }`); the crosshair is `hover.set` (both residues lit in 3D and
  the sequence); a click on a cell selects the pair (an act, with Restore); a dragged box marks both ranges in two tones
  (the aligned and the scored range, `highlight.mark { owner: 'pae', target, tone }`, the rest dimmed) with the mean
  error, moved and resized by its edges, cleared by its ✕, with **Select** beside the clear; keys in the focused plot (a
  cell cursor on the arrows, Shift+arrows grow a box, Enter selects the pair) in its slice. An empty state with "Fetch
  PAE (AlphaFold DB)"; a fetch the read policy refuses disables Open and Fetch with the reason in the tooltip; after a
  failed fetch the offer stays as before, the failure in the status line. The row's line "149 residues · 2 chains" /
  "Not loaded · AlphaFold DB"; the button while a model has or can fetch one. `pae.show { structure, target? }` opens
  the pane (the picker and the atom menu row). Confidence keeps its fixed bands (cut-offs later).
- **Reads**: on the run's asset manager (the AlphaFold DB API and file, Model Archive's associated file), judged by the
  run's origin (EC-344 lifted); the package's `_spec` › Plugin part.
- **Details** (from the deleted mock; the author, 2026-11-27: "Keep them"): the pair line "A 12 · B 40 · 3.2 Å" (highlight written only when
  the cell changes); the axes by chain letter with residue numbers every 20 and a longer tick where a chain starts; the
  box's aligned range yellow and its scored range orange (its outline and left-axis range yellow, its top-axis range and
  diagonal orange), its handles at corners and edges' middles with resize cursors, its summary ("Aligned A 47–89",
  the scored range, the mean error) under the scale so nothing above the plot moves; one structure: no picker; the
  fetch's busy row "Fetching the PAE from AlphaFold DB…", the row's line "Fetching from AlphaFold DB…" with a spinner
  in Open's place; the inspector's primary action "Fetch PAE (AlphaFold DB)", once loaded "Open the PAE plot"; the
  toolbar button (the PAE glyph, tooltip "Predicted aligned error"; the same glyph on the pane, the row and the atom menu row) pressed while the pane is open, shown before a
  fetch for a model that can fetch one; a failed fetch's message "Could not fetch the PAE of <id>: AlphaFold DB did not
  answer." with Retry; floating at 420 × 420 the plot is about 170 px, the rest scrolls.
- **Mock**: deleted with the fake plugin (slice 2): this section is the design; the places it played (a stage pane
  docked and floating, two panes, narrow) are in `Viewer/Places`.

#### Model export — planned, F-EXT-MODEL-1

- **Adds**: `models.export` (mmCIF, BinaryCIF, PDB; only the selection; a ZIP for several).
- **Place**: export section "Models".
- **UI**: format, "Only the selection", the line "3 structures, as a ZIP", Download with progress; warnings of the PDB
  writer shown after; "Select atoms first", coarse models refused (EC-196).
- **Mock**: `Struct*/Extensions/Model export/Mock`.

#### PDBe — planned, F-EXT-PDBE-1

- **Adds**: the quality report theme (issue count or one issue) and hover text, preferred assembly, domains.
- **Places**: registry entries; annotations (F-ANNOT-1); the server URL in Settings (advanced).
- **UI**: the theme's params and legend; a tooltip toggle.
- **Mock**: none (the theme picker mock shows its legend).

#### RCSB (validation report) — planned, F-EXT-RCSB-1

- **Adds**: geometry quality, density fit and random coil themes, a clashes representation, presets, "Select residues
  with clashes".
- **Places**: registry entries; annotations; the report source (server or a file) in Settings.
- **UI**: legends; the clashes representation in the representation picker with its size; the command in the palette.
- **Reads**: on the run's asset manager (the AlphaFold DB API and file, Model Archive's associated file), judged by the
  run's origin (EC-344 lifted); the package's `_spec` › Plugin part.
- **Mock**: none (pickers).

#### SB NCBR (partial charges, tunnels) — planned, F-EXT-SBNCBR-1, 2

- **Adds**: the charge theme with a charge-set choice; tunnels from ChannelsDB or a URL.
- **Places**: registry entry and inspector section "Charges"; Home import section "Tunnels"; scene other row "Tunnels".
- **UI**: charge range, use range, charge-set select, a gradient legend, charges in the hover label; tunnels: a source
  form (PDB ids, UniProt accessions, a URL), a list (label, type, color, eye, focus), "ChannelsDB lists no tunnels".
- **Reads**: on the run's asset manager (the AlphaFold DB API and file, Model Archive's associated file), judged by the
  run's origin (EC-344 lifted); the package's `_spec` › Plugin part.
- **Mock**: `Struct*/Extensions/SB NCBR/Mock`.

#### Video export — built, F-EXT-VIDEO-1 (with F-EXPORT-10, F-ANIM-3, EC-309)

- **Adds** (plugin part, `@molstar/video-export-extension/struct-plugin`, lazy):
  - `video.export { animation, params?, length?, fps, format, quality, encoding?, name?, frame?, dryRun? }`: renders the
    animation frame by frame at `fps` on the held clock (below) and encodes it; an output (not a step, F-EXPORT-7),
    `holds: true`, cancellable by its signal only (no `video.cancel`: the task's Cancel and the footer's abort the run).
    `frame` is the shared frame's request (`size`, `crop`, `overlays`), default the export model's. Result
    `{ file, width, height, frames, seconds, bytes }`; the file goes to the files port. `dryRun` returns the plan
    (`{ width, height, frames, seconds, codec }`) or the refusal, as `export.image`'s does: what the footer greys with.
  - `video.encoders { width, height, fps }` (read, not a step): the formats and codecs this platform encodes at that
    size and rate, each with its reason when not; cached by its arguments for the session.
  - Registry: nothing new. The animations are the engine's exportable ones (`isExportable`) as providers
    (`animation:<name>`, F-ANIM-3), and the plugin's Story and Trajectory (below).
- **Place**: Export output **Animation** (`video-export.output.animation`, icon `clapperboard`), the other side of
  Image | Animation. Its constraints: `evenSize` for H.264 and H.265, `alpha` only for VP9 in WebM or MKV, `maxFrames`
  `config.video.maxFrames`. Nothing else: no toolbar item (the toolbar's export button and mod+E reach the tab; the
  command menu's "Export a video…" runs `view.export { output: 'video-export.output.animation' }`).
- **UI**, under the shared frame (the preview with its crop, Resolution, Axes, Scale, Legend: the image's, kept when
  the switch flips; Format, Transparent and Name are each output's own):

```
│ [ ▣ Image  |  ▶ Animation ]          │
│ ┌ the preview, the crop (shared) ──┐ │
│ Resolution   Full HD             ▾   │   shared with Image
│ Axes ( )  Scale ( )  Legend ( )      │   shared
│ Animation    Spin                ▾   │   Spin · Rock · Story · Trajectory │ Other ▸
│ Turns 1   Length 4 s   Axis ↻ up ▾   │   the animation's own params, one form
│ Frame rate   30 fps              ▾   │   24 · 25 · 30 · 50 · 60 · Custom
│ Format       MP4 (H.264)         ▾   │   MP4 · WebM · MOV · MKV, each with its default codec
│ Quality      High                ▾   │   Low · Medium · High · Very high · Custom bitrate
│ ▸ Encoding                           │   preset, codec, bitrate, advanced (folded)
│ Name         1tqn_spin               │
│ 1920 × 1080 · 120 frames · 4.0 s   Render │  Render: the accent
```

  - **The four tasks** (Animation's first four; each greyed with its reason when it cannot play, EC-392):
    - **Spin** (a turntable): the camera turns about the view's vertical axis through the target; Turns (1–10),
      Length, Axis (up, right, forward; a vector under Custom), Direction. Frames sample `[0, 1)` of the turn, so the
      file loops without a doubled frame.
    - **Rock**: Angle (± degrees), Swings (1–10), Length, Axis. Ends where it began.
    - **Story** (the snapshots feature, a story of one step or more): Steps, the whole story (each step for its
      duration, its transition played) or this step's animation (the current step's transition); played through the
      story model on the held clock, as the playback bar plays it (views.md, Playback bar). Length is the story's, shown
      read-only; a looping transition asks for a Length (EC-393).
    - **Trajectory** (the trajectory or particles feature, one with more than one frame): Pacing, a frame per video
      frame (Length = frames ÷ fps) or a Length the frames fill; Mode (once, loop, palindrome), Direction (forward,
      backward); Structures (all with frames, or one). Each frame waits for its data (no frame is skipped, EC-111 does
      not apply).
  - **Other** (after a separator): every other exportable provider, its own params in the one form (the engine's:
    Spin structure, Unwind assembly, Time; an extension's).
  - **The footer**: the output line (size, frames, seconds; "1290 → 1288 px for H.264" when rounded, EC-394), Render
    greyed with the dry run's refusal or the encoder check's reason (async; "Checking the encoder…" meanwhile). Render
    runs `video.export`. Done: "Saved 1tqn_spin.mp4 · 4.2 MB" with **Save again** and ✕ (the file kept until ✕, the
    next Render or the tab closes, EC-400).
- **The task**: holds the app (`StructCommand.holds`), so past `viewerSpec.busy.showAfterMs` (1,000) the busy overlay
  shows it: its label "Rendering frame 120 of 300", then "Finishing the file"; its progress (frames done of N) and
  Cancel. Before that the status line's pill, past `config.reporting.tasks.showAfterMs` (500). Cancelled: "Cancelled ·
  nothing saved". Its run takes the export lane once (one export at a time, EC-194, EC-197).
- **The run** (`video.export`), in order: resolve the frame once (the image path's plan, size rounded to the
  encoder's, EC-394), check the encoder, hold the clock and the canvas, set the animation at its start, then for each
  frame: step the clock by 1000 / fps, settle (frames on), render the frame as `rgba` through the image path's
  renderer, add it to the encoder; finish; save; restore (below). A frame never waits for the screen (EC-309: the same
  frames on every run).
- **After the run**: the scene, the camera, the story's step and the trajectory's frames are as they were before
  Render, whether it finished, failed or was cancelled (EC-397). No history entry, no status message but the result's.
- **Headless**: the same command in Node with a canvas host; the encoder from the composition (`VideoExport({
  backend })`: the WebCodecs one by default, the H.264 WASM one where there is none, MP4 only, its Quantization
  (10–51, 18) the Quality's place).
- **Lazy**: the stub declares both commands with their params' shapes, the output place and its label; the extension
  loads when the Animation side is first shown or a command runs; the encoder library is a chunk of its own, loaded by
  the first `video.encoders`.
- **Mock**: none; the story `Struct*/Extensions/Video export` (each task, the footer's states, the overlay, narrow)
  comes with the VIDEO lane.
- **Defaults**, each a setting (the author, Gate 0, 2026-11-27: "these things should be configurable, but the
  defaults seem reasonable"): a host sets them in `config.video.defaults` (one key a row, the shape of `video.export`'s
  params), the form opens on them and keeps a person's last values for the session; a command's own params win.

  | Item | Default | Why |
  |---|---|---|
  | animation | Story when the scene has a story; else Trajectory when a structure has frames; else Spin | the movie of what is loaded |
  | Spin | 1 turn, 4 s, the view's up axis, counter-clockwise seen from above | the source exporter's (4 s, 1 turn, (0, -1, 0)) |
  | Rock | ±10°, 1 swing, 4 s, the up axis | the source exporter's |
  | Story | the whole story, each step its own duration (none: the list's delay) | a story played as written |
  | Trajectory | a frame per video frame, once, forward, every structure with frames | each model frame shown once, none skipped |
  | Other providers | their own params' defaults | |
  | frame rate | 30 fps (1–120; picks 24, 25, 30, 50, 60) | plays everywhere |
  | format, codec | MP4, H.264 (else the first that encodes: VP8, VP9, H.265, AV1, ProRes) | the most players |
  | quality | High (the encoder picks the bitrate); Custom bitrate 8 Mbps, variable | the source exporter's |
  | keyframe interval | 2 s | the source exporter's |
  | hardware acceleration | Automatic | |
  | size | the shared frame's (Viewport), rounded down to even sides for H.264 and H.265 | most players need even sides |
  | crop | a drawn crop: that box, every frame; Auto-crop: the whole frame (EC-396) | content moves; a crop found per frame would jump |
  | transparency | opaque (the look's background); VP9 in WebM or MKV with Keep: transparent | only that codec carries alpha |
  | name | `<entries>_<animation>`, the extension the format's (`1tqn_spin.mp4`) | |
  | `config.video.maxFrames` | 18,000 (10 min at 30 fps) | the file is held in memory until saved |

  Dark: as the image side; the preview keeps the picture's background. Narrow (the sheet): the same form, the footer
  pinned.

- **What the plugin and the viewer gain** (with the VIDEO lane):
  - **A held clock** (plugin › Ports): a run takes the clock (`clock.hold()` → a stepper; the DOM clock's own frames
    ignored until released, released on every outcome). Why: a story and a trajectory play on the clock port; stepping
    it is the only way they render frame-exact.
  - **A frame renderer below `export.image`** (plugin › Canvas › Image): the plan resolved once, the export's image pass
    kept, a frame read as `rgba` on demand, overlays drawn in. Why: a run holding the export lane cannot run
    `export.image` per frame (it would wait behind itself), and per-frame resolve and queue are waste.
  - **Animation providers** (F-ANIM-3, `models.animation`): not built; until they are, the extension plays the engine's
    animations through its engine hook, on the held clock.
  - **The shared frame** (viewer › Export): the Image body splits into the frame (preview, crop, Resolution, Axes,
    Scale, Legend) and the output's options; today a picked output replaces the whole body. `view.export` gains `output`.

- **What the engine package lacks** (the plugin part writes its own loop and reuses the backends):
  - **The loop is the engine's**: `encodeVideoAnimation` plays through the engine's animation manager and loop and reads
    the screenshot helper's pass; the plugin's story and trajectory play on its clock and its frames take the image path.
  - **No signal**: cancel is the engine task's runtime only (the plugin's loop checks its signal between frames).
  - **Even sides per codec**: the WebCodecs backend reports `dimensionAlignment` 1 while H.264 needs even sides; the
    constraint belongs on the codec.
  - **No largest size**: the encoder check is yes or no; a refusal cannot say what would fit.
  - **The whole file in memory** (`BufferTarget`): no streaming to the files port; hence `maxFrames`.
  - **No audio track** (narration, EC-401).
  - **Its entry is a behavior with a React panel** (`index.ts`, `ui.tsx`): the two Struct\* entries are new.
- **v5's options, each mapped** (none dropped): Animation select → Animation (the four, then Other); each animation's params → its
  form (Camera Spin duration, speed, axis → Length, Turns, Axis; Camera Rock duration, speed, angle, axis → Length,
  Swings, Angle, Axis; Unwind assembly duration, play once, target; Spin structure duration; Animate time duration;
  State snapshots → Story, whole; State snapshot transition → Story, this step's animation; Animate trajectory and
  particle trajectory mode, direction, duration fixed, computed (target fps), sequential (max fps) → Trajectory's
  Mode, Direction, Pacing: fixed is a Length, computed is a frame per video frame at its rate, sequential is
  computed (no length of its own, EC-393)); Resolution (the screenshot helper's size and crop) → the shared frame;
  Frame rate → Frame rate; Format MP4, WebM, MOV, MKV → Format; Codec H.264, H.265, VP8, VP9, AV1, ProRes →
  Encoding › Codec; Quality low … very high, Custom bitrate (Mbps, variable or constant) → Quality; presets Balanced,
  Fast preview, High quality, Smooth motion → Encoding › Preset; Hardware acceleration, Codec profile, Keyframe
  interval, Transparency (VP9 WebM/MKV) → Encoding › Advanced; the WASM backend's Quantization → Quality where that
  encoder is composed; Render → Render; Save Animation → Save again; Clear → ✕; the headless `saveAnimation` →
  `video.export` headless; the encoder's `customBackground` → the look's background (not a separate option).

**In the specs**: video-export › `_spec` (the commands, the run, the restore, the defaults); viewer › Export (Outputs:
the shared frame drawn for every output); plugin › Ports (the held clock); plugin › Canvas › Image (the frame
renderer); plugin › Canvas › Animation (providers, F-ANIM-3).

#### Volume and segmentation — planned, F-EXT-VOLSEG-1 (with Meshes)

- **Adds**: EMDB, EMPIAR and IDR entries from their server: density, lattice and mesh segmentations, fitted models,
  annotations.
- **Places**: Home import section; conditional rail tab "Segmentation" while an entry is loaded, opened when it loads.
- **UI**: an entry select when several; global options; fitted models (toggles); volume type and opacity, its full
  params folded; segment opacity, Toggle all, a virtualized segment list (select, hover, eye; names cut with a tooltip,
  placeholders for unnamed) (EC-227); the selected segment's annotation with its external references; every control
  disabled while its change runs, reverted on failure.
- **Reads**: on the run's asset manager (the AlphaFold DB API and file, Model Archive's associated file), judged by the
  run's origin (EC-344 lifted); the package's `_spec` › Plugin part.
- **Mock**: `Struct*/Extensions/Volume and segmentation/Mock` (with 3,000 segments).

#### wwPDB (chemical components, connections) — planned, F-EXT-WWPDB-1, 2

- **Adds**: chemical components with ideal and model coordinates and a preset; a structure's connections.
- **Places**: Home import section "Chemical component"; inspector section for the preset; scene other row "Connections".
- **UI**: the preset form (ideal, model or both; original coordinates; aromatic bonds); a searchable list of connections
  (id, type, partners) with Inspect and Clear.
- **Mock**: `Struct*/Extensions/wwPDB/Mock`.

#### Zenodo — planned, F-EXT-ZENODO-1

- **Adds**: `zenodo.list`, `zenodo.load` (a file, a topology and coordinates pair, a ZIP).
- **Place**: Home import section "Zenodo".
- **UI**: record id, DOI or link with List files (Enter); the title (quoted, EC-229) with Clear; file rows (name with
  fade-out, kind · size, Load; unreadable ones disabled); a pair picker for trajectories; "No such record", "The record
  lists no files".
- **Reads**: on the run's asset manager (the AlphaFold DB API and file, Model Archive's associated file), judged by the
  run's origin (EC-344 lifted); the package's `_spec` › Plugin part.
- **Mock**: `Struct*/Extensions/Zenodo/Mock`.

#### Deferred

- **Molecular orbitals** (F-EXT-ORB-1): an orbital picker, grid quality, lobe colors and levels, progress. Trigger: the
  author asks. Its parameters would use an inspector section and a field view.
- **Volume tools** (F-EXT-VOLTOOLS-1): polygon masks drawn over the canvas, bodies, mask export. Trigger: the author
  asks; it needs a canvas drawing layer no other place offers, which would be a new place.
- **Ligand editor** (F-EXT-JSONCIF-2). Trigger: an application that needs it.

#### Not extensions with a UI

- `plugin` (embedding helpers for `@molstar/plugin`'s React UI) and `volseg-api` (types) have no Struct\* entry.
- The Dynamic DB example is dropped (F-COMPOSE-8); it was a story, not an extension.

## Defaults

- **Scene other row**: one line, 28 px, the extension's label, a muted description line to its right, an eye on the right
  edge; its body in its inspector's fold, open until folded, when the row is picked (a tree row is one row high); busy
  shows a spinner before Open and the eye. A row whose data has a view
  elsewhere (`opens`) carries an Open button before the eye, and the view, once open, names its row (its header's kind
  links back: picking it picks the row). Why: every view is reachable from the thing it shows (the author: "things like
  the PAE etc will need a way to navigate to them").
- **Export output**: the options under the shared frame and the footer (Render, progress, Cancel); **Export section**: a
  titled, folded section with its form and Download.
- **Home import section**: a titled section with its form and Apply; results below.
- **Conditional tab**: an icon on the rail with the tab's own label as its tooltip ("Console", not the extension's title).
- **Card**: in the right panel's place (the panel's width), a title bar with Back and close; never floating; at phone
  width a full sheet.
- **Stage pane**: in the panel's place at the panel's width, its title alone with one pane and the tab strip from two,
  Back to the panel and Pop out in its title bar; floating at `viewerSpec.stagePane.floating` (420 × 480, the stage's top
  right), movable and resizable, on top until closed, Dock to return; kept inside the stage; compact: the sheet over the
  canvas. Closing a pane clears its marks; switching tabs keeps them.
- **Canvas overlay**: a corner, at most `viewerSpec.overlay.maxPerCorner` per corner before a button.
- Light and dark from the tokens, every place at phone width in its mock.

**Stories**: `Viewer/Places` plays a stand-in extension in every built place (a conditional tab, a card, a stage pane
docked, floating and two of them, the toolbar's pill and More, a corner's overlays past the cap, the sections, narrow);
the extension mocks and `Mocks/StagePane` were deleted with the fake plugin (slice 2). Each extension's own story comes
with its slice. **Precedent**: a code editor's contribution points.

## Configuration

| Item                                  | Default                                                                                                                                     | Why                                        | Alternatives                               |
| ------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------ | ------------------------------------------ |
| extensions in the default composition | all planned ones, lazy where their bundle is large (command language, Model Archive's PAE, volume and segmentation, kinemage, video export), measured in the extension host's slice | parity with a small first load             | eager; any per extension                   |
| a lazy extension's retry              | on the next use                                                                                                                             | no background retry loops                  | a timed retry                              |
| debug helpers' section                | only in debug mode                                                                                                                          | developer-only                             | always                                     |
| `viewerSpec.stagePane.open`           | in the panel's place                                                                                                                        | the canvas keeps its width                 | floating                                   |
| `viewerSpec.stagePane.floating`       | 420 × 480 px, top right of the stage, 12 px in                                                                                              | a square plot with its scale and strips under the header | any; the person's move and resize are kept |
| `viewerSpec.overlay.maxPerCorner`     | 2                                                                                                                                           | the canvas stays clear                     | any                                        |
| extensions' stories                   | in `@molstar/struct-storybook` (devDependencies on each extension)                                                                          | one fixture set; no Storybook dependency in an extension | in each extension package                  |

## Rejected alternatives

- **Free placement** (an extension mounts views anywhere): rejected; every edge case of a place would be handled per
  extension, and a custom UI could not know where they go.
- **One entry per extension** (plugin and views together): rejected; a headless host or a custom UI would bundle views
  it never mounts.
- **Extensions reaching the engine from their commands**: rejected; the hook is the only route, so the engine's
  replacement has a list to work through.
- **Volume tools planned now with a new canvas drawing place**: rejected for now; deferred until the author asks, and
  the drawing layer is then designed as a place for all.
- **A PAE color theme**: rejected; the PAE is read in its pane, the structure colored by confidence.

## Consequences

- Each extension package gains two exports and their `_test` folders (with the `null` export entries); the plugin gains
  the extension host (stubs, lazy load, the engine hook, session kinds), the viewer gains the places' views.
- The command palette, the scene panel, the inspector, the export card, Home, the rail, the canvas toolbar, the sequence
  band, Settings and the pickers each take contributions; [views.md](views.md) draws them.
- `@molstar/ui`'s params form needs a field-view extension point ([packages.md](packages.md)).
- Edge cases EC-40, EC-42, EC-123, EC-202, EC-209, EC-220 … EC-229 are handled by the places, tested once each with a
  stand-in extension.

## Tensions

- **A fixed set of places vs. extensions that need a new one** (volume tools' drawing layer). Settled: a new place is a
  design change, added for all extensions, never one extension's.
- **Lazy loading vs. a place's `when`**: a stub's `when` must run without the extension's code; for rows that depend on
  computed data (a structure's chains) the stub's predicate is coarse and the loaded one refines it. Carried.

## Self-check

- Claim: an extension draws only in its places. Negated: an extension needs a place nobody offers. That world is volume
  tools; it stays deferred until the drawing layer is designed as a place for all.
- Claim: every control is a command. Negated: a control changes the scene directly. That world loses undo and the
  palette; the place views receive commands, not the engine.

## In the specs

| Decision                                       | Where                                            |
| ---------------------------------------------- | ------------------------------------------------ |
| Two entries, `StructExtension` and its views   | plugin › Extensions; viewer › Extensions         |
| Lazy loading from a stub, all or nothing       | plugin › Extensions › Lazy                       |
| The engine hook as the only route              | plugin › Extensions › Engine hook                |
| Session kinds and v5 translators per extension | plugin › Session › Extensions                    |
| The places and their contracts                 | viewer › Extensions › Places                     |
| Each extension's placement                     | design-only: each extension's README and `_spec` |

