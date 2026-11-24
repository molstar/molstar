# Features

**Provisional: the first pass, for gate 0.**

## Intent

The scope of the Struct\* viewer: what it promises, one row per feature, so scope never grows or shrinks silently. The
designs say how things work; the edge-case catalog ([edge-cases.md](edge-cases.md)) says which behaviors must survive;
this says what the viewer contains.

## Rules

- **Invariant.** A row says what the viewer does for a person or a host, never which viewer did it before (the author,
  2026-11-24).
- **Headless first.** Every row has a plugin part: a model, a manager or a command of `@molstar/struct-plugin` that
  runs in Node. The UI part is a view of `@molstar/struct-viewer` over it, replaceable by a host. "Plugin / UI" names
  both; a row with no UI part says "none".
- **Composable.** Each row belongs to a spec entry (a feature or an extension) a composition includes or leaves out;
  `core` marks what every composition has.
- **Status**: `planned` (in this version), `new` (in this version, and new to Mol\*), `deferred` (not in this version,
  with its trigger), `dropped` (with the reason). Moving a row to or from `deferred` is the author's call.
- **Ids** are `F-<AREA>-<n>`, stable once agreed; a dropped row keeps its id.
- **Commands** in the rows are proposed names, settled in `commands.md`.
- **Edge cases** cite rows by id; a row is `done` when its view runs and every edge case it covers is named by a test or
  given an outcome.

Columns: the id; the feature; what it does; the plugin part / the UI part; status; notes.

## Loading and data (LOAD)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-LOAD-1 | Load by database id | One or several ids (comma or space separated) from PDB, PDB-IHM, AlphaFold DB (UniProt accession), Model Archive, EMDB (a map); optional assembly and representation preset; an entry already loaded says so and does nothing unless a copy is asked | `data.load-entry` / Home form, command | planned | ids under 4 characters dropped unless numeric; models carrying a confidence score open colored by it |
| F-LOAD-2 | Load from URL | A structure, volume, shape or other file from an address; format from the extension, else the content, else given; binary flag; all models as separate structures or one assembly | `data.load-url` / Home form, command | planned | |
| F-LOAD-3 | Load data and files | Text, base64, bytes or files with a format (`auto` asks the format registry by extension then content; an undetectable one fails listing the known formats); optional label, models, assembly | `data.load-data`, `data.load-files` / Open files, drop | planned | |
| F-LOAD-4 | Drop files anywhere | Files dropped on the viewer load; an overlay while dragging lists the readable formats; a session file replaces the scene, data files load alongside; several session files: the first opens, with a warning | format dispatch in the plugin / shell drop overlay | planned | the overlay reacts only to drags carrying files |
| F-LOAD-5 | Trajectory from model and coordinates | A topology or model file plus a coordinates file (xtc, dcd, trr, nctraj, lammpstrj), optional periodic boxes file | `data.load-trajectory` / Home form, command | planned | |
| F-LOAD-6 | Load a volume | From URL, data or file with format; iso levels (absolute or relative to sigma, color, opacity); which volume of a multi-volume file; lazy reading of only what the view needs | `data.load-volume` / Home form, command | planned | default iso 1.5 sigma |
| F-LOAD-7 | Load MolViewSpec | `.mvsj` and `.mvsx` (a zip) from URL, data, file or drop; options: keep the camera or only its orientation, append the snapshots to the list or replace it, which snapshot first, the Mol\* MVS extensions on or off | `data.load-mvs` over the MVS runtime / Home, drop, command | planned | its snapshots become the snapshot list (F-SNAP-*) |
| F-LOAD-8 | Load SeqViewSpec | A sequence document (JSON or its archive) loads into the sequence view and links to the matching loaded structure; structures an archive carries open as files | `data.load-svs` / drop, command | new | on the current Seq\* |
| F-LOAD-9 | Load actions from the registry | Each loading action the registry holds (download structure, download density, load trajectory, open session, extensions') is a form with its own apply label, busy state and Reset | `data.run-action` / Home blocks | planned | the first is open |
| F-LOAD-10 | Lazy owners of formats | A file owned by a lazily loaded extension (particles, kinemage, scripts) loads that extension first, then the file; a file whose extension does not name its owner is sniffed | extension stubs / none | planned | |
| F-LOAD-11 | Default hierarchy on load | A structure opens as its first assembly when there is one, else the model, with a representation preset chosen by size; another hierarchy preset (all models, unit cell, supercell, crystal contacts) or representation preset can be chosen at load and later | presets in the plugin / load forms, structure menu | planned | design: presets.md |
| F-LOAD-12 | Annotation offer after load | A structure that carries an annotation beyond the built-ins (confidence, quality, validation) gets a one-line offer "<label> has <annotation>" with Show (one step) and Dismiss; each structure asked once | annotations model / Home line | planned | |
| F-LOAD-13 | Database providers | PDB, EMDB and density providers chosen by the host or the URL (PDBe, RCSB); volume streaming server; state server | options / Settings, URL | planned | |

## Home (HOME)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-HOME-1 | Home panel | The head of the rail: the current session line ("Nothing loaded", "1CBS · 1,234 atoms", "N structures · M atoms") with Clear and an inline confirm, the annotation offer, load actions, Open files, the extensions' import sections, remote states when on, a hint to the command menu with its key | session summary model / Home view | planned | |
| F-HOME-2 | Home at start when empty | The host may open Home at start while nothing is loaded; the app does when the URL loads nothing; never in the embedded layout | option / shell | planned | |
| F-HOME-3 | Structure after a person's load | A load the person started from Home that brings something in, while Home is still open, opens the Structure panel; not for no-op loads, other origins, or when the person went elsewhere | origin on results / shell rule | planned | |

## Scene panel (SCENE)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-SCENE-1 | Scene tree | One virtualized tree: structures (with their groups), representations, volumes, particle lists, shapes, measurements; a row is icon, label, a second line ("3,624 atoms", "Cartoon · Chain ID"), an eye, a "…" menu, a mark when it carries its own look; hover lights it in 3D; click picks it for the inspector; keyboard over flattened rows | scene model (nodes, actions) / tree view | planned | generic tree in `@molstar/ui` (packages draft) |
| F-SCENE-2 | Structure groups | Under a structure: Entities (computed on expand, no eye), Sequence, Components (an eye that hides the shown ones and restores what it hid; menu adds a component), Other (unit cell, density streaming, extension rows; no eye, as showing all would start fetches) | scene model / tree | planned | |
| F-SCENE-3 | Many children | A node with many children shows the first few then "Show all (N)"; lazy children compute on first expand with a Loading row | scene model / tree | planned | |
| F-SCENE-4 | Search and selection filter | A search field filters rows (after a short pause; lazy contents searched into); a chip limits rows to the structures, components and representations holding the selection; Backspace in the empty field removes the chip; the chip clears with the selection | scene filter model / tree header | planned | |
| F-SCENE-5 | Inspector | A fixed-height pane under the tree for the picked node: facts, quick settings, the parameters form, contents, levels, transfer function, extensions' sections; a hint when nothing is picked; the picked node's removal closes it | inspector model / inspector view | planned | |
| F-SCENE-6 | Rename | Components (and other user-named nodes) renamed in the inspector title; Enter renames, Esc cancels without closing the panel | `component.rename` / inspector | planned | |
| F-SCENE-7 | Contents | Expanding Entities lists entities then chains with counts (entities, chains, residues, atoms, models); an entity row: kind dot, name, chains, atoms; menu: Select, Focus, Make a component; an eye hides an entity or chain | `contents.get`, `contents.set-visibility` / tree rows | planned | |
| F-SCENE-8 | Extension rows | Extensions add rows under a structure's Other group or elsewhere: label, line, optional eye (turning it on picks the row), one row height, shown only when it applies | row contributions / tree | planned | |
| F-SCENE-9 | Scene as text | The scene described in words for a host or a log | `scene.describe` / none | planned | |
| F-SCENE-10 | Scene model | The scene as data derived from the session tree: nodes with stable ids, kinds, labels, tags, visibility, state; lazy groups and facts; one changed node re-derives one node | `plugin.models.scene` / the scene panel | new | a host's own panel reads the same model |
| F-SCENE-11 | Scene kinds by extensions | An extension registers how its cells appear (kind, group, label, facts); unmatched plumbing cells are hidden | kind registry / scene rows | new | |
| F-SCENE-12 | Components as targets | A component is a target (keyword, address, query) with a label and tags; it re-resolves after a switch; made from the selection as an address list | `component.add`, `component.modify` / row menu, selection bar | new | bundle only past `component.fromSelection.maxRanges` |
| F-SCENE-13 | Switches keep the look | An assembly, symmetry or model switch keeps components (re-resolved), representations and looks, re-resolves the selection, clears focus, remaps measurements; one undo step | the structure cell's params / inspector | new | |
| F-SCENE-14 | Property lifecycle | Custom properties attached on demand by their consumers, with a status per structure (computing with progress, ready, failed), cancellable; the session keeps which are on, not values | `plugin.models.properties` / inspector facts, the consumer | new | |

## Structures (STRUCT)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-STRUCT-1 | Structure menu | Preset, Assembly (when more than the deposited model), Crystal symmetry (mates, unit cells, off, when a space group is known), Stream density (when available), extensions' offers, Reset transform, Remove | structure commands / row menu | planned | |
| F-STRUCT-2 | Assembly and symmetry | Model, assembly n, symmetry mates by radius, unit cells with cells around, custom symmetry generators; editable at any time | `structure.set-assembly`, `structure.set-symmetry` / inspector form | planned | radius 5 Å, 1 cell |
| F-STRUCT-3 | Bonds | Where bonds come from (built-in, perception, others), with each provider's options | `structure.set-bonds` / inspector field | planned | hidden when only the built-in exists |
| F-STRUCT-4 | Unit cell | Show or hide the unit cell as its own row, with color and opacity | `structure.show-unit-cell` / row, inspector | planned | |
| F-STRUCT-5 | Presets and quick styles | A command per representation preset (auto, atomic detail, polymer cartoon, polymer and ligand, protein and nucleic, coarse surface, illustrative, molecular surface, level of detail, mesoscale, empty) and per quick style (default, cartoon, spacefill, surface; looks plain and illustrative) | `structure.apply-preset`, `structure.apply-style` / Preset and Styles buttons opening the command group | planned | design: presets.md; wrapped (engine) presets apply for real with no hover preview, pure ones preview |
| F-STRUCT-6 | Transform a structure | Move or rotate a structure about its center by values, or reset | `structure.transform`, `structure.reset-transform` / inspector form | planned | |
| F-STRUCT-7 | Remove | Remove a structure; with several loaded it needs a name | `structure.remove` / row menu | planned | |
| F-STRUCT-8 | Several current structures | Operations apply to a named structure, else the focused one, else the one holding the selection, else every loaded one; a one-structure operation takes the only one or fails ambiguous; the result says which rule chose | target scoping in the plugin / none | planned | |
| F-STRUCT-9 | Custom properties | Computed properties (secondary structure, interactions, valence, accessible surface, SIFTS) turned on or off per model or structure | `structure.compute-properties` / inspector | planned | |

## Components (COMP)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-COMP-1 | Add a component | From a target (the selection, a keyword, a query, an address), with an optional label and an initial representation or none; the same structure and target does not duplicate | `component.add` / row menu, selection bar, command | planned | label "Selection" from the selection |
| F-COMP-2 | Modify by selection | Include, subtract or intersect the current selection; three icons on the row, disabled with nothing selected | `component.modify` / row icons | planned | |
| F-COMP-3 | Component menu | Add representation… (the command prefilled with this component), Set coloring… (prefilled; a keyword target for preset components), Modify by selection, Select this, Remove last in danger color | component commands / row menu | planned | |
| F-COMP-4 | Show, hide, remove, list | Per component | `component.set-visibility`, `.remove`, `.list` / eye, menu | planned | |
| F-COMP-5 | Hide entities and chains | Hide an entity or chain from the components without removing it; an emptied component comes back when shown | `contents.set-visibility` / entity rows | planned | |

## Representations (REPR)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-REPR-1 | Show as | Show a component as a type (cartoon, ball-and-stick, surface, …) with the type's parameters; changing type starts from the new type's defaults and keeps opacity | `representation.set` / command form with a type grid, row menu | planned | the command's own form (EC: custom parameter UI) |
| F-REPR-2 | Update, remove, show, hide | By component and type, all of them, or by node | `representation.update`, `.remove`, `.visibility` / inspector, row | planned | |
| F-REPR-3 | Quick settings | Over a representation's form: the type as an icon strip, the color theme as tiles painted with the theme's colors on this structure (uniform: a swatch row; the full picker behind a chevron), opacity, size; a drag is one undo step | representation quick model / inspector strip | planned | sliders hidden for types without them |
| F-REPR-4 | Color a target | A uniform color or a registered theme on any target; only themes that apply are offered; the theme picker shows painted tiles, a search, and keyboard order | `representation.color`, `representation.color-by` / command form, quick settings | planned | |
| F-REPR-5 | Style layers | Color, transparency, glow, material, and clipping exclusion layers over any target, without changing components; a list with swatch, where, value in words, inline edit, remove, Clear all | `representation.layer-*` / Selection panel section | planned |; layers as nodes: F-REPR-11, themes.md |
| F-REPR-6 | Default data palette | Categorical themes take a palette: the default, the Mol\* standard one, or colorblind-safe (Okabe-Ito); kept in the session's scene level (`scene.palette`, themes.md); a session without one opens with the standard one | `representation.set-palette` / Settings, URL | planned | |
| F-REPR-7 | Color legend | The legend of a representation's color theme, with the theme's help text | theme legend from the registry / inspector, legend card | planned | |
| F-REPR-8 | Procedural animation | Wiggle with speed and amplitude presets (uniform, by B-factor or RMSF, none) | `representation.wiggle` / inspector | planned | |
| F-REPR-9 | Themes as providers | Color and size themes from the registry and extensions, each with params in the one form, an "applies to" check per structure, a legend and the data it needs (attached on apply) | `models.themes` / theme picker, inspector | planned | refines F-REPR-4, F-REPR-7 |
| F-REPR-10 | Painted previews | Each theme's tile painted with the colors it would give this structure, computed headless, cached by structure version and params, within a frame budget | `models.themes.preview` / theme picker tiles | planned | |
| F-REPR-11 | Layers as nodes | Style layers are nodes under a structure's looks node with a target query, a kind and a value; later wins within a kind; compiled into the engine per representation; apply to representations added later | `models.layers`, `representation.layer-*` / Selection tab | planned | refines F-REPR-5 |
| F-REPR-12 | Size layers | Size layers over a target | — | deferred | the engine has no size layer; an engine addition; trigger: the engine gains one |

## Look (LOOK)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-LOOK-1 | Scene defaults | Hydrogens, quality, ignore light, material, solid surface, interior, animation, clip, interactions: values every representation follows unless it has its own; changing one reaches those on the old default and keeps the rest | `look.set`, `look.get`, `look.reset` / Look popover | planned | |
| F-LOOK-2 | Overrides | A value other than the default is an override (read from the parameters, not stored apart); marks on the popover and tree rows; each override offers "Use default" and "Apply to all"; the node inspector has the same form scoped to it | look model / marks, inspector | planned | |
| F-LOOK-3 | Canvas and UI themes apart | The canvas background is the look (saved); the UI theme is the person's; theme colors never change with dark mode | canvas look, viewer preference / Settings | planned | `config.canvas.background.followUi` for hosts |

## Annotations (ANNOT)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-ANNOT-1 | List and apply | What a structure carries (B-factors, secondary structure, extensions' providers) and applying one as color | `annotation.list`, `annotation.apply` / offer line, structure menu | planned | |

## Selection (SEL)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-SEL-1 | Interact and Select modes | A canvas switch: Interact (click focuses, drag rotates) or Select (click selects, with the picking level as a badge) | `selection.set-mode` / canvas switch | planned | Interact by default |
| F-SEL-2 | Picking level | What a click selects: atom, residue, chain, entity, structure, and the multi-instance levels; a menu over the switch; choosing a level turns Select on | `selection.set-granularity` / mode menu | planned | residue |
| F-SEL-3 | Canvas gestures | Shift+click extends from the last picked; Cmd/Ctrl+click toggles, in both modes (Interact selects only with a modifier); a press that moved past the click slop is a rotate and clears nothing; a click on empty space clears in Select mode with Restore; right-click opens the atom menu; a tool's handles claim their clicks | interactivity in the plugin / canvas | planned | A5; ux-principles.md's matrix |
| F-SEL-4 | Select by target | Replace, add, remove or intersect with a keyword, an address list, or query text; an empty result fails not-found and changes nothing | `selection.set` / command | planned | |
| F-SEL-5 | All, clear, invert, around, expand | Everything; nothing; the complement; the surroundings within a radius as whole residues; to whole residues, chains or entities | `selection.all`, `.clear`, `.invert`, `.around`, `.expand` / commands, menus | planned | radius 5 Å |
| F-SEL-6 | Select command group | A group with a shared mode (Replace, Add, Remove, Intersect) under the input; "By query" lists the registry's queries by category; "In the loaded structures" lists entities, chains, ligands and other residues, elements, made on demand; the highlighted row lights its atoms and says its count | generated commands / command menu | planned | "Nothing is loaded." when empty |
| F-SEL-7 | Target words | Keywords in any case and number (all, polymer, protein, nucleic, ligand, ion, water, branched, coarse, selection, focus) | target reader / none | planned | |
| F-SEL-8 | Addresses | Author numbering read permissively (`A/120`, `A 120-130`, trailing comma), atoms by name, id, index, element, instance | target reader / none | planned | |
| F-SEL-9 | Query languages | Query text in PyMOL (the default composition's default), VMD, Jmol, MolScript (the minimal composition's only one) or MolQL JSON; a host bundles fewer; the language field shows only while the text reads as a query | `config.targets.languages`, `config.targets.defaultLanguage` / target fields | planned | selection.md settles the default |
| F-SEL-10 | Selection bar | While something is selected: Unfocus (when focused), the summary as a menu (Focus, Show in the scene tree, Make a component, extensions' rows, More in the Selection panel), Clear | selection model / canvas bar | planned | |
| F-SEL-11 | Selection panel | The selection and what you do with it: the summary on top (Mol\* words, a line per structure, Focus, Clear; history, named selections, Invert, Expand, Around in its menu; the hint by mode when empty, with Select on the canvas), then folded action sections acting on the selection (color, transparency, glow with the layers; show as; make a component; measure and label; clipping; superpose; focus), each with one Apply | selection model, the actions' commands with `target: selection` / Selection tab | planned | the author: "combine the selections with the actions on them" |
| F-SEL-12 | Selection history | The order of additions, used by measurements and superposition; remapped when a structure changes, dropped with it | selection manager / measure points | planned | |
| F-SEL-13 | One target type | A serializable `Target` (keywords, addresses, queries in the composed languages, expressions, exact atoms of one structure version, a node, combinations, around) used by commands, events, components, presets, layers and named selections; text read into it and printed back | `plugin.targets` / the target field | new | `Loci` only from the `loci` entry |
| F-SEL-14 | Named selections | The selection saved under a name as a query (an address list where it fits), applied again later; in the session, an undo step | `selection.save-named`, `.apply-named`, `.remove-named` / Select group, target field | new | replaces "groups" |
| F-SEL-15 | Keywords by extensions | An extension adds target keywords with a description and an expression; unknown without it | keyword registry / target field completions | new | |
| F-SEL-16 | Numbering | Addresses read author numbering by default, label numbering by a prefix or an option; picks and labels print in the same numbering | target reader / hover label, target field | new | `targets.numbering` |
| F-SEL-17 | Selection history | Replacing or clearing a selection keeps the one before (bounded); "Selection cleared · Restore" after a clear; Previous selection in the menu | `selection.previous` / selection bar, Selection | new | review 1, A5 |
| F-SEL-18 | Atom menu | Right-click (long press on touch) an atom or residue, in both modes: Select, Add to selection, Focus, Show surroundings, Color…, Show as…, Measure from here, Make a component, Copy address; extensions add rows | commands / canvas menu | new | A5 |

## Focus, highlight, hover (FOCUS)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-FOCUS-1 | Focus | Focus a target: surroundings shown, camera moves to it; focusing the same again changes nothing; clear | `focus.set`, `focus.clear` / click, menus | planned | |
| F-FOCUS-2 | Focus history | Recent foci newest first; "Focus again…" picks one | `focus.history`, `focus.again` / command | planned | |
| F-FOCUS-3 | Frame | Move the camera to a target without focusing | `camera.frame` / command | planned | |
| F-FOCUS-4 | Highlight | Highlight a target from code (and in the sequence) and clear it | `highlight.set`, `highlight.clear` / none | planned | |
| F-FOCUS-5 | Marks | A view puts residue ranges on the 3D view and the sequence until cleared, per owner, in two tones; optionally dims the rest and zooms the sequence; not selection, not a step, not saved | `highlight.mark`, `highlight.unmark` / used by cards | planned | |
| F-FOCUS-6 | Hover label | What is under the pointer, in the canvas corner (clear of panels and toolbar) or beside the cursor; long labels cut and faded; long press on touch | label providers in the plugin / stage hover label | planned | corner |
| F-FOCUS-8 | Keep this view | The focus (transient) made a component with the focus look, so a session keeps it; saving while focused says focus is not saved, with this as the action | `focus.keep` / selection bar | new | review 1; EC-186 |

## Hover and interaction (HOVER)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-HOVER-1 | One hover everywhere | A hover from any surface (3D, scene, sequence, selection, command, host) lights the same target on every surface and in the label | `plugin.models.hover`, channels / every view | planned | |
| F-HOVER-2 | Label lines from extensions | Extensions add lines to the hover label (validation, charge, genome position, NtC class, confidence); the sequence card shows the same | label registry / hover label, sequence card | planned | plain text |
| F-HOVER-3 | Picking level per gesture | Hover, select, measure, focus and lasso each normalize to their own level; the toolbar sets hover and select | `selection.set-granularity` / canvas toolbar | planned | |
| F-HOVER-4 | Highlight channels | Hover, preview, search, measurement and owners' marks lit at once with their own colors and priority | channels / every view | planned | |
| F-HOVER-5 | Touch and pen hover | Press and hold shows the label and lights the target; a pen hovers where the device reports it | interaction / stage | planned | |

## Measurements (MEAS)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-MEAS-1 | Measure and label | From the latest selections in order (the first four; shown, reorderable, removable, click focuses): distance (2), angle (3), dihedral (4), label (1), orientation and plane of the whole selection; each button enabled once enough points | `measurement.add-distance`, `.angle`, `.dihedral`, `.label`, `.orientation`, `.plane` / Selection panel section | planned | |
| F-MEAS-2 | Measurement list | Measurements are scene nodes in their own group (an eye that hides and restores them); listed with icon, label, value, eye, style, remove; the same kind and targets does not duplicate | `measurement.list`, `.visibility`, `.remove` / list, tree | planned | |
| F-MEAS-3 | Options | Distance unit label, text size and color | `measurement.set-options` / section | planned | |
| F-MEAS-4 | Measure tool | A tool mode (M, the toolbar): picks add points instead of selecting; two atoms a distance, three an angle, four a dihedral; Escape ends | `tool.set` (`measure`) / toolbar, hint | new | review 1; extensions' place "Tool mode" |

## Superposition (SUP)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-SUP-1 | Superpose | With two or more structures: by chains (sequence alignment, trace only), TM-align, UniProt/SIFTS, ligands, atoms in selection order; what each structure contributes, with why when unusable; the first is the reference | `superposition.by-chains`, `.tm-align`, `.db`, `.ligands`, `.atoms` / Selection panel section | planned | |
| F-SUP-2 | Superposed list | A row per result ("1W0E onto 1TQN by chains, RMSD 0.78 Å"), × puts that structure back, Clear all | `superposition.list`, `superposition.remove` / list | planned | |

## Trajectories (TRAJ)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-TRAJ-1 | Frame row | A structure with several frames says so ("10 models", "frames" for simulations) and has a row: the frame shown 1-based, a scrubber (one request in flight, the latest wins), previous and next (wrapping), play | `trajectory.set-frame`, `trajectory.get` / tree row, inspector | planned | |
| F-TRAJ-2 | Playback | Loop, palindrome or once; seconds per pass; starting one stops the previous; a structure with one frame fails; viewing, not a step | `trajectory.play`, `trajectory.stop` / row, canvas bar | planned | loop, 5 s |
| F-TRAJ-3 | Canvas trajectory bar | Follows the structure that plays: a compact chip while its row is on screen, the full bar otherwise | trajectory model / canvas bar | planned | |
| F-TRAJ-4 | Periodic boxes | Molecules whole, into the box, no jumps, or as in the file; centered on the box or on the polymers; periodic images | `trajectory.set-periodic` / bar menu | planned | |
| F-TRAJ-5 | Models as frames | NMR and other multi-model entries as frames of one structure, or each as its own structure | load option / load forms | planned | |

## Volumes (VOL)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-VOL-1 | Volume rows | Volumes and their representations (isosurface, direct volume, slice, dots, segments) with eye and remove; facts: grid, voxel size, sigma | `volume.list`, `.visibility`, `.remove`, `.representation` / tree, inspector | planned | |
| F-VOL-2 | Iso value | In sigma or map units, for a volume or one representation | `volume.set-isovalue` / levels control, command | planned | 1.5 σ |
| F-VOL-3 | Levels control | A histogram of map values with a marker per level (drag, arrow keys in sigma steps); a row per level: color, opacity, value in either unit (one unit toggle for all maps), name; negative levels enclose below; one control for loaded maps and streamed channels; a drag is one step | levels model / inspector | planned | |
| F-VOL-4 | Transfer function | For direct volume: an opacity curve over the values and a color strip with stops (add, remove, drag, keys, snap); colors at peaks; presets from the map statistics | transfer model / inspector | planned | |
| F-VOL-5 | Density streaming | Per structure: on or off; view (auto: around the structure or the selection; selection; camera target; off), radius, detail, channels (2Fo-Fc, Fo-Fc ±, EM) with their style | `volume.set-streaming`, `.streaming-view` / Other row, inspector | planned | only for single-model structures that likely have density |
| F-VOL-6 | Color from another volume | Color a volume's surface by another volume's values | `volume.color-from` / inspector | planned | |
| F-VOL-7 | Transform a volume | Move or rotate a volume loaded on its own; refused for streamed density, which follows its structure | `volume.transform` / Move section | planned | |

## Particles (PART)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-PART-1 | Particle lists | STAR, TBL, NDJSON, EM, Simularium and mmCIF assemblies of particles; a row says count and targets; representation, color, targets, focus, unit cell, source form | `particles.*` / tree, inspector | planned | a lazy feature |
| F-PART-2 | Targets | What stands for a particle: a file, a PDB id or a URL | `particles.set-targets` / inspector | planned | |
| F-PART-3 | Size | Without radii, half the typical nearest-neighbor distance; an explicit size wins | particles model / none | planned | |
| F-PART-4 | Particle frames | A frame row, play and stop; the canvas bar follows | `particles.set-frame`, `.play`, `.stop` / row, bar | planned | |

## Shapes (SHAPE)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-SHAPE-1 | Shapes | Meshes loaded on their own (OBJ, PLY, VTP, MolViewSpec primitives) in a Shapes group with representations: show, hide, update, remove, focus, move and reset | `shape.*` / tree, inspector | planned | |

## State tree (TREE)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-TREE-1 | State tree panel | The plugin's whole node tree as rows (expand, eye, menu with updates, applicable actions, Remove); the picked node's update and actions as forms that refresh when the node changes elsewhere, except while edited | `state.get`, `.select`, `.update`, `.apply`, `.action`, `.remove`, `.visibility` / State tree tab | planned | a lazy feature |
| F-TREE-2 | Node selectors | CSS-like selectors over nodes (kind, label, ref, child through decorators, hidden, lists); many-node operations act on all matches as one step; one-node operations fail ambiguous listing the matches | selector reader / command fields | planned | |

## Clipping (CLIP)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-CLIP-1 | Cuts | Plane, sphere, box, cylinder, cone; each applies to chosen representations, may be inverted; placed from its target; the same cut again returns the existing; changing shape keeps place, direction, twist, size | `clipping.add`, `.update`, `.apply`, `.remove`, `.clear`, `.list` / Clipping section | planned | |
| F-CLIP-2 | Clipping section | A row per cut (shape, name, what it cuts, drawn toggle, remove); one active cut with its editor (shape strip, flip, what it cuts through, kept whole, position and size, in the scene); settings: by pixel or instance, solid surface, ghost look | clipping model / Selection panel section | planned | |
| F-CLIP-3 | Handles | 3D handles for the active cut, fixed on-screen size, drawn above the scene; they claim their clicks | gizmo in the plugin / canvas | planned | |
| F-CLIP-4 | Keep whole | Atoms kept whole around chosen atoms against a cut | `clipping.keep-whole`, `clipping.release` / section | planned | |
| F-CLIP-5 | Draw a cut | Translucent walls and edges in the scene, saved with the state | `clipping.show-cut` / toggle | planned | |
| F-CLIP-6 | Entry points | "Clip…" in the selection menu; "Clip this…" in row menus of components, representations, volumes, particles | commands / menus | planned | |

## Move by hand (MOVE)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-MOVE-1 | Move handles | For the structure holding the selection (or a chosen structure, particle list, shape or volume): handles that move in the screen plane, slide along an axis, turn about an axis, roll, turn freely; a release is one step; Reset | gizmo, `*.transform` / Selection panel section | planned | opt-in in the default composition |

## Animation (ANIM)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-ANIM-1 | Animations | Choose an animation (camera spin, rock, assembly unwind, explode, structure spin, model index, state snapshots), edit its parameters, start, stop | `animation.play`, `.stop`, `.set` / Animation card | planned |; rules in canvas.md |
| F-ANIM-2 | Undo while playing | While an animation plays, undo is disabled with the reason | history port / Undo button | planned | |
| F-ANIM-3 | Animations as providers, on the clock | Animations from the registry and extensions, each with params in the one form; the chosen one and its params saved, playback transient; time from the clock port so tests and videos step frames | `models.animation`, `animation.*` / animation card | planned | refines F-ANIM-1 |

## Sequence (SEQ)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-SEQ-1 | Sequence band | A band over the canvas top showing one structure's sequence (tracks or text); hover, selection and focus linked both ways with 3D; past a size, whole chains | link adapter, sequence model / stage top band | new | on the current Seq\*; the adapter between a structure and Seq\* is new |
| F-SEQ-2 | Which structure | A named structure, else the focused one, else the one whose selection grew last, else the first loaded | `sequence.follow` / Sequence node eye | planned | |
| F-SEQ-3 | Sequence node | A row under each structure with polymers: what is shown; eye = the band follows it; menu: add track, chains (all, polymers, every copy apart), style, letter colors, follow automatically, legend; children are tracks | `sequence.*` / tree, inspector | planned | |
| F-SEQ-4 | Tracks and colors | Ruler, letters, secondary structure by default; extensions add tracks; a track's colorings color the 3D polymer; letter schemes; legend; "N hidden" with Show all | `sequence.track.*`, `sequence.set-colors` / band, inspector | planned | |
| F-SEQ-5 | Show or hide | No sequence, text, tracks | `sequence.set-style` (none, text, tracks) / canvas button | planned | |
| F-SEQ-6 | Camera below the band | Reset and focus frame the scene in the canvas below the band | camera framing insets / stage | planned | |
| F-SEQ-7 | Frames keep the document | A trajectory frame rebinds the link without rebuilding the sequence | link adapter / none | planned | |

## Shell and layout (SHELL)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-SHELL-1 | Canvas first | The canvas fills the main area; panels dock beside it, never floating over it (A4); only the stage's chrome sits on the canvas, appearing when relevant (camera tools once loaded, playback with snapshots, the selection bar while selected) | stage model / shell, stage | planned | |
| F-SHELL-2 | Panel with tabs | One tabbed panel at the right; the active tab's rail button collapses it; header with title, pin, close; resizable edge; other docks for apps | shell model / shell | planned | |
| F-SHELL-3 | Pin | A pinned panel sits beside the canvas | none | dropped | review 1 (A4): panels dock, so there is nothing to pin; plots beside the canvas are F-SHELL-17 |
| F-SHELL-4 | Rail | Icon column: Home at the head, the feature tabs, the foot tabs (History, Settings, Help), theme and command menu; density steps with height; overflow to More | rail items / shell rail | planned | |
| F-SHELL-5 | Hide, show, reset tabs | A tab's context menu: Hide, Show each hidden one, Reset layout; asking for a hidden tab shows it | `view.reset-layout`, `view.show-tabs` / rail menu | planned | |
| F-SHELL-6 | Cards | Short tasks open as one card in the panel's place, never floating (Export, Canvas, Animation, Story, Remote states); Back, Esc or × returns to the panel (persistent cards stay); sections opened by id | `view.open` / shell card layer | planned | A4 |
| F-SHELL-7 | Escape ladder | Esc closes the innermost thing, one per press | shell / shell | planned | |
| F-SHELL-8 | Expand and fullscreen | Expand hides panels so the canvas fills the viewer; Fullscreen where the page allows (greyed with the reason where not) | `view.expand`, `view.fullscreen` / toolbar | planned | |
| F-SHELL-9 | Compact | Below 720 px of the viewer's own width (or 480 px of its height: a landscape phone): a bottom sheet (a side sheet when landscape) with a compact tab bar; cards in the sheet; larger targets | shell mode / shell | planned | `viewerSpec.layout.compactBelowPx`, `compactBelowHeightPx` |
| F-SHELL-10 | Embedded | Rail behind a button in the canvas corner, canvas edge to edge, nothing pinned, nothing opens at start, layout not kept | option / shell mode | planned | |
| F-SHELL-11 | Status column | Bottom-left: the latest message (fades; errors stay until dismissed; click opens the log), each running task with progress and Cancel | status model / stage status | planned | |
| F-SHELL-12 | Busy overlay | A blocking task holds the app with a scrim, progress and Cancel | task bridge / shell busy | planned | |
| F-SHELL-13 | Empty stage mark | The glass mark after the canvas is empty and idle for a moment; never flashes during a load; still under reduced motion | `stage.setEmpty`, `stage.setBusy` / glass mark | planned | the glass mark only (the author) |
| F-SHELL-14 | Canvas ink | Chrome over the canvas follows the canvas background's luminance, apart from the UI theme | stage model / stage | planned | |
| F-SHELL-15 | Pinch scoping | Ctrl+wheel and pinch zoom the canvas only over it; over panels the page zooms | none / stage | planned | |
| F-SHELL-16 | Panel slots | Extensions add sections to panels and cards (Home import, Export, Selection, Settings, inspector by node kind, canvas settings), tabs that show only while they apply, cards, toolbar items, rows, menu actions; never rail buttons of their own | slot contributions / shell | planned | |
| F-SHELL-17 | The stage pane | A plot that sits next to the structure (PAE, Ramachandran, RMSD) opens in the rightmost panel's place (as a card, Back to the panel, tabs when several) or pops out floating over the canvas (movable, resizable, kept); never a third column; a sheet when compact | shell model / stage pane | new | review 1, A4; revised after the mocks (the author: "either replace the rightmost panel or be floating") |

## Canvas and camera (CANVAS)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-CANVAS-1 | Canvas toolbar | One row at the canvas's bottom right: camera reset menu (reset, orient, align axes), expand, illumination, XR, and the features' tools; menus open upward and scroll when tall | command items / stage toolbar | planned | |
| F-CANVAS-2 | Collapsed toolbar | The host chooses expanded, collapsed (one button with every tool as a row) or auto (collapsed below the compact width) | option / toolbar | planned | auto |
| F-CANVAS-3 | Host button switches | The host turns off reset, screenshot, expand, fullscreen, settings, selection mode, animation, trajectory, or any part by id | spec overrides / toolbar | planned | |
| F-CANVAS-4 | Camera operations | Reset, zoom, orient to principal axes, align with axes, set (position, target, up; also a MolViewSpec camera), get; animated, cuts under reduced motion | `camera.*` / toolbar, commands | planned |; rules in canvas.md |
| F-CANVAS-5 | Canvas settings card | Background (color, transparent, styles), lighting and effects (occlusion, shadow, outline, fog, depth of field, illumination), camera (projection, field of view), clipping, XR, advanced, graphics backend when more than one | `canvas.*` / card | planned | each edit one step, debounced |
| F-CANVAS-6 | Backend switch | The scene is kept; when the device cannot make the asked backend, the choice snaps back | `canvas.set-backend` / card | planned | |
| F-CANVAS-7 | XR | Shown where WebXR exists, always, or never | `canvas.toggle-xr` / toolbar | planned | untried on a headset |
| F-CANVAS-8 | Canvas keys | Spin, rock, reset view, illumination, fly mode, movement keys, snapshot keys; the canvas's own bindings, never overridden by commands | canvas bindings / Help | planned | |
| F-CANVAS-9 | Views | The plugin's canvases are views with ids (`'main'` first); cameras, canvas settings, pointer events, camera commands and the session's cameras are keyed by view; a one-view host never names one | `plugin.views`, `attachCanvas` → `StructView` / the stage | new | v6 has one view (`views.max`); the API is plural so more need no break |
| F-CANVAS-10 | Several viewports of one scene | Two or more views drawing the one scene with their own cameras (split view, picture-in-picture, a fixed overview) in one graphics context | views / the stage's split | deferred | trigger: v6.x, after slice 1; no data-model change |
| F-CANVAS-11 | A scene per view | Per-view visibility and representations | — | deferred | trigger: 7.0 (the author: "changes the data model a lot"); designed then |
| F-CANVAS-12 | Look and device | Canvas settings are either the look (saved in the session, undone, per view) or the device's (a preference, never saved or undone); the settings card marks the device's | canvas model per view, settings model / canvas settings card | new | |
| F-CANVAS-13 | Camera rules | Reset frames the visible scene, frame the selection, orient to axes; the first load into an empty scene frames it; every move is a transition of a configured duration, a cut under reduced motion, interrupted by a gesture | `models.camera`, `camera.*` / toolbar, keys | planned | refines F-CANVAS-4 |
| F-CANVAS-14 | Camera history | Every camera move that is not a drag in progress is kept (bounded); Back steps it; Reset is never triggered by a stray click or Escape | `camera.back` / B, alt+←, canvas menu | new | review 1, A5 |
| F-CANVAS-15 | Canvas overlay | Legends and scales in the stage's corners (built-in and extensions'), out of the center; optional in the image | overlay place / stage corners | new | extensions' place "Canvas overlay" |

## Commands (CMD)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-CMD-1 | Everything a command | Every operation of the plugin has a command (id, title, params, `when`), or an explicit reason it has none; buttons, menus and keys name commands | command registry / none | planned | |
| F-CMD-2 | Command menu | Cmd/Ctrl+K: recent, groups, commands by category; fuzzy search over titles and aliases; rows with icon, matched letters, why it cannot run, key; blocked ones say why | command manager / palette | planned | |
| F-CMD-3 | Command as a sentence | Params as an inline sentence with completions, Tab and Enter; an Options fold (its head "N changed" when any differ; visual-language.md, B3); a failure keeps it open with the error | invocation model / palette | planned | |
| F-CMD-4 | Commands with their own form | A command supplies its own form under the sentence (representation types with options; color themes painted on the structure, grouped, with legends); the input keeps focus and keys | form views by command / palette | planned | the author's edge case |
| F-CMD-5 | Commands with non-flat params | A command whose params are not flat (groups, mapped unions, lists) opens as a full form: in the palette's Options fold by the complete params form (a card besides for a few long ones), never silently at defaults | params form in a dialog / palette, card | new | |
| F-CMD-6 | Open where it lives | A command with a panel offers it beside Run (Alt+Enter): the card or tab opens at the section | `view.open` / palette | planned | |
| F-CMD-7 | Preview and count | The highlighted row previews in 3D and shows its count | command preview / palette | planned | |
| F-CMD-8 | Target fields | Target text completes keywords, addresses and queries; broken queries explained; examples filled for editing | command formats port / palette fields | planned | |
| F-CMD-9 | Prefixes | Extensions add prefixes that turn the menu into another list (a script dialect, a quick select) | prefix contributions / palette | planned | |
| F-CMD-10 | Shared group arguments | A group's argument shown once (Select's mode) and applied to whichever command runs | command groups / palette | planned | |
| F-CMD-11 | Generated commands | Commands from the loaded data (per query, entity, chain, residue, element), made on demand; bindings to them accepted before anything loads | lazy commands / palette | planned | |
| F-CMD-12 | Keys | Defaults per command; scopes (global, canvas, panel), nearest wins; only the focused viewer reacts; text fields take only Cmd/Ctrl chords | keymap / none | planned | |
| F-CMD-13 | Remapping | Three layers (default, host, person); Help's "Change keys" records a chord, clears, resets, gives a key to a keyless command; conflicts listed | keys model / Help | planned | |
| F-CMD-14 | Help | Basics, command shortcuts with remapping, canvas bindings | help content / Help tab | planned | |
| F-CMD-15 | Desired-state results | Results never throw: ok or a code (invalid, blocked, unavailable, not-found, ambiguous, confirm, aborted, failed) with message and hint; the same call twice changes nothing; switches take the wanted state | command results / status | planned | |
| F-CMD-16 | Agent tools | The commands exposed to a language model, with an Ask row in the palette | none / none | deferred | the author: no agent support in this version, still command-driven; trigger: the author asks |
| F-CMD-17 | One editor registry | Every surface that edits params (the command menu's sentence and fold, the inspector, Settings, cards) draws them with one form and one registry of editors: by command, by provider (a representation, theme or property contributes a quick view and an editor of its params), by field format, by param type; an extension's editor shows up wherever its params do | none (a viewer part) / the registry in the viewer spec, extensions' viewer parts | new | headless hosts draw their own; edits are always commands |
| F-CMD-18 | The complete params form | Every parameter type drawn, nested: groups as folds with what differs from the defaults, mapped unions switching in place, conditioned params, object lists, color lists, intervals, transfer functions, vectors, files, queries, node refs; a param no editor claims shows its value and where to edit it | `@molstar/ui` forms (model headless) / the form view | new | an addition to `@molstar/ui` (packages) |
| F-CMD-19 | Dry run | A command whose effect is computable without the engine (pure presets, the plugin's own levels) says what it would change, changing nothing | `run(id, args, { dryRun: true })` / previews | new | plugin-context.md, Commands and undo |
| F-CMD-20 | File keys | mod+S saves the session file, mod+O opens one, mod+E opens the image export | keymap / global | planned | review 1 |

## History (HIST)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-HIST-1 | Undo and redo | One history for every undoable step, as plugin-context.md's undo table says: the scene, the look, sequence edits, hidden contents, opening or clearing a session; never camera, selection, focus, mode, frame, snapshot steps applied or the snapshot list's edits, panels (those keep their own short histories: selection Restore, camera Back, the list's Restore step); a failed run restores its checkpoint; undo while a commit runs is disabled with the reason | `history.*` over the engine's checkpoints / History, mod+Z | planned | |
| F-HIST-2 | One stack with Seq\* | Sequence edits and the scene share one undo stack | history participants / none | new | |
| F-HIST-3 | History panel | Steps newest first: origin, what it targeted and changed, undone ones struck through; Undo, Redo; older steps "Too old to undo"; pages | history model / History tab | planned | |
| F-HIST-4 | History budget | Checkpoints are bounded by `config.history.limit` steps and `config.history.maxCheckpointBytes`; past the bytes the oldest are dropped, said once | history limits / status, Settings | planned | |
| F-HIST-5 | Changes outside commands | Plugin changes made outside the commands make earlier steps unsafe; History says so | history invalidation / History | planned | |
| F-HIST-6 | Session record | Every finished run, undo, redo and session open, clear and save recorded in memory, values summarized; kept to the browser on request; read-only reopening | record model / History | deferred | trigger: the author decides whether a record without agent turns is worth keeping |

## Log and status (LOG)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-LOG-1 | Log | Every status message with detail and timing, plugin lines and warnings; bounded; filters (all, messages, per source, problems) and a text filter | log model / History's second half or a Log tab | planned | |
| F-LOG-2 | Toasts and tasks | Plugin messages and tasks reach the status column; long tasks show progress and Cancel | status bridge / status | planned | |
| F-LOG-3 | Cancel any run | Every run takes a signal; a cancelled run changes nothing; long ones show Cancel | `RunOptions.signal`, tasks / status column | planned | |
| F-LOG-4 | Codes for programs | A failure has a class for control flow and a specific code with message and hint; every code cataloged | results / none | planned | |
| F-LOG-5 | Issues of an open | What an open or load skipped or changed, as log entries with the open's context; "Show issues" lists them | `plugin.issues` / toast action, Log filter | planned | |

## Settings (SET)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-SET-1 | Settings panel | Appearance, camera, interaction, performance, viewer (undo each step), behaviors, advanced, then extensions' settings and Storage; edits debounced and applied as one step; forms not overwritten while edited; groups without a canvas hidden | `settings.get`, `settings.set` / Settings tab | planned | |
| F-SET-2 | Validated settings | A patch is checked deeply; unknown names fail with the allowed keys; "already so" changes nothing; settings Undo cannot restore say so | settings model / none | planned | |
| F-SET-3 | Viewer options | One definition read by creation, the URL and Settings: renderer, canvas, palette, data providers, UI (sequence, history, remote states, home when empty, splash, XR, pause when idle, hover label, undo steps, buttons) | options / Settings | planned | |

## Export (EXPORT)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-EXPORT-1 | Export card | A toolbar button or mod+E opens a card in the panel's place: Image \| Animation on top (icon and word, full width), the frame previewed in the card, the output's options, its footer; Camera folded; other exports (models, geometry) as sections below | export model / card | planned | session saving is a file action, not here |
| F-EXPORT-2 | The frame on the canvas | While the card is open the exported frame is drawn on the canvas (outside dimmed, size and aspect, the crop box with handles and its size); settles after a rest; what it shows is what renders | frame model / canvas overlay | planned | replaces a small preview |
| F-EXPORT-3 | Image size | Viewport, HD, Full HD, Ultra HD, 8K, or custom (128–8192 px a side), rendered at that size whatever the canvas | `export.image` / size choice | planned | |
| F-EXPORT-4 | Format, transparency, overlays | PNG, JPEG, WebP with quality; transparent background (PNG, WebP); axes and scale line | `export.image` / fields | planned | |
| F-EXPORT-5 | Crop | None, Auto (to the content once settled), or a box dragged on the canvas, resized and moved by keys; shared by image and animation | `export.image` / the frame overlay | planned | auto |
| F-EXPORT-6 | Download and copy | Save with a name (bad characters replaced, extension added, else from the loaded entries) or copy to the clipboard; the result says the name and size | `export.image`, `export.copy-image` / buttons | planned | |
| F-EXPORT-7 | Exports are not steps | Exports change nothing in the scene, run one at a time, and restore the helper settings they changed | export queue / none | planned | |
| F-EXPORT-8 | Camera section | The camera's position, target, direction, up, distance, field of view, live; copy as a MolViewSpec camera | camera model / section | planned | |
| F-EXPORT-9 | Viewport state | Export camera and canvas settings as a file; load one from a file, pasted text, a saved session's camera or a MolViewSpec camera | `export.viewport`, `export.load-viewport` / section | planned | |
| F-EXPORT-10 | Outputs | Image is built in; extensions add outputs (an animation, encoded as video) as the other side of Image \| Animation, sharing the frame (size, crop, axes, scale) | exporter contributions / Image \| Video | planned | |
| F-EXPORT-11 | One image path | Screenshots, previews, video frames and headless images take one path: frame, offscreen render (tiled past the device's limit), overlays, crop, encode; the scene untouched | `export.image`, `StructView.image` / export card | new | tiling is an engine addition |
| F-EXPORT-12 | Print size and legend | Image size as a print size (mm or in at a DPI); an optional legend of the color themes in use | `export.image` (`print`, `legend`) / export card | new | review 1 |

## Sessions (SESS)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-SESS-1 | The session as a tree | A session is one tree in the Mol\* tree language (JSON by default, MessagePack for large data, S-expression printing to inspect): the scene, the snapshots, the view state that is saved, references to data | session codec / none | new | session draft |
| F-SESS-2 | Save | A state (how to rebuild the scene, data by address) or a session (with its data, one archive); a name; what to include (data, camera, canvas, component options, selection, animation, interactivity); the result says the size | `session.save` / Export section | new | in the new format; a file action (Save, Save as, mod+S), not in the export card |
| F-SESS-3 | Open | A state or session from a URL, data, file or state-server id; kind from the parameter, the name, then the content; replaces the scene; loads lazy extensions owning its nodes first | `session.open` / Home, drop, Export section | new | |
| F-SESS-4 | Open v5 sessions | `.molj` and `.molx` files translated on open into the new tree, with a report of what could not be translated | translator / same as open | new | never written |
| F-SESS-5 | Partial open | A session whose parts cannot all be made opens with a warning (count and the first error); one where nothing could be made fails with a hint | session loader / status | planned | |
| F-SESS-6 | Clear | Removes everything loaded, with an inline confirm; turns per-step undo back on | `session.clear` / Home | planned | |
| F-SESS-7 | Held files limit | A session whose held files pass the host's limit fails naming the file and size, and points at the state | `session.save` / result | planned | |
| F-SESS-8 | Remote states | With the setting on: list the states on a state server (pinned first, then newest), open (one step), upload the current state (name, description, play on load), remove; the server address is editable | `session.remote.*` / card, Home section, Export section | planned | off in the library, on in the app |
| F-SESS-9 | Light restore | Optionally, the tab's scene without data is kept after each step and brought back on a reload with nothing to load | restore store / none | planned | the app with `?restore` |
| F-SESS-10 | Share link | A link that opens the same entry (or entries by id) and the same view: the camera and the representation preset as URL parameters; a scene that is not reproducible from public ids says so and offers the session file | `session.share-link` (output) / Share in the toolbar's menu | planned | within security.md's rules; the session itself stays a file (a link never carries data) |

## Snapshots and stories (SNAP)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-SNAP-1 | Snapshot list | Named snapshots: add (with what it includes), apply, retake, rename, key, Markdown description, show-for time, reorder (drag or Alt+Up/Down), remove, clear; thumbnails; keys unique | `snapshot.*` / Snapshots tab | planned | |
| F-SNAP-2 | Snapshots are viewing | Applying and stepping is not an undo step; the list's edits are saved but not undone (the last removal has Restore) | snapshot model / none | planned | plugin-context.md's undo table |
| F-SNAP-3 | Playback | Play the list (wraps; a delay per list or per snapshot); previous and next keys | `snapshot.play`, `.stop`, `.next`, `.previous` / deck | planned | 1.5 s |
| F-SNAP-4 | Story card | A persistent card with the step row, the current description rendered with links to snapshots and commands, a transition scrubber, audio controls; opens by itself when a load brings two or more snapshots or one with a description | story model / card | planned | |
| F-SNAP-5 | Transitions | A snapshot may carry a transition (frames); it autoplays and can be scrubbed | `snapshot.seek`, `snapshot.set-transition` / scrubber | planned | |
| F-SNAP-6 | Commands in descriptions | Links in a description run commands (focus, apply a snapshot, visibility) and on-load commands run once when applied | link reader and link table (markdown.md) / Markdown view | planned | the engine's dialect; only commands flagged safe (F-SEC-4) |
| F-SNAP-7 | Hover links | A description's links light their parts on hover (refs, a query) and focus them on click, from mouse, keyboard focus and touch | link table, `link` highlight channel / Markdown view | planned | markdown.md |
| F-SNAP-8 | Inline swatches and palettes | Color swatches and palettes drawn inline in a description; extensions add inline renderers | renderers / Markdown view | planned | markdown.md |
| F-SNAP-9 | Narration | Audio a description links to plays, pauses and stops, read through the policy; one player, kept across steps | `audio.*`, `models.audio` / the Story card's audio bar | planned | markdown.md |

## Security (SEC)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-SEC-1 | Asset policy by origin | Every read is judged by who asked (the person, the host, URL parameters, an opened file, a link): schemes, hosts, private network, credentials, redirects, size and time; a refusal is an issue on its source | policy over the assets port / none | new | defaults by host |
| F-SEC-2 | Unknown hosts in a file | Opening a file whose locations name hosts outside the list asks once, listing each host and what it reads, before anything changes; headless and embedded refuse | policy, `session.open` / the prompt | new | |
| F-SEC-3 | Bounds | Everything a file sizes is bounded and refused before allocating, each bound configurable | readers / issues | new | |
| F-SEC-4 | Safe links | Links and on-load commands run only commands flagged safe (view effects and reads); others render as text naming the command | `safe` flag, origin `link` / Markdown view | new | narrows F-SNAP-6 |
| F-SEC-5 | Plain text from data | Every text from data is shown as text, control and bidi characters stripped, cut with the full text on hover; Markdown only where the format says, without HTML | none / every view | new | EC-229 |
| F-SEC-6 | Locations redacted | A location in a message, an issue or the log is written without credentials, query or fragment | reporting / Log, status | new | security.md {#redact-locations} |

## URL parameters (URL)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-URL-1 | Load parameters | After ready, in a fixed order: snapshot id or URL, structure URL, MolViewSpec URL or data, database ids, any URL, SeqViewSpec URL last; `all-models` and `assembly` modify loads | URL reader in the app / none | planned | |
| F-URL-2 | Renderer, canvas and data parameters | Pixel and pick scale, transparency, resolution, power, backend, antialiasing, illumination, background, focus behavior, palette, providers, streaming, state server | options from the URL / none | planned | invalid values ignored |
| F-URL-3 | UI parameters | Collapsed panel, fullscreen button, hidden rail, splash, restore, debug and timing modes | options / none | planned | |

## Preferences and storage (STORE)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-STORE-1 | Preferences | Theme (once changed), layout, key remaps kept between visits only when the composition passes a store (the app's `browserStorage()`; the plugin keeps nothing by default), each versioned and bounded; blocked storage fails nothing | stores (the `storage` port) / none | planned | persistence.md |
| F-STORE-2 | Kept layout | Docks, sizes, pin, hidden tabs, open tabs kept and restored; host parts stay the host's; Reset layout | layout store / shell | planned | not for the embedded layout |
| F-STORE-3 | Storage view | What the viewer keeps with size and age; forget one or everything; "keeps nothing" when no store is passed | `storage.*` / end of Settings | planned | |
| F-STORE-4 | Recents | The ids, URLs and file names a person loaded, newest first, reopened from Home; no contents, no credentials; off by a setting | `recents` store / Home | planned | |
| F-STORE-5 | Sessions kept in the browser | Save a session into this browser and open it later, within a budget; past it, the hint to download | `sessions` store, `session.save({ to: 'storage' })` / Session card, Home | planned | |
| F-STORE-6 | Clear stored data | Forget one store's item, a store, or everything kept under this viewer's key | `storage.forget`, `storage.clear` / Storage view | planned | with F-STORE-3 |
| F-STORE-7 | Two tabs | Tabs with the same viewer share what is kept; a change in one is seen by the other | stores re-read on another tab's write / none | new | |

## Host API (API)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-API-1 | Create in a page or headless | Create the viewer into an element (its own shadow root) or with no DOM; a headless plugin may render images | `createStructPlugin`, `createStructViewer` / none | planned | composition draft |
| F-API-2 | Call commands | A host runs any command by id with params and gets its result; groups several calls as one step, all or nothing; raw plugin work as one opaque step | command API / none | planned | |
| F-API-3 | Read state | Read-only models a host subscribes to: scene, selection, focus, hover, camera, history, status, busy, empty | reactive models / none | planned | |
| F-API-4 | Events | Hover, click, error | plugin events / none | planned | |
| F-API-5 | Camera stream | A camera snapshot, change events and a silent set, to link several viewers | camera model / none | planned | |
| F-API-6 | Custom element | An element taking a spec, a theme and an entry, with ready and error | element in the viewer / element | planned | |
| F-API-7 | Several viewers on a page | Each its own keys, languages, persistence key (a second with the same key refused); keys go to the focused one; live canvases bounded, out-of-view ones released | page registry / none | planned | |
| F-API-8 | Dispose | Everything made is disposed in reverse; a failed creation undoes what it made | lifecycle / none | planned | |
| F-API-9 | Parts mountable alone | The scene tree, the inspector form, the theme picker, the type strip, the sequence band, the command menu and the image export mount on any element without the shell | `@molstar/struct-viewer` exports / any page | new | review 1; views.md |

## Composition (COMPOSE)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-COMPOSE-1 | Spec composition | A viewer is composed from one plain-data spec: ordered lists, nothing resolved by name, a fresh default from a function | spec / none | planned | composition draft |
| F-COMPOSE-2 | Minimal plugin | A composition that loads and draws a structure with no optional feature, extension, sequence view or UI | minimal spec / none | planned | |
| F-COMPOSE-3 | Custom UI | A host drives the plugin's models and commands with its own views, or replaces some of the default views | views over models / none | planned | |
| F-COMPOSE-4 | Parts and overrides | Every part has an id; `null` removes it, a value patches it; an id nobody registers fails at creation; removing a command removes its keys and buttons | parts registry / none | planned | |
| F-COMPOSE-5 | Lazy extensions | An extension declares a stub; first use loads it, checks it against the stub, replays the call; failure restores the stub and a later call retries | extension host / Retry placeholder | planned | |
| F-COMPOSE-6 | Mount at runtime | An extension mounted on a running viewer returns its removal | extension host / none | planned | |
| F-COMPOSE-7 | Default composition app | The full default composition with URL options, preferences and the extensions | none / `apps/struct-viewer` | new | the app is the default composition |
| F-COMPOSE-8 | Dynamic DB example | A demo of loading a whole database dynamically | none / none | dropped | the author: "we can drop the Dynamic DB example" |

## Theme (THEME)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-THEME-1 | UI themes | Light, dark, blue, high contrast, auto; a rail button; kept once changed; tokens a host may override | theme option / `@molstar/ui` themes | planned | |
| F-THEME-2 | Style isolation | The viewer's styles in layers scoped to its root; host styles outside win; coexists with other Mol\* UIs on a page | none / styles | planned | |

## Accessibility (A11Y)

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-A11Y-1 | Keyboard | Every view usable without a pointer: the palette a modal combobox, trees ARIA trees with roving focus, cards trap and restore focus, the rail a tablist, visible focus | none / views | planned | |
| F-A11Y-2 | Screen readers | The canvas has a text alternative (what is loaded, selected, focused); one polite live region for results; every control labelled | scene description / live region | planned | |
| F-A11Y-3 | Pointer-free 3D | Selecting, measuring and focusing take typed targets | commands / palette | planned | |
| F-A11Y-4 | Touch and size | Long press for the label; targets at least 24 px (44 px compact) | none / views | planned | |
| F-A11Y-5 | Contrast and motion | Status colors at 4.5:1, a high-contrast theme, no meaning by color alone, reduced motion honored | none / styles | planned | |
| F-A11Y-6 | Reorder without dragging | Every drag-to-reorder list has Move up and Move down in its row menu | none / lists | new | |

## Extensions (EXT-…)

One area per supported extension: where its UI goes, and its rows.

| Id | Feature | What (invariant) | Plugin / UI | Status | Notes |
|---|---|---|---|---|---|
| F-EXT-ANVIL-1 | Membrane | A row "Membrane" under applicable structures (protein chains of 15 residues or more): eye shows the planes, a line "N Å thick"; body: planes, rims, dashed rims, opacity; "Fit…" opens the algorithm's settings as a command form; computed locally with a busy state | `membrane.*` / Other row, command form | planned | |
| F-EXT-SYMM-1 | Assembly symmetry | A row under PDB assemblies: eye shows the axes, a line ("C2 axes", "N symmetries"); body: a symmetry select (C1 left out), Color by cluster; a hint before the fetch, an empty state for C1 only | `assembly-symmetry.*` / Other row | planned | a network fetch |
| F-EXT-BG-1 | Background styles | Extra background styles (radial gradient, an image, a skybox) in the background choice, with their image parameters | registry entries / canvas settings | planned | |
| F-EXT-BOND-1 | Bond order perception | A bonds provider with modes auto and force | provider / Bonds field | planned | |
| F-EXT-CMDL-1 | Script console | A Console tab: a transcript (status, dialect, command, time, output lines with hints, edit and run again), examples when empty, a composer with a live line of what Enter will do, completions, history, dialect switch, file drop | console model, `script.run` / Console tab | planned | |
| F-EXT-CMDL-2 | Script prefixes | `pymol `, `vmd ` and `!` in the command menu with what the line will do | prefix / palette | planned | |
| F-EXT-CMDL-3 | Script files | `.pml`, `.tcl`, `.vmd` opened or dropped; a submission is one step, all or nothing | format / drop | planned | |
| F-EXT-DEBUG-1 | Debug helpers | Developer overlays (bounding spheres, clip shapes, normals, edges) as checkboxes, shown only in debug mode | behavior params / Settings section | planned | |
| F-EXT-DNATCO-1 | NtC annotations | Confal pyramids and NtC tube representations, NtC color themes with a per-class color map and legend, presets, hover info | registry entries / representation and theme pickers, legend | planned | the color map editor is a custom parameter UI |
| F-EXT-G3D-1 | Genome 3D | Load `.g3d` (file or URL); a resolution select in the model's settings; haplotype components; genomic position in the hover label | format, presets / load forms, inspector | planned | |
| F-EXT-GEO-1 | Geometry export | A Geometry section in Export: GLB, STL, OBJ, USDZ (with what each keeps), name, Download with progress and Cancel | `geometry.export` / Export section | planned | |
| F-EXT-INTER-1 | Interactions | A structure section: kinds, style per kind (color, size, dashed, arrow), thresholds, Compute with progress, counts per kind with show and hide; custom interactions between two structures | `interactions.*` / Other row, inspector | planned | |
| F-EXT-JSONCIF-1 | JSON-CIF | Load JSON-CIF files | format / load | planned | |
| F-EXT-JSONCIF-2 | Ligand editor | Edit atoms and bonds of a ligand | none / none | deferred | trigger: an application that needs it |
| F-EXT-KIN-1 | Kinemage | A Kinemage tab shown while a kinemage is loaded (opens when one loads): views (click applies), frames, masters, groups and subgroups with eyes; "Next frame" with a choice of sequence | `kinemage.*` / conditional tab | planned | |
| F-EXT-MA-1 | Quality colors | Confidence (four bands) and QMEAN themes; an automatic quality preset for models that carry a score | registry entries / theme picker | planned | |
| F-EXT-MA-2 | Confidence track | A confidence track under the sequence letters, its coloring and legend | sequence track / band | planned | |
| F-EXT-MA-3 | PAE card | A card with the predicted aligned error heat map: a structure picker when several, chain bands, confidence strips, a crosshair that highlights both residues, click selects the pair, a dragged box marks both ranges (rest dimmed); mean error; an empty state with Fetch buttons | `pae.read`, `pae.fetch`, marks / card | planned | the map drawn as an image |
| F-EXT-MA-4 | PAE row and button | A PAE row under each structure ("149 residues · 2 chains" or "Not loaded · service"; click fetches and opens the card) and a toolbar button while a model has or can fetch one | rows, toolbar item / Other row, toolbar | planned | |
| F-EXT-MESH-1 | Mesh streaming | Off, Select, All; detail levels; segment list with color, opacity, visibility | `meshes.*` / within the volume and segmentation panel | planned | with F-EXT-VOLSEG-1 |
| F-EXT-MODEL-1 | Model export | A Models section in Export: mmCIF, BinaryCIF, PDB; only the selection; several structures as a ZIP; warnings surfaced | `models.export` / Export section | planned | |
| F-EXT-PDBE-1 | Validation from PDBe | A quality color theme (issue count or one issue), hover text, preferred assembly, domain annotations | registry entries / theme picker, annotations | planned | |
| F-EXT-RCSB-1 | Validation report | Geometry quality, density fit and random coil themes with legends; a clashes representation; "Select residues with clashes"; report from the server or a file | registry entries, commands / annotations, pickers | planned | |
| F-EXT-SBNCBR-1 | Partial charges | A charge color theme with range, a charge-set select, a legend, charges in the hover label | registry entries / theme picker, inspector | planned | |
| F-EXT-SBNCBR-2 | Tunnels | Load tunnels (PDB ids, UniProt accessions, a URL); a list with label, type, color, eye, focus | `tunnels.*` / Home section, Other row | planned | |
| F-EXT-VIDEO-1 | Video export | The export card's Animation output: the animation and its parameters, duration, frame rate, format, quality, name, under the shared frame; Render with progress, Cancel | `video.export`, `video.cancel` / Export output | planned | |
| F-EXT-VOLSEG-1 | Volume and segmentation | Load an EMDB, EMPIAR or IDR entry from its server (entry id with its prefix added); a panel shown while an entry is loaded: fitted models, volume type and opacity, segment opacity, a virtualized segment list (select, hover, eye), the selected segment's annotation with external references | `volseg.*` / conditional tab, load form | planned | |
| F-EXT-VOLTOOLS-1 | Volume masking and segmenting | Draw polygons over the canvas from any angle to make masks and bodies; export masks | none / none | deferred | trigger: the author asks; today only an example application |
| F-EXT-ORB-1 | Molecular orbitals | Orbital picker, grid quality, lobe colors and iso levels, progress | none / none | deferred | trigger: the author asks; no viewer UI today |
| F-EXT-WWPDB-1 | Chemical components | Load a component by id; a preset form (ideal, model or both coordinates; original coordinates; aromatic bonds) | format, preset / Home form, inspector | planned | |
| F-EXT-WWPDB-2 | Struct_conn | A list of a structure's connections (id, type, partners) with Inspect and Clear | `connections.*` / Other row, list | planned | |
| F-EXT-ZENODO-1 | Zenodo import | A Home section: record id, DOI or link, List files; title with clear; file rows (name, kind, size, Load); a topology and coordinates pair loads as a trajectory; ZIP files open | `zenodo.list`, `zenodo.load` / Home section | planned | |
