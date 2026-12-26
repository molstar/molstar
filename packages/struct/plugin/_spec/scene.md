# Struct\* plugin: scene, selection, focus

Part of the specification indexed in [README.md](README.md).

## Scene

`plugin.models.scene` (`src/models/scene.ts`): the scene as data, derived from the engine's data tree; the tree is the
truth, the model holds caches only.

- **Derived per changed cell.** The bridge's write of an update names the cells changed and removed; only those are
  derived again, parents first. A write it missed (a revision skipped) derives every cell. Why: the cost follows the
  change, not the scene (≤ 1 ms for one change at 10,000 cells, quick; at 100,000, heavy).
- **Nodes by the cell's ref**, so an id is stable across saves, opens and switches. A node's `parent` is the scene
  parent (plumbing skipped), its `group` its place under a structure (`components`, `other`, `entities`). Its `version`
  moves when its derivation, its transform's version or its object changes; caches key on it.
- **Who is told**: a node's state when it changes; its parent's children list (the list holds the nodes); nothing else.
  A one-cell change tells one node and one list.
- **Siblings in the tree's order**: a children list follows the engine tree's child order (each node's path of child
  indices), so a node made again (an undo, a session) sits where its cell is, not last.
- **Plain labels**: `label` is the cell's label or the kind's (a root structure: its entry id); "1CBS (2)" is the view's
  (`sceneDisplayLabels`: by the model each shows where those differ, else the second and later of one label numbered,
  never a label a sibling has), never stored, never used to address.
- **A row's `opens`** is its kind's (the command that opens its view); `fetch` says a row's service is fetching or
  failed; a lazy group's `group(id, name)` is `idle`, `pending` or `ready` with a count.
- **One state a question**: `node(id)`, `children(id, group?)`, `facts(id)`, `group(id, name)` give the same state while
  the node is there, dropped with it (a node made again has new ones; an id that is no node, a new one a call). Why: a
  React view asks in its render, and a new source each time subscribes again.
- **Tags** starting `struct:` are the plugin's own (a component's target) and kept off `SceneNode.tags`.

### Read a node

`scene.read-node { node, committed? }` (`features/scene/read-node.ts`): a node's own params and their definition
(`SceneNodeParams`, on the cell's data), what a view's form edits, committed ⊕ pending (`composeCell`: an open
transaction's value at its param path laid over, Models › Overlay), the engine's alone with `committed`; a structure
representation's definition lists the look's catalog, the choices not loaded yet in `pending` (Themes › Catalog); `null`
for a node without params; a ref that is no node is `struct.scene.not-found`. A read: safe, not recorded, no step. Why:
a view never reaches the engine, and an inspector's full form is the cell's own params. What is picked is the view's,
never the plugin's: two panes pick apart, and a host's or an agent's run never replaces a person's pick (`scene.pick` is
the canvas's: what is under a point). A param's edit is `models.scene.editParam(ref, path, update)`: a transaction on
`cell:<ref>/<form path>` sent through the kind's update command (`{ ref, path, value }`, the path dotted), each send
naming only where it parts from the one before (the deepest key; a mapped value whose case changed, whole). Why: a row
of a mapped param sets the param whole (its form path is the param's), and the command records one changed path.

### Kinds

- **A registry** (`kinds`, `registerKind`): the first kind whose `match` takes a cell makes its node; registered kinds
  are tried before the built-ins (a later one first), and registering derives the scene again. A cell no kind matches is
  plumbing and **hidden**, never an "unknown" row (`scene.describe { hidden }` lists them).
- **The built-ins** (`src/models/scene-kinds.ts`): a structure from a model or a trajectory (a root), a component (in
  its structure's Components), a structure representation (under its nearest node), measurements (roots), a volume and
  its representations, a particle list and its representations, a shape. Data, parse, trajectory, model, a conformation
  transform, the model's and the structure's custom-properties nodes (every load's): plumbing, looked through (what
  hangs from a structure hangs from its properties node); the State tree shows them as v5 does (decorators).
- `parent` is a ref, `skip-to-parent` (the nearest ancestor that is a node) or undefined (a root);
  `CellView.structureRef` is the nearest structure-kind ancestor.
- **An update command** (`update`, optional; the node's `update`): the command that edits a node's params by
  `{ ref, path, value }`, as `representation.update` does; the viewer's inspector draws the full form for a node with
  one. An extension's kind gives its own (Assembly symmetry's axes: `assembly-symmetry.set-axes`), registered from its
  `init` (`ctx.models.scene.registerKind`), gone with it. Why: an extension's node is edited where every node is, with
  no viewer code of its own.

### Visibility

- A node's `visible` is its cell's own eye (`isHidden`), committed ⊕ pending: an open transaction on
  `cell:<ref>/visible` (`models.scene.edit(ref, 'visible')`, sent as `scene.set-visibility`) is every reader's at once;
  `committed(ref)` the engine's. `scene.set-visibility`, `component.set-visibility` and `representation.set-visibility`
  set it as desired state (`config.scene.visibilityUndoable`: a commit, coalesced per gesture, or view state).
- **An entity's eye rewrites only what changes** (`contents.set-visibility`): the hidden contents are the structure
  cell's `hiddenParts` flag (each content as JSON, with what a text said then as `was`: its words may say something else
  when it is shown again, or nothing; an older session's `struct:contents-hidden:` tag read and dropped at the next
  change), never a tag: a tag is a version, and a version on the structure marks its whole subtree `pending` (the tree
  flashed loading). A component is rewritten only when its target holds the content and its compiled type differs; the
  others keep their version. A component the hide empties clears its subtree to `ok` (core reconcile.md §5): its
  representation's row says what it is, never loading.
- **What is drawn follows every eye on the path**: hiding a structure hides its descendants' drawing without changing
  their eyes; showing it draws exactly those whose eyes are on (`features/scene/visibility.ts`, after each update). Why:
  the engine draws a representation by its own cell's eye only, and a group's eye must restore what it hid.

### Current structures

`current` by `config.scene.current.rule` (default: named, focused, the selection's, every visible); `currentRule` says
which chose; `resolveStructures(named)` answers a target that names structures: all of them gone, none
(`struct.target.no-structure`), never the next rule's. One that never came (its file is missing) is no default, of any
command. Why: a component of a removed structure was made, empty, in another. The selection model feeds the focus and
the selection's structures (`connectCurrent`).

### Numbers

Each structure has a number (`models.scene.numberOf(ref)`; ChimeraX's `#1`): from 1 in the order loaded, its own from
when it is made to when it is gone, whatever it shows. One place gives them (`models/scene-numbers.ts`), by one rule: no
two have the same, none moves, and one that is gone gives its number to nothing else until nothing is open. What is made
in place of another has that one's: `structure.apply-hierarchy` says which (`scene.makeAgain`), else what goes as others
of its file come. An entry opened as a structure for each of its models has `#2.1`, `#2.2`, by their places, and `#2` is
all of them: a place stays when it shows another model (`structure.set-model`), and when it is all that is left. A
further copy of one model (two `structure` nodes of one file in a MolViewSpec document) has a number of its own. What a
saved view or a step brings back has the number it had when it was saved, if no open structure has it, else the next new
one (`scene.bringBack`; the step keeps them, plugin › Session › Snapshots). Which model each shows is in its name, where
that tells some of one name apart: `#2.1 1GRM model 3` (`sceneDisplayLabels`). Why: a removed `#1` must not make `#2`
another's, and a script that starts from an empty scene must find `#1`. They are a checkpoint level
(`structure-numbers`), so an undo and a redo give them back (restored before the scene's list follows the tree, so
numbered when next asked); a session holds them only where they are not 1, 2, 3, what an open gives anyway.
`scene.describe` always says them. A structure's row in the Scene panel begins with its number only while it is of use
(`numbersShown`): several structures are open, or a text that names them by it is in use (`useNumbers()`: ChimeraX as
the plugin's language or the Console's); its menu copies it always (`core.node.copy-number`). Why: `#1` before the one
structure of a PyMOL user's page says nothing.

### Facts and lazy groups

- `facts(id)` is `'pending'` until computed; a read never computes: the pass (counts, chains, entities, ligands, one
  pass over the units) runs off the frame (`schedule`, a macrotask) and is cached by the node's version. 1,000,000
  atoms: the read under 1 ms, the pass about 20 ms (heavy).
- `SceneFacts.polymerLengths` (when the structure has a polymer): the longest entity sequence of each polymer kind, the
  presets' fact (Look) for a Scene other row's `when` (ANVIL's Membrane).
- `SceneFacts.densityMap` (one model whose file says it has a map, or may have one: the engine's own judgement of what a
  map server can be asked for): Scene's Density row tells a read that failed from an entry with none.
- `SceneFacts.categories` (when the first model is mmCIF): its categories, the presets' fact (Look) for a section's
  `when` (SB NCBR's Charges: a file that carries partial charges).
- Facts once read stay computed: a new version (a switch, the structure's object made after the read) computes them
  again, never leaving them `pending`.
- **Entities** is a lazy group: `children(id, 'entities')` starts it (a Loading row meanwhile, EC-36), entity rows
  (`<structure>/entities/<entity>`) with their leaves under them; an expanded group is computed again for a new version.
  In a structure of moved copies every chain's id has its operator, the one in place too (`B ASM_1`, its label
  `B | ASM_1`), so a row is one copy's; an id without it means every copy. 2,000 chains list under a frame once computed
  (heavy). The leaves: a polymer's and water's `chain` rows (`…/<label_asym_id>[ <operator>]`, each part of an id
  URI-encoded so a `/` or a space in an operator (a composite `1_555 2_555`) never splits it; `A [B in the file]` where
  the author and label ids differ), a non-polymer's and a branched entity's `residue` rows, one per instance
  (`…/<auth_seq_id><ins>`, `HEM 508 | A [B in the file]`, the words of Interaction › Labels). Why (the author): a
  ligand's chain told nothing, its residues are what one picks; a unit may hold several chains (the engine joins
  waters), so the pass walks chains, not units. A branched entity without a description is named by its saccharides
  (`Man3GlcNAc2`, the most first; one instance counted, never its copies or an assembly's) when each is a known one;
  each saccharide row carries its SNFG symbol (`saccharide`: the shape and colors from the engine's carbohydrate
  constants by its model's component map, a divided shape's second half the engine's secondary color, an unknown
  saccharide SNFG's flat hexagon; its name `β-D-mannose (MAN)` from the chemical component). An Entities row is a node a
  target names (`@<row id>`, Targets).
- The model's pending lazy work is a settle source (`derived`).

### Components

- **A component is a target** (a keyword, `all`, a query, an expression, a bundle, a combination), compiled into the
  engine's component cell (`static`, `script`, `expression`, `bundle`), so the engine re-resolves it when its structure
  changes. The target is kept on the cell (a `struct:target:` tag) for its text and combinations; the params alone give
  it back too.
- **No duplicates where asked**: the same structure and compiled target return the existing component, `changed: false`
  (EC-9), for `component.add { checkExisting: true }` and the commands that make a component on the way
  (`representation.set`, `focus`'s component: they rely on it, so a second run changes nothing). `component.add` without
  it adds another (v5's `checkExisting`, default false: the selection's Make component twice is two); `@<node>` naming a
  component is that component.
- **Modify** combines targets (`union`, `subtract`, `intersect`) as one flat list per operation, never atoms; a target
  already included or subtracted changes nothing.
- `@<node>` names a component (its target), a structure (all of it) or an Entities row (its entity, chain by label id
  and operator, residue by author number and insertion code, as an expression; `scene.structureOf` reads its structure
  from its id); any other ref is `struct.scene.not-found`. Why: Focus, Select, hover and the eye of an Entities row all
  take `@<row id>`, and a row is no cell (the author saw "No structure or component" on its Focus).
- Text a component reads alone: a keyword, `all`, `@<node>`, a MolScript query; other text is the target reader's.
- An empty component is kept (`config.scene.switch.emptyComponents`: `keep`) or removed (`nullIfEmpty`).

### Switches

- **A switch updates the structure cell's params in place** (`structure.set-assembly`, `.set-symmetry`; `.set-model` the
  model cell's index): the structure's id stays, the engine derives what hangs from it again: components re-resolve from
  their targets, representations and their params stay. An assembly without an id is the first one. `set-assembly` and
  `set-symmetry` take the type's own params beside it (v5's whole `type`: dynamic bonds, merge by symmetry, bonds), so a
  changed param on the same type applies; only an equal type is unchanged.
- **A hierarchy preset on a loaded structure** (`structure.apply-hierarchy { structure, preset, params? }`, v5's Source
  panel's Preset, one step): the structure's trajectory loses its models and what hangs from them, the engine's preset
  (5.x's: default, all models, unit cell, supercell, crystal contacts; an id or an alias, registered from a chunk by the
  feature's `init`) builds them again with no representations of its own, then the plugin's representation preset
  (`structure.apply-preset`, the preset's `representationPreset` else `config.presets.defaultRepresentation`) in the
  same group. The structures are new (their refs too): the result names them. One the engine lacks, or a structure
  without a trajectory, is `struct.structure.no-hierarchy`. Why: v5's detail as it was; loads keep their own hierarchy
  (`data.load-*`'s `hierarchy`).
- A transform is the structure's conformation decorator, inserted the first time, its matrix written after; reset writes
  the identity. Inserted, it takes the structure's children under it, so what hangs from a structure is made and found
  under its last decorator (`decoratedParent`: components, streamed density). Why: a moved structure's density was under
  the decorator where the streaming reads looked under the structure, and read as off. A removal takes the structure's
  plumbing up to the first ancestor holding anything else.

### Commands

Every command is desired state (EC-9: the same call twice is `changed: false`) and fails by throwing a coded error (the
catalog's `struct.scene.*`, `struct.target.*`, `struct.component.*`, `struct.structure.*`, `struct.representation.*` and
`struct.view.*` rows).

An update by path (`representation.update`, the volume and particle updates, an extension node's `update` command) goes
through one helper, `setParamPath` (`src/models/scene-edit.ts`): each segment one of the params' own keys
(`Object.hasOwn`: never a prototype's, `constructor` or `__proto__` is no param), a mapped param's `name` one of its
choices (its `params` then that choice's defaults), the leaf checked against its definition where the cell has one (a
number in its range, a select's option, a color, a boolean, …). The definition is the one the update applies with
(`currentDefinition`: the transformer's, built now over the parent's object), never the cell's kept one: a theme or type
registered after the cell was made (loaded on demand) is a choice. A refused edit changes nothing and fails with the
caller's codes: the built-ins' `struct.representation.no-path` and `.bad-value`, an extension's its own. Why one helper:
every path edit refuses the same malformed calls, a host's or an agent's as a form's.

A `representation.update` that changes the type (at `type` or `type.name`) also moves the size theme when it was the old
type's own default (its name and params): to the new type's default (a cartoon's uniform, a spacefill's or a ball and
stick's physical). A size theme chosen on purpose (another theme, or the default's params changed) stays. Why: a
switched type draws as Show as draws it (a spacefill with a uniform size drew every atom one size; the author,
2026-12-06).

| Feature          | Commands                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     | Effect        |
| ---------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ | ------------- |
| `data`           | (the formats' engine entries; loads are the loading area's)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  |               |
| `scene`          | `scene.set-visibility` (a node, or `<structure>/components`: the group's eye), `scene.describe`, `scene.read-node` (Read a node)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                             | commit / read |
| `structure`      | `structure.set-assembly`, `.set-model`, `.set-symmetry`, `.set-bonds`, `.show-unit-cell`, `.remove-unit-cell` (what the eye made removed: Scene's Extras › Unit cell › ⋯ › Remove), `.update-unit-cell` (`{ ref, path, value }`: a unit cell node's params by path, v5's properties; its form edits through `editParam`), `.transform`, `.reset-transform`, `.remove`, `.apply-hierarchy` (v5's hierarchy preset on a loaded structure), `.compute-properties` (`params` by property: v5's per-property params, computed again with them); `.list-properties` (a read: the providers that apply, each `ready` also when the engine's data has it, a failure's issue, its own params; `StructurePropertyRow`) | commit / read |
| `component`      | `component.add`, `.modify`, `.rename`, `.set-visibility`, `.remove`, `.list`; `contents.get`, `contents.set-visibility`                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      | commit / read |
| `representation` | `representation.set` (its `params` the type's own, a group made again for another type: v5's every param; `label` names the component it makes, `replace` removes its other types in the same step), `.update` (a path; a mapped `name` starts from its defaults), `.remove`, `.set-visibility`; `color-by` (its `params` the theme's own, likewise)                                                                                                                                                                                                                                                                                                                                                         | commit        |
| `camera`         | `camera.frame`, `.reset`, `.back` (its own history, `config.camera.historySize`), `.orient`, `.reset-axes` (v5's), `.set-projection`, `.snapshot`, `.set`                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                    | view / read   |
| `canvas`         | `canvas.set` (the look), `canvas.set-shown-background`, `canvas.set-shown-look`                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                              | commit / view |
| `export`         | `export.image` (a dry run: its `ExportPlan`)                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 | output        |

- Camera moves need a view (`when`); `camera.set`, `camera.snapshot` and `camera.frame` work on the pending camera
  headless (plugin › Canvas › Camera); `camera.set-projection` edits the look's camera section (a commit, saved, undone:
  projection and field of view are the look's); a `view` other than `main` is `struct.view.not-found`.
- **The Components group's eye** (F-SCENE-2): `scene.set-visibility` on `<structure>/components` shows or hides every
  component of the structure as the components' own eyes say, and remembers nothing: what is hidden is what each
  component's eye says, so a viewer's cascading eye (viewer › Scene › Tree) and a script agree. A session saved with the
  earlier memory (a `struct:components-hidden:` tag on the structure) reads as the eyes say: the tag is ignored, never
  written, so a run's effect stays what it says. Why: a memory of what a group hid disagreed with the eyes a person
  pressed one by one.
- **Hidden contents** (F-COMP-5): `contents.set-visibility` hides an entity, chain or residue (an Entities row,
  `@<structure>/entities/<entity>[/<chain>[/<residue>]]`) or any target from every component of the structure, kept on
  the structure cell (Visibility); each component selects its target less them, so an emptied one comes back when shown.
  **What an eye says is what is drawn**, after any order of commands:
  - One place compiles them (`features/component/hidden.ts`): an eye's press, and `followHidden` at the end of every
    lane run, in its step (`runs.finish`), and after a trajectory's frame, wherever the atoms under a structure's
    components, the components or the contents changed since it last looked. Nothing hidden, or the same atoms at other
    places (a trajectory's next frame): nothing is compiled. A component leaves out a content it holds atoms of now, one
    it leaves out already, and one found by distance (it may reach in at the next frame). Why: an eye pressed in an
    assembly without those atoms was wrong back in the first, and a fix per command would miss the next command.
  - **A preset keeps what is off, off**: its components are compiled as any other. Why: the eyes are the structure's,
    not a component's; a look changed must not show what was put away, nor an eye say off over atoms that draw.
  - **An Entities row's eye is its atoms'** (`hiddenLeaves`): `visible` while none of them is hidden, whatever hid them
    (a row, a text, an older session's author ids); `partly` (`shown` of `atoms`) while some are; an entity's is the sum
    of its rows'. Each copy of an assembly has its own row and state.
  - **A row turned on shows all of it, and only it**: a content keeps what it said beside what is on again of it
    (`less`), so what is not in the structure now (another assembly's chains, another model's residues) stays hidden,
    and its own words show the rest; it goes when nothing of it is left in any copy or model of the file (over 100
    models, or ones read from coordinates, it stays, hiding nothing). A text turned on takes back what that text hid;
    one that hid nothing itself shows its atoms, so "already shown" is said only of atoms that are.
  - **Copies**: where nothing is copied (the plain model, an assembly of one) a chain is off when all the copies it had
    where it was pressed are off (`copies`), drawn when any is on; back in the assembly each is as it was. An eye
    pressed in the plain model is every copy's. Why: one copy put away is not the chain put away.
  - **`representation.hide`** is read by the eyes too (its layers over the row's atoms), and one press on the row takes
    it back (`representation.show`) in the same step. A person's own full transparency is not a hide.
  - Limits: a component made outside a command (the engine's builders) draws hidden atoms until the next command; a
    document's update that makes a new structure shows it whole.
- **Hide and show** (`representation.hide`, `representation.show`: the representation feature's lazy commands, their
  code `hide.ts`): hide adds a transparency layer of 1 over the target (the looks' `representation.add-layer`; live
  parts read now, held compiled as a one-part union `expression`: a place of its own, so it never replaces a person's
  transparency layer); only the layers hide and show wrote count as hides (marked `role: 'hide'`, at 1; an older
  session's show at `clear`), never a person's transparency of 1 (PyMOL's `set transparency, 1`: Show leaves it, Hide
  hides on top). Show takes the hides off the target: one that lies in it goes, a wider one keeps the rest (its place
  `subtract` the target), so what lay under it, a person's half transparency, is there again; else `Nothing hides it`,
  no step. One step each (a group of the layer commands: a lane run never runs another directly), said in words: the
  step "Hide 1 residue", the message "Hidden: A 23–38 · 16 residues, transparency 100 %" ("Shown: …"; the live selection
  by its words, Selection › Words, beside other kinds its atoms' count; else the target's), so the status toast says
  what was done with Undo (its layer runs quiet: one line, not "Added transparency…" too); a target that selects nothing
  is `struct.target.not-found`; the live selection holding other kinds only (a volume's cells) is
  `struct.selection.empty` with why ("Select atoms first (the selection is 4 volume cells)"): hide reads atoms, a volume
  or a shape hides from its node (its eye), since a layer has no volume cells (the bar's Hide greyed the same). Why
  layers: hide then show restores the same look, a hide never splits a component.
- **Bonds** (F-STRUCT-3): the structure cell's `bonds` choice; the `structure` feature brings the `none` and `per-unit`
  providers beside the built-in. **The unit cell** (F-STRUCT-4): the model's unit-cell shape, made the first time, then
  its eye; one cell a model, found whether a command or a preset made it (the node is `owned`, its `model` the
  structure's: Scene's Extras row shows it and Shapes does not list it again); `SceneFacts.spaceGroup` says which
  structures have a crystal cell. Its v5 properties (opacity, quality, ref, attachment, the mesh's others) by path:
  `structure.update-unit-cell { ref, path, value }` (the cell's node; one step, coalescing a slider).

## Properties

`plugin.models.properties` (`src/models/scene-properties.ts`): the engine's providers compute or fetch; the plugin adds
the lifecycle.

- **On demand**: `ensure(structure, property)` attaches through the engine's task (a settle source, `property`); nothing
  attaches on load unless `scene.behavior.properties-on-load` is on (plugin › Behaviors).
- **A status per structure**: `absent`, `computing`, `ready`, `failed` with its issue (`struct.properties.failed`,
  `.unknown`, `.not-applicable`, `.no-structure`).
- **Cancellable** (EC-263): `cancel`, or the signal of `ensure`, sets it absent at once and aborts the task; a result
  that lands after is dropped.
- **Kept by structure version**: a structure gone drops its properties; one changed (a switch) drops them and attaches
  again those that were on or attaching.

## Selection

`plugin.models.selection` (`src/selection/model.ts`, the `selection` feature): what is selected now, **view state**:
never saved, never an undo step (its commands are `view`, `safe`). Why: looking around must not cost undo steps; named
selections are the saved form.

- **The truth is the engine's atoms per structure, by unit, copy on write** (`Sel`): an operation touches only the units
  of what it applies, so a toggle costs the residue's units and a native copy of the unit map, never the selection's
  atoms; the `Loci`, bundles and counts are made when read.
- **Operations** (`selection.set` with `op`, `.add`, `.remove`, `.toggle`, `.extend`, `.all`, `.invert`, `.expand`,
  `.around`, `.clear`), each one model write, at the granularity given or the model's
  (`config.interaction.granularity.select`, `residue`); an empty result is `not-found` and changes nothing (F-SEL-4). An
  operation that changes nothing keeps the same parts (compared by identity): `changed: false`, no history entry. A
  command returns the model's kept atom count, never a count of the selection. `selection.set-granularity` turns Select
  mode on (F-SEL-2) and takes the `select` gesture only: another gesture joins when its pick reads a level at run time
  (hover with the toolbar's level sets), its level `config.interaction.granularity.*` until then; `selection.set-mode`
  is the canvas's click mode (`config.interaction.clickMode`, `interact`), the other one with no `mode`: S on the
  canvas.
- **Toggle** removes the target when all of it is selected, else adds it; a target on a chain's copies (a band row
  standing for them) is selected where any copy has all of its part (`Sel.containsOnACopy`): a click on a residue a copy
  has selected removes it from every copy, else adds it to every copy (a row shows a residue selected when any copy has
  it). **Extend** takes the span from the last pick to the target along the structure's order unit by unit, at the
  granularity (in each unit both picks have; a unit only the target has, or no pick, the target's part alone: a pick on
  every copy, a band row's, spans on every copy), and toggles it: removed when all of it is selected, else added (v5's
  toggle-extend). Every pick and toggle sets `lastPicked`, a removal too (v5's reference), the band's clicks and Scene's
  `selection.set` too; a selection no pick made unsets it (a clear, a restore, a replace, a change `sync` makes: an undo
  or a session that gives a structure a new version). Why: the span must start from what the person picked last, never
  from a part a restore took away.
- **The Shift gesture is one** (the author, 2026-11-30: "it should be consistent across everything"): the span is the
  selection model's `extendSpan(ref, loci)`; Extend applies it and, while Shift is held (`models.hover.shift`: the
  canvas's pointer tells it, a surface without one and the viewer's keys by `hover.shift { on }`, transient), the
  hover's 3D highlight is it, on every surface (the canvas, the band, a row), so the hover shows what a Shift+click
  would add. Shift pressed or let go with the pointer still writes the highlight again. Nothing is made per move while
  Shift is not held (the hover path's allocation unchanged).
- **Additions** (F-SEL-12): the order of what was added, newest last, as exact atoms with their structure's hash,
  bounded (`config.selection.additions.limit`, 64); a set starts them again, a clear empties them, and a remove, a
  toggle off or an intersect drops those no longer selected. `selection.move-addition { index, to }` reorders them and
  `selection.remove-addition { index }` drops one from the picks only (what is selected stays: v5's history entry
  removed); both `view`, a place past the list or a `to` that is not finite is `struct.selection.no-addition`. A pick in
  words is the model's `nameOf(loci)` (`selection/names.ts`, one printer for every view naming a residue or a chain: the
  hover label's words on one line, the person's numbering first and the other in brackets where it differs, "ARG 111
  [108 sequence]", a chain "A [B in the file]", an atom by its label atom id, "CA · ARG 111 [108 sequence] · A"; larger,
  its address), the name `measurement.list` gives a point.
- **Words** (`src/selection/words.ts`, one printer: the summary's `label`, a part's `words`, a history entry's `label`,
  the status words that name the selection, `core.residue`'s line over several residues): where, then how many, in
  `config.targets.numbering` (author chain ids and numbers with insertion codes by default): "A 23–38, 52–60 · B 7 · 26
  residues". A range goes on only to the next number, or to the next insertion code of the same number (22–24 holds 23A
  and 23B; 23B–24): a missing residue or a jump (100, 1001) starts another, so a range never claims residues the
  structure lacks. Residues sharing one number (microheterogeneity) are one, in the range and the count. A non-polymer's
  residues of one name by it ("A 37–38, HEM 501", "A HOH 601–603"); the first three ranges, then "+4 more ranges". One
  residue by its name and chain, "ALA 23 A (8 atoms)", a ligand or another non-polymer residue "HEM 501 A", atoms of one
  residue "ALA 23 A · 3 atoms", one atom "ALA 23 A · atom CA". Several structures each named before their first chain
  (the scene's display labels, "1CBS A 23–24 · 1CBS (2) A 23–24 · 4 residues"). A chain carries its operator ("A
  (ASM-2)") only for a symmetry or assembly copy beside another copy (an operator with an assembly or a symmetry op, its
  symmetry group holding several units): a structure moved (superposed, transformed) is its chains as they are. The
  summary's `name`, a component's default name: the first range, "…" where more follow, then how many ("A 21… · 4
  residues"; never "+N more"). **Cost**: made only when read by what draws them (the summary's `label` and `name`, a
  part's `words`, the bar's state are getters), each kept with the numbering it was made in and made again in another; a
  walk of the residues (a residue's end found by search, never its atoms), each unit's runs kept by `Sel` as its counts
  are (a toggle walks the units it touched); the hover's walk stops past the ranges it names ("A 1–5, 7, 9 · more ranges
  · 120 residues", the count the target's), kept per loci. Why: a count alone ("16 residues") does not say where; the
  ranges do.
- **Clear's icon** (`selection.clear`, and every view's clear of the selection): `square-dashed-x`, a dashed outline
  crossed out; a close stays `x`. Why: an "X" for Clear reads as a close.
- **The history**: a set, a replace (invert, expand, around) or a clear of a non-empty selection keeps the one before,
  newest first (`config.selection.historySize`, 10; 0 off); `selection.previous` restores the newest,
  `.restore { index }` any, the current one taking its place.
- **`asTarget()`**: an address list in author numbering (whole residues as ranges, partial ones by atom name) when it
  reads back to exactly these atoms in each structure; else exact atoms with the structure hash (past
  `config.component.fromSelection.maxRanges`, a chain id in two units, coarse units; EC-274).
- **Structures change** (one model write): a structure gone leaves the selection, its additions and its history entries
  (EC-273), and so does one whose ref holds another entry (`sameStructure`, `selection/identity.ts`: neither a model of
  its file nor its entry: one id, and for the most part one sequence each, aligned: 80 % of the shorter, some residues
  not modeled or a few changed; with no polymer the same atoms and bonds, hydrogens aside). Why: the same numbers are
  other residues there, and an id alone tells nothing (`model`, a format's name, an archive's id on another file). A new
  version keeps the atoms by unit when every unit is there again as it was (operator, hierarchy, elements: a property, a
  representation, a frame); else **by name** (`places.ts`: an assembly, model or symmetry switch, the file again without
  some residues): model, both chain ids, the copy's operator, both residue numbers with the code, the component, the
  atom and its alternate location, and among those that share all of that (an SDF's carbons, waters without numbers)
  which one it is and of how many, found at their new indices, those missing left out: another count of that name is
  missing, as nothing tells which went; so is every atom of a chain whose letters at the same numbers are others
  (another chain under its letters, one numbered anew: along it, and beside the residue). What is of no polymer (a
  ligand, a water) and not under the file's chain id is the one residue of the author's chain, number, code and
  component, where there is one and was one: the PDB reader makes its own chain ids, so an entry's PDB and mmCIF files
  differ in nothing else there. **A residue of one atom** is its atom (a picked or typed water stays its O once the file
  has hydrogens), unless it was picked as a residue (`ofResidues`: a pick or a selection at a residue's level or above),
  which stays the residue. Shown on other atoms, as no name tells them: waters numbered anew in a revised file (water 5
  is now 4); one of a name taken out and another put in; atoms of one name in another order in a ligand; two like
  ligands whose numbers and chains change over; two chains of one sequence with their letters changed over; alternate
  locations A and B changed over. Hidden though it may be there, on purpose: a PDB file without SEQRES whose numbers are
  offset (its sequence starts elsewhere); a residue added at the start that moves the file's numbers only; one water
  fewer where all are numbered 0; the same file under another id. A copy that is not there (its operator is not the new
  assembly's) is the first copy that is. The one identity of whatever keeps exact atoms: the selection, the focus and
  its history, a hover, a highlight, a mark (`moveTarget`), a measurement (strictly: below). Why by name: a unit's index
  is another atom as soon as one before it is gone, and an address does not read back where numbers repeat (a fusion) or
  run backwards.
- **Reactions** (`src/selection/reactions.ts`, each one named trigger and effect): the selection follows its structures;
  its atoms are written to the engine's selection manager and marks once per frame, only the structures that changed and
  those with a representation the engine made, recreated or rebuilt since (the bridge's `representations`), always from
  the plugin's selection, never the engine's; on a view attached (again) every select mark is cleared and every
  structure's written (what changed while detached reached no canvas; a settle source while pending); the scene's
  current structures follow the selection's and the focus's.

### A selection of any kind

The selection holds parts by node, one kind per node (`models.selection.nodes`, beside the structures' atoms): a
volume's (cells, a segmentation's segments, or the whole volume: the engine's `Volume.*.Loci`), a shape's (groups per
instance, or the whole shape) and a particle list's (`Particle.Loci`); a streamed density is its own node. Why: v5 drew
a volume's or a shape's selected parts but kept only structures, so no action read them and a rebuild lost them.

- **In**: a command takes `part` (a `NodePart`, plain JSON:
  `{ node, cells | segments | groups | particles, instances }`, indices as numbers or inclusive `[from, to]`; none: the
  whole node) in place of `target`, exactly one (`selection.set`, `.add`, `.remove`, `.toggle`, `.extend`; else
  `struct.target.unreadable` on `target`; a node of no such kind `struct.scene.not-found` on `part`), at its kind's
  level (`level`, else the model's). A `Target` stays atoms: named selections, `asTarget()`, components and layers are
  structure parts.
- **Levels**: one kept per kind (`models.selection.levels`, `selection.set-granularity { kind, level }`): Volume `cell`,
  `segment`, `whole-volume`; Shape `group`, `instance`, `whole-shape`; Particles `particle`, `whole-list`; each kind's
  default its finest, structures' `config.interaction.granularity.select` (`granularity` is structures'). A level of
  another kind is `struct.selection.bad-level` on `level`. The engine's `Loci.Granularity` applies them (@molstar/model
  model.md, Granularity).
- **An adapter per kind** (`src/selection/kinds.ts`, a chunk of its own loaded at the first such part: a session that
  selects atoms only never loads it), its sets per instance half-open ranges (`@molstar/core`'s `HalfOpenRanges`: a
  whole volume less a few cells is a few intervals, never a cells-sized array), a part's indices checked against its
  data and never expanded (past it: `struct.selection.bad-part`): made from a `NodePart` at a level, union, subtract,
  contains, toggle, extend (the span from the last pick on the node in one instance: cells, groups and particles by
  index), count in words ("14 volume cells", "3 shape groups", "1 shape", "12 particles", "1 particle list"), the whole
  node, remap on a rebuild, only on the same data (a volume's cell array itself, a shape's source and group count, the
  list's own remap; else dropped as with a removed node: other data of the same size means other cells or groups). Two
  volume parts at different levels meet as cells.
- **The same rules as atoms'**: view state; `set` replaces the whole selection (atoms and every node); `clear`, the
  history and `previous`/`restore` cover every kind (an entry keeps both); a node removed drops its part and its history
  entries; `selection.all` and `.invert` act within the kinds selected (a node's whole or its complement; atoms when
  atoms are selected or nothing is); `.around` and `.expand` read every part: Around adds the atoms of every structure
  in scope within the radius of a node's part's bounding sphere (the part kept; `selection/around.ts`: a sphere that
  bounds nothing, an empty part's, skipped; by unit, one the grown sphere misses skipped, one it covers taken whole,
  else the unit's own lookup), Expand's `structure` makes a node's part its whole node, its atom levels over other kinds
  only `struct.selection.bad-level` ("No residues in 4 volume cells: …"; a level in its words, never its id plus an "s":
  `LevelWords`).
- **The summary by kind**: `label` every kind ("A 10–11 · 2 residues · 14 volume cells · 1 shape", Words), `atoms`
  (their count, "2 residues": the sentences that say what an action reads) and `others` apart, `kinds`, `nodes`, `empty`
  (nothing of any kind). A structure reader over a selection of other kinds only is `struct.selection.empty` saying why
  ("Select atoms first (the selection is 14 volume cells)", `noAtoms()`).
- **Who reads what**: Color, Show as, a component, Superpose, Move, Measure's atoms and the sequence band read atoms;
  `clipping.add`/`.representations` with the live selection place from every part (a node's part by its bounding sphere,
  through its node's representations), `camera.frame` and `focus.set` frame every part (focus draws surroundings of
  atoms only; a selection of other kinds only is framed, never focused).
- **Picks**: a canvas click on a volume, a shape or a list carries its node's part (`partOf`: the representation drawing
  the picked data, then its first ancestor of that kind; a measurement is no such node), finest; the selection bindings
  run with `{ part }`, no other command does (Interact's plain click on it does nothing, v5's).
- **Marks**: a node's part is marked through the engine's select manager (its node unmarked whole, then the part: v5's
  mark of any loci), once a frame with the atoms', again on a new representation of the node; its color the look's (the
  contrast is sampled on atoms).

### Marks

**An option, off by default** (a runtime adaptation is an option the person turns on; the author, 2026-12-01: "Yes, off
by default"): the look's `marking.adaptive` (Settings › Marking, "Adapt the selection color"; the look's own item, no
Canvas3D prop, kept across the engine's writes of the view's props; absent in a look saved before it: off). Off, the
mark is the canvas's `selectColor`, `selectEdgeColor` and `highlightColor` exactly as set (no `shownMark`). Why: a
configured value is drawn as set; the adaptation replaced the person's colors unasked. On, what follows.

The selection's mark keeps its contrast on any color (`src/selection/mark.ts`, `selectionMarkContrast`, a reaction in a
chunk of its own loaded at the first selection, settle waiting for the load, a failed load caught and tried again at the
next selection: the start bundle does not carry it): on the selection's atoms, an engine update or the look, once a
microtask (a settle source while pending), up to 24 selected atoms are sampled in every visible representation drawing
them (the representation's color theme under its overpaint layers, the last layer holding the atom wins); the look's
selection color is kept when its hue (CIE LCh) is at least 60° from every sampled color's (`MarkHueGap`; a grey, chroma
under 20, takes any hue), else the first of amber, sky blue, orange red, violet (`MarkAlternatives`) that is, else the
farthest; the edge is that color darkened (the look's own edge when the look's color is kept). Why the hue, not a color
distance: the tint moves a color toward the mark's hue, so a near hue is lost whatever the lightness (the engine's green
on 1CBS's teal cartoon is far in Lab and still unseen, the walk of 2026-11-27); why resolved, not one fixed color: any
fixed hue is lost on a part drawn in it. The alternatives are apart from each other and from the highlight's pink. **A
selection the person colored** (every sample under an overpaint layer) is marked by its outline only (no tint): the
color they chose reads at once under the mark, and a new selection is tinted again. Why an outline and not the mark
cleared after Apply: the selection stays seen and stays the target of the next action (Show as, Hide), as v5 kept it;
the tint was what hid the color. The result is drawn over the look (`models.canvas.shownMark`, plugin › Canvas › Look
and device): never saved, no undo step, the look keeps its own; none when the look's reads.

### Channels

| Channel   | Owner                        | Set by                                 | Saved, undone        |
| --------- | ---------------------------- | -------------------------------------- | -------------------- |
| selection | `models.selection`           | `selection.*`                          | no (named: yes, yes) |
| focus     | `models.focus`               | `focus.set`, `.again`; a switch clears | no                   |
| hover     | `models.hover` (interaction) | the canvas, `hover.set`                | no                   |
| highlight | `models.highlight`           | `highlight.set`, `.clear`, by channel  | no                   |

A highlight channel lights atoms (`target`) or a part of a volume, a shape or a particle list (`part`, as a selection
command takes it, at that kind's level). `menu`, what an open menu is about, is over the hover, in the band too.

A target of the hover, a highlight channel or a mark that names a structure goes when that ref holds another entry or
none of its exact atoms is in what is there now, and is on those that are (`followStructures`; Selection, Structures
change); one that names no structure is of whatever is there.

Each surface binds the same models; a host reads and sets them through the same commands.

### Named

A **named selection** is atoms: `selection.save-named { name, target?, onExisting? }` stores what the target (else the
selection) selects now, for each structure its own (an address where it reads back, else a query of the very atoms;
`per` where they differ), in the `selections` checkpoint level, a `commit` (undone by Undo). So whatever can be selected
can be saved, and a structure loaded later is not in it; the message says how many atoms. Why not the text it was given
in: one name must not mean other atoms once something else is open. **It lives as long as what was loaded**, like its
number (Scene › Numbers): a structure made again of the same file (a preset, a unit cell, every model) takes its names
over (`named.ts`, `namedNow`), and only removing it ends them; Undo brings it back with its names. A name is a **place**
in the file, so an assembly or a symmetry gives it copies. `selection.apply-named` selects it again (`view`);
`selection.remove-named` removes it (`commit`). Saving under a name in use replaces it (`onExisting`, by default
`config.selection.saveNamed.onExisting`: `replace`; `suffix` names it "Ligands (2)"). A target that selects nothing now
is kept as it was written, for the structures there are, and is `not-found` by its name while it selects nothing
(EC-271).

**One store**: the command language's names are these (`select site, …` saves one). A name reads as a target, and inside
the text of every language where it is none of that language's words, in any case. A session keeps them (`selections`),
each structure by its id. There are no "groups": a named selection is the group.

## Focus

`plugin.models.focus` (the `focus` feature): what is looked at closely, **transient**: never saved, never undone (a
story step keeps the camera and a component instead).

- `focus.set { target, surroundings | radius (v5's: 1–10 Å by 1), frame, showInteractions (on, as v5) }` resolves the
  target in every structure it selects atoms in (EC-72: each focused, its surroundings drawn in each, framed together;
  the message says how many), writes the engine's focus (one structure's loci, the others in the entry's `more`), names
  it as every part is (`shortName`; `label`: `REA 200 · Chain A`; in several, each structure's as Scene names them,
  three at most and "and N more structures"), and frames the camera when `frame` (`config.focus.frame`, on;
  `config.focus.radius`, 5 Å). Why each: the author (2026-12-02), asked whether a selection across structures focuses
  one part or is refused: "should we create focuses for both structures then?" A focus moved to other structures empties
  the drawing in those left. The same again changes nothing (F-FOCUS-1). The same target with other options refocuses
  without framing, unless it turns `frame` on: why, the inspector's options change the drawing, and the camera stays
  where the person put it (framing again is `camera.frame`). What is stored is what it selects, never the live selection
  nor a node's ref: a `@<node>` target is stored as the node's own target (a structure's all, a component's selection;
  `targets.snapshot`). Why: a rebuild replaces a component's ref, and what reads the focus later (`focus.again`, the
  `focus` target, a layer's live target) said "No structure or component".
- `add`: the target joined to what is focused (a union of the two), when it is in the focused structures (v5's
  shift-click); in another structure it is focused alone.
- The focused structure (`focus.structure`, the first of `focus.structures`) is the current rule's `focused` (plugin ›
  Scene › Current structures).
- The history of foci (`focus.history`, `focus.again`) is forgotten by `session.clear` (a checkpoint level that only
  resets: `CheckpointLevel.reset`), kept when a structure is removed (its undo reads them again). Why: a target written
  as an expression has no structure ref, so one kept from the old session matched atoms of the next one's structures and
  showed under Recent.
- **History**: recent foci newest first, deduplicated, bounded (`config.focus.history.limit`, 10);
  `focus.again { index }`, `focus.history`. One whose structure's ref holds another entry is out of it until its own is
  back, and so is one none of whose exact atoms is there.
- **On a structure change** (EC-276): any of its structures gone or switched, the focus clears (the model's), its
  history entry kept; a switch (never another entry under the ref) keeps its target, on its atoms now, as `focus.lost`,
  which `focus.behavior.on-switch` (off) focuses again after the switch and after its undo or redo.
- **Kept over a replaced tree** (`data.load-mvs`, whose tree holds none of the focus's cells): the same structures still
  there, the focus stays: the engine's, cleared by the load, is set again and drawn again; the camera is the load's.
  Why: the model said "focused" over nothing drawn, and the same `focus.set` answered "Already focused".
- **Entries** (`focus.entries { structures? }`, `read`): v5's focus menu's entries per current structure, each a bundle
  target (its exact atoms on the structure's version): a BIRD molecule per chain, a non-polymer per residue instance
  (two HEM copies, two entries), a branched entity (carbohydrates) per residue, polymers not listed (a chain is focused
  from Entities). Labelled as v5 (`HEM 201 | B`, the operator when the symmetry group has several units, the entity's
  name first when it has one entry); an entity of 2000 entries or more is left out. Computed on the call, once per
  structure version: a list nobody opens costs nothing.
- `focus.keep` makes the focus a component (its surroundings as an `around` target), a `commit`.

### Its end

A focus ends by `focus.clear` (its button), `focus.escape`, `focus.leave` (a click on nothing; with nothing focused it
resets the camera) and `focus.toggle` (a click on what is focused: the very atoms, per structure; else it focuses):

- **What it moved goes back, by the one gesture**: the camera to the view before the first focus of a row, eased, its
  moves off `camera.back`'s history (`CameraWayBack`), and the sequence's zoom (Sequence › Link). Why: the author,
  2026-12-25: leaving a focus is one act, not one a view.
- **A camera set on purpose since stays**, whoever set it (`Camera.placements`): a person's turn, wheel or key, a camera
  command by anyone (an app's too), a load that frames. The band stays by its hands' moves, on its own. Such a move
  between two focuses begins a new row there. A focus that did not frame holds nothing. Why: the way back would undo a
  view somebody chose after the focus.
- **What only runs on does not count**: a spin, a rock. The camera goes back all the same, and a spin that still runs
  goes on from there. Why: a molecule left spinning stayed close up when its focus ended.
- **A story's step ends the focus**: the camera is where the step says, else it goes back; the band goes back. Its
  drawing is gone before the step's tree is made. Why: the live behaviors are kept in that tree, and one kept as it was
  being removed would stay with no owner.
- **A focus gone with its structure**, or by a switch (an assembly, a model): the camera stays and its way back is
  dropped; the band goes back on a switch, its structure being shown still. A load keeps the focus while its structure
  is there.
- **It is taken back** by `focus.again`: the viewer's "Focus cleared · Restore".
- **A failed step gives it back** (`hold`), way back included, whatever cleared it meanwhile: the structure changed or
  gone and restored.

### Escape

`focus.escape` (`view`, Escape by default: `DefaultKeys`, global, so the canvas's keys and a focused viewer's reach it):
the focus cleared, else the selection, one a press; nothing to clear is unchanged and says nothing. It is the last rung
of the viewer's Escape order: a tool's behavior takes Escape on the canvas first (`tools.behavior.canvas`, a nearer
scope), the viewer's overlays before the keymap. Why a command in the keymap, not a key behavior: Help lists it and a
person can remap it as any key, and no other key behavior is reported shadowed on every press. Why the focus first and
the selection on the next press: one press, one rung; the focus is what a click made, the selection what the person
built.

### Surroundings

`focus.behavior.surroundings` (category Focus, on in the default composition; the minimal has no focus): the focused
part and the residues around it drawn by the engine's focus representation behavior (v5's), registered from a chunk of
its own once on. The author (2026-11-26): "it should be a configurable optional behavior again"; why: v5 drew the
surroundings, and a host or a person who wants the focus without them switches it off. Its params are v5's (the
target's, the surroundings' and the interactions' representation groups, excludeTarget, ignoreHydrogens and its variant,
ignoreLight, material, clip, interior, animation), from the engine (plugin › Behaviors › Composed); the focus's options
give the radius and the interactions (the engine's Interactions part registered once asked for). Both engine behaviors
are registered while a focus exists: a clear takes them down (as off does), the next focus registers them again; why, v5
shows no interaction line without a focus. The Interactions part's label provider costs a hover move nothing: the
engine's label manager labels a highlight only for an observer of its event or a read of its value, and the plugin reads
the providers itself when a label is read (`engineLabels`; plugin › Performance). The behavior is the switch and its
params; the drawing follows them and the focus as the feature's model keeping itself true (plugin › Behaviors › What is
not a behavior), each change one engine update counted by settle, a failure said (`struct.focus.surroundings-failed`)
and the next change drawing again; off removes it; the feature's disposal awaits it before the engine goes. Its cells
are transient (plugin › Engine › Transient cells). An engine focus representation someone else composed (an extension's)
draws instead: this one stands aside and touches none of its cells; an Interactions behavior already there is reused.
v5's defaults: the radius 5 Å, 1–10 by 1, the interactions on, the Interactions part's own (its tooltip on).
`focus.keep` still makes a real component. **Valid defaults**: the interactions' group defaults to the interactions
representation, an option only once registered; the params' reading registers it and its color theme first (once per
engine; the registries count, so the Interactions part's own add and remove leave them). Why: the defaults failed their
own check without the Interactions part (Settings' edit refused).

A focus reaches the engine's listeners once: the surroundings behavior just made draws the focus it is given when it
subscribes, so no entry is emitted again after it (the density stream's box reads an equal entry twice as a click to
clear it); a change of its components (interactions turned on) emits the current entry again to draw what the engine's
update did not make; a change of its radius or other params does not. Why: `focus.set` once emptied "Around the focus"
density.

## Measurements

The `measurement` feature: a measurement addresses its atoms **by bundle and structure** (exact atoms, never a query),
made by the engine's measurement manager as scene nodes (`measurement`) in their own group.

- `measurement.add-distance`, `.add-angle`, `.add-dihedral` take their points (`a`…`d`), each a part in one structure
  (an atom, a residue, a chain: the measurement is between the parts' centers, as the engine's manager measures any
  loci); without points they measure from the selection's additions, the last 2, 3 or 4, each one addition
  (`config.selection.measureFrom`: `additions`; `additions-or-range` lets a distance take a single range's first and
  last atoms). Else `struct.measurement.needs-atoms` ("A distance needs 2 atoms"). Why: a range has no order the person
  chose; a residue pick is one point.
- `.add-label`, `.add-orientation`, `.add-plane` take a target, the selection by default.
- The same kind over the same atoms returns the existing one, `changed: false` (F-MEAS-2).
- `.set-visibility`, `.remove` (with its atoms' selection cell), `.list`, `.set-options`, all `commit` but `list`
  (`read`).
- **Another entry** (`made-on.ts`): the engine keeps the atoms by unit and index, so in another structure under the ref
  the number would be of atoms nobody chose. On the structure it was made on its atoms are the engine's own, no name
  read and nothing written. Each point's atoms are also kept by name (Selection, Structures change) and found again when
  another structure stands there, strictly: all of a point's atoms, in their own copies (a measurement within one copy,
  or of the same atoms in every copy, in any one that has them), else the measurement measures nothing. Found: the
  bundles are written anew at their new indices (no step; an undo brings the old ones back and they are found again).
  Until then, and where one is missing or it is another entry (`sameStructure`), it is not drawn whatever its eye:
  hidden as the engine makes the drawing, before a frame shows it. Read there with `madeOn` ("1CBS", a file without an
  id by its name), `why` ("made on 1CBS", "ALA 12 · A is not in the structure", "… is GLY in the structure", "C · LIG 1
  · L: 5 are named so in the structure, not 6", "A has another sequence in the structure"), no value and no points; back
  once its atoms are. A frame of the same atoms reads no name and writes nothing. The names are a tag on its atoms' cell
  (`made-on:<point>:<json>`, long runs of whole residues as one line), so they are saved and undone with the scene; a
  measurement without one (other code's, an older session's), or with one that does not read (its shape is checked,
  `isPlaces`, `isEntryFacts`), is of the structure it is first seen on, where its indices are atoms of it. Coarse units
  have no names: of their structure only.
- **Read** (`read.ts`): `.list` gives each measurement its `ref`, `label`, `kind`, `value` ("3.42 Å", "109.47°": a
  distance in its own unit; none for a label, orientation, plane), `points` (each its structure, its name as `nameOf`
  says it, "CA · ARG 111 [108 sequence] · A", "REA 200 · A [B in the file]" (`nameOf`), and its exact atoms as a
  target), `visible`, and `style`: its own options (v5's per-measurement params) as values and the engine's definitions
  relabelled, the kind's `MeasureStyleKeys` in order (distance: Label text, Unit, Text color, Text size, Line color,
  Line width; angle, dihedral: Label text, Text color, Text size, Color, Line width; label: the text three; orientation,
  plane: Color, Size). Why one read: a view lists, names and edits from it without the engine.
- `.set-options { values }`: every measurement's (the manager's `distanceUnitLabel`, `textColor`, as v5's options);
  `{ ref, values }`: that measurement's own, merged into its params, one engine update. An option the kind has not is
  refused before anything runs (`invalid`, `field: 'values'`, `struct.measurement.no-option`), and so is a value its
  definition (the engine's, or the manager's two) refuses: a number out of its range, text where a number goes, a color
  that is not one (`field: 'values.<name>'`, `struct.measurement.bad-value`). It coalesces: a gesture's runs (a slider's
  drag) are one step.
- An update the engine fails (a label with no font in Node) is `struct.measurement.failed`, never reported as made.
- `measurement.add { kind, targets? }`: one entry for the six `add-*` (a view's one form): the targets in order (a point
  each, or the one target), else the selection's as each `add-*` reads it; a count that is not the kind's is refused
  before anything resolves (`invalid`, `field: 'targets'`, `struct.measurement.needs-atoms`).
- **Tool** (`tool.ts`, `plugin.models.measureTool`: kind, needs, picks): `measurement.start { kind, from? }` (a first
  pick: "Measure from here"; a new start ends the one in progress), `measurement.pick { target }` (exact atoms of one
  structure, any part: a point at the centre of its bounding sphere, as `measurement.add` and v5 measure; a pick that
  cannot count yet is the tool's status, "1 of 2 picked", never an error), `measurement.cancel`, `measurement.tool` (the
  measure tool on at its last kind, plugin › Tools; its key M, as any plain key's (ui's commands §6.1): on a row, a tab
  or a slider too, not in a text field, a select or an open menu, not with Shift; with nothing loaded it says why, as
  the button does); all `view`, unrecorded, no step. The last pick runs `measurement.add` as the pick runs (a group
  joined by its signal: inside a group, that group's step; its origin), its own step (an undo removes it); the picks go
  once it is made, and a failed add fails the pick with its code, the tool keeping the picks before it. A pick of a
  structure gone is dropped (the tool waits for another). The picks so far are marked (`models.highlight`, an owner a
  pick: `measure:1`…), so the canvas and the band show what is measured from, until it is made or left. Escape on the
  canvas scope ends it while it measures (`measurement.behavior.tool-keys`; otherwise the key goes on: the viewer's
  ladder). Picks are commands: nothing runs per pointer move. On the canvas it is the `measure` tool (plugin › Tools ›
  Tool mode): its clicks are its picks. Why commands: a view's own pick (`scene.pick`), a host and a test pick the same
  way.
