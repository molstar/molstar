# Scene model: the scene as data derived from the engine's state tree

## Intent

Every surface (the scene panel, the inspector, the command menu's targets, presets, a host's own panel) asks the same
questions of the scene: what is loaded, what a structure contains, which components and representations it has, what
is shown, what is current. This draft says what the scene is in the plugin, so those answers come from one headless
model, the engine's state tree stays the truth for the data (review 1, A1; [session.md](session.md)), extensions add their own kinds of nodes, and a
structure's components and looks survive an assembly or model switch.

The plugin's part: `plugin.models.scene` (the nodes, their facts and visibility, the current structures), the kind
registry, components, the custom-property lifecycle. The viewer's: the scene panel's rows over it
([views.md](views.md), Scene).

## Precedents

- **The Mol\* plugin engine's structure hierarchy** (trajectory → model → structure → component → representation,
  read from the state tree after each update): taken, the levels and their parent rules. Not taken: rebuilt as a whole
  after every update, refs only, no facts, no extension kinds; the scene model is derived per changed node.
- **MolViewSpec** (components by selector, representations under them): taken, a component is what it selects, not
  the atoms it happened to select.
- **Seq\*'s tree** (one node shape, addresses of ids, kinds an extension adds): taken, node ids are the cells' refs
  (written as the session's ids at save, session.md) and an address is their path.

## Decision

### The scene is derived; the engine's tree is the truth

`plugin.models.scene` is derived from the engine's state tree (the `data` level's truth in v6, review 1 A1; session.md
serializes the same cells at save): it never holds state of its own beyond caches. The bridge tells it which cells
changed in an engine update (the update's changed refs), so it re-derives those nodes only. A change to the tree changes the scene model's nodes on that
path only (a one-node change re-derives one node and notifies one row: plugin-context.md's scene-derivation guard).

```ts
interface SceneModel {
  readonly roots: ReadonlyState<readonly SceneNode[]>;     // structures (by trajectory), volumes, shapes, particles, measurements
  node(id: string): ReadonlyState<SceneNode | undefined>;  // by the cell's ref
  children(id: string, group?: string): ReadonlyState<readonly SceneNode[]>;   // lazy groups computed on first read
  facts(id: string): ReadonlyState<SceneFacts | 'pending'>; // counts and kinds, computed lazily, cached by version
  group(id: string, group: string): ReadonlyState<{ state: 'idle' | 'pending' | 'ready'; count?: number }>;  // a lazy group's state
  readonly current: ReadonlyState<readonly string[]>;      // the current structures (below)
}

interface SceneNode {
  id: string;                    // the cell's ref: stable across saves, opens and switches
  kind: string;                  // 'structure', 'component', 'representation', … or 'ext:<name>'
  parent?: string;               // the scene parent (not always the tree parent: hidden cells are skipped)
  label: string;                 // the plain label; a collision suffix is the view's (Naming)
  tags: readonly string[];       // 'preset:<id>', an MVS node's ref, an extension's
  visible: boolean;              // the cell's visibility
  state: 'ok' | 'pending' | 'error';  error?: Issue;
  fetch?: { state: 'fetching' | 'failed'; label: string };   // a row whose data comes from a service ("Fetching from AlphaFold DB")
  opens?: string;                // the command that opens its view (a plot, a player); may be async (fetch, then open)
  version: number;               // the cell's version: caches key on it
}

interface SceneFacts {           // what a host's panel lists (views.md, A custom panel)
  atoms: number; residues: number; models: number;
  chains: readonly { id: string; label: string; entity: string }[];
  entities: readonly { id: string; label: string; kind: string }[];
  ligands: readonly { name: string; label: string; count: number }[];
}
```

- **A row that opens a view** (a PAE matrix, a trajectory, an extension's data: "things like the PAE etc will need a
  way to navigate to them") carries `opens`; while that command runs (a fetch, then the open) the node's `fetch` says
  so and the row is busy; a failure leaves the row as it was, the message in the status line.

### Node kinds and the engine's cells

Which cells become which nodes is a **registry** (`plugin.models.scene.kinds`), so an extension adds its kinds:

```ts
interface CellView {             // an engine cell, read-only, as a kind matches it
  ref: string; transformer: string; params: object;
  parent: string | undefined;    // the tree parent
  structureRef: string | undefined;          // the structure the cell hangs from, when it does
  objectType: string;            // the type of the cell's object
}

interface SceneKind {
  kind: string;                  // 'structure', 'ext:membrane'
  match(cell: CellView): boolean;            // by transformer id and the object's type
  parent(cell: CellView): string | 'skip-to-parent' | undefined;   // where the node sits; undefined: a root
  label(cell: CellView): string;
  facts?(cell: CellView): SceneFacts;        // lazy
  group?: string;                            // under a structure: 'components', 'other', …
  opens?(cell: CellView): string | undefined;   // the command id that opens its view
}
```

| Cells (by what they are) | Scene node | Notes |
|---|---|---|
| a trajectory (from a data file) | none of its own: the structure row says "Model n of N" (F-TRAJ-*) | its data and parse cells are hidden |
| a model | none of its own | folded into its structure |
| a structure (model, assembly, symmetry) | `structure`, a root | its params say which assembly or model |
| a component | `component`, in the structure's Components group | Components, below |
| a structure representation | `representation`, under its component | |
| a volume and its representations | `volume` (a root, one per volume), `volume-representation` under it (one per level or type) | each volume and each representation a node with the full params |
| a shape | `shape` | a root |
| a particle list, its representations, its cell | `particles` (a root, one per list), `particles-representation` under it (one per representation), `particles-cell` under it (a list with a cell) | Particle lists, below; a list's frames are its row's, as a structure's |
| measurements | `measurement`, in a Measurements root group | selection.md, Measurements |
| an extension's cell | its registered kind, in its group (Other by default) | extensions.md, Scene row |
| download, parse, model-from-trajectory and other plumbing cells | hidden | `cell:hidden`, or matched by no kind |

A cell no kind matches is **hidden**, never an "unknown" row; the scene as text (F-SCENE-9) lists hidden cells on
request. The structure's groups (Entities, Sequence, Components, Other, F-SCENE-2) are the scene model's, not cells.
The Sequence group is one node (`sequence`) over the band's document (formats.md, the Seq\* adapter): its eye shows or
hides the band, its inspector holds the band's chains, style, follow and legend (views.md).

### Components

A component is **what it selects, not the atoms it selected** (`SceneComponent`: `Component` is the built-in feature's
name, composition.md):

```ts
interface SceneComponent {
  target: Target;                // a keyword, an address or a query (selection.md); never a bare bundle unless picked
  label: string;                 // shown; renamable (`cell:label`)
  tags: string[];                // 'preset:<id>' for a preset's, none for a person's (presets.md)
  options?: { nullIfEmpty?: boolean };       // an empty component is kept (and says "empty") or removed
}
```

- **Made from a target**: `component.add({ target, label })`; from the live selection, the selection's picks are
  written as an **address list** (chains, residue ranges by author numbering, insertion codes kept), so the component
  re-resolves after a switch. Past `config.component.fromSelection.maxRanges` ranges, the component keeps the picked
  atoms as a bundle with the structure's hash (selection.md, Target) and says so in its facts; it re-resolves only on
  the same structure. A bundle past `config.session.inlineMaxBytes` is written to a session as an asset, not inline
  (session.md, bulk data).
- **No duplicates**: the same structure and the same normalized target do not make a second component (F-COMP-1); the
  command returns the existing one with `changed: false`.
- **Modify by selection** (F-COMP-2) combines the target with the selection's (`union`, `subtract`, `intersect` of
  the two as a query), never by editing atoms in place.

### The structure hierarchy and switches

trajectory → model (an index, or a frame of coordinates) → structure (the model as is, an assembly, symmetry mates,
unit cells: the structure cell's params). **A switch updates the structure cell's params in place**: the structure's id
does not change, and what hangs from it is re-derived:

| On a switch of | Components | Representations, looks | Selection | Focus | Measurements |
|---|---|---|---|---|---|
| assembly, symmetry, model index | re-resolved from their targets; one that resolves to nothing says "empty" (or is removed with `nullIfEmpty`) | kept: params, themes, style layers (queries, themes.md) | re-resolved from its target (selection.md) | cleared (the model's: its atoms may be gone); `focus.behavior.on-switch`, off, focuses its target again after the step | re-mapped by atom identity, else dropped with an issue (EC-261) |
| trajectory frame | unchanged (same topology) | unchanged; positions update | unchanged | kept, camera follows only if asked | unchanged |

One switch is one commit and one undo step; re-resolution is part of it.

### The current structures

`scene.current` is derived by the rule of F-STRUCT-8, its order a configuration item (`scene.current.rule`): a named
structure, else the focused one, else the one holding the selection, else every visible one. A target with no structure
named resolves against them (selection.md, Resolution), and a command's result says which rule chose.

### Custom properties

Computed properties (secondary structure, interactions, valence, accessible surface) and fetched ones (validation,
SIFTS, symmetry annotations) are the engine's providers; the plugin adds their **lifecycle**:

- **Attached on demand** by whatever needs one (a theme, a representation, a label provider, a command) through
  `plugin.models.properties.ensure(structureId, propertyId)`; nothing attaches on load unless a host switches on
  `scene.behavior.properties-on-load` ([composition.md](composition.md), Behaviors; off, its `properties` none). Keeping
  properties true to their structure (dropped with it, attached again after a switch to those that were on) is the
  model's, not a behavior.
- **Status per structure** (`absent`, `computing` with progress, `ready`, `failed` with its issue) in
  `plugin.models.properties`, shown in the inspector's facts and on the consumer that waits (a theme's tile says
  "Computing…").
- **In the session**: which are on, never their values (recomputed or refetched on open). A fetched one that fails on
  open (offline, the service down) leaves its consumer drawing without it, with one issue (EC-262).
- **Cached by structure version**; dropped when the structure goes; a switch recomputes only those whose inputs
  changed.
- **Cancellable**: removing the consumer before it finishes cancels the attach (EC-263).

### Particle lists

A particle list is one `particles` node, a root after the volumes (F-PART-1): its representations are
`particles-representation` nodes under it (Spacefill, Orientation, Fibers, Target: each with the full params, as a
volume's), its cell a `particles-cell` node (eye, color, opacity: F-PART-9). The engine's chain for one list (the data,
the format's parse, the list with its targets, its frame) is plumbing and hidden: the node's ref is the list cell's, so
a re-read from the source form (F-PART-7) or a target change (F-PART-2) keeps the node, its representations and its
eye.

- **Facts** (`models.particles`, F-PART-8): the count, the format, orientations, targets (id, name, source, state),
  entities, compartments, fibers, each attribute's range, the cell; for a list read by tiles the tiles in view, loaded
  and drawn. Computed once per list version, lazily like a structure's facts.
- **Targets are facts of the list, not nodes**: a target is never drawn on its own (the Target representation places it
  at each particle), and an assembly has one per chain, hundreds of them; rows would crowd the tree, so a target is
  acted on through its list: the inspector lists them with Show all, as a crowded group, and a list with one target
  shows only its source field, named by that source once set. A target that fails leaves the list `ok` with that target's state `failed` and its issue (EC-373); the warning mark is on the list's row and on its Target representation's row, the one drawing spheres in its place.
- **Frames**: a list read from a trajectory (Simularium) has a frame row first under it, as a structure's (F-PART-4);
  the frame is view state (`models.particles` holds it per list), the list cell's frame param written by
  `particles.set-frame`. One request in flight, the latest wins (EC-111's rule). The frame is viewing, never an undo
  step, as a trajectory's (session.md: transient, so not in the session's own state); a snapshot carries it, so
  applying the snapshot shows the frame it was taken at.
- **Not a selection target**: a `Target` addresses atoms of structures (selection.md), and a particle is an instance of
  its target, not atoms. Hovering a particle is a hover of its own kind (interaction.md, Label lines: `core.particle`), a
  click focuses the camera on that particle (`particles.focus { ref, particle }`), and the selection is untouched. A
  person who wants a particle's atoms loads its target as a structure. Why: a selection over instanced copies has no
  meaning for any command that takes a `Target` (color, component, measure), and a pick per particle of a list of
  millions would be a second selection model.

### Visibility

A node's eye sets the cell's visibility (the engine's `isHidden`, `cell:hidden` in a session; committed, an undo step, coalesced when several are toggled in
one gesture). A group's eye (Components) hides the shown ones and restores exactly those (F-SCENE-2); the set it hid is
kept on the group in the session. Hiding a structure hides its descendants' drawing without changing their own eyes.

### Naming and collisions

A node's label is its cell's label (`cell:label`, set by rename, F-SCENE-6) or derived (an entry's id and title, a
component's target in words, a representation's type and theme). `SceneNode.label` is that plain label; two nodes of
the same parent and label read "1CBS" and "1CBS (2)" in a view (EC-32, EC-33): the suffix is computed by the view
(`sceneDisplayLabels(siblings)`, exported beside the model), never stored, never used to address (commands take refs,
selection.md).

### Presets' results

A preset's result (presets.md) lands as component cells (with their targets as queries and tags) and representation
cells under the structure, in one patch; the scene model derives their nodes like any other.

### Lazy contents and facts

Entities and chains (F-SCENE-7) are a lazy group: computed on first expand (`children(id, 'entities')`), cached by
the structure's version, a Loading row meanwhile (EC-36), read from `group(id, 'entities').state`. Facts (atoms, residues, chains, entities, models) are
computed lazily too and cached. "Show all (N)" past `scene.showAllAfter` (views.md) is the panel's; the model returns
all children.

### Code mocks

The public surface as a host uses it; `../api/index.js` stands for `@molstar/struct-plugin` and `@molstar/struct-viewer`, and what the host brings is declared at the top.

```ts
import type { SceneKind, StructPlugin } from '../api/index.js';

declare function render(rows: readonly { id: string; label: string; visible: boolean }[]): void;

export async function exampleSceneModel(plugin: StructPlugin) {
  // A host's own structure list over the headless scene model.
  plugin.models.scene.roots.subscribe((roots) =>
    render(roots.filter((n) => n.kind === 'structure').map((s) => ({ id: s.id, label: s.label, visible: s.visible }))),
  );
  await plugin.commands.run('scene.set-visibility', { node: '1cbs-structure', visible: false });

  // A component from a query; the same again changes nothing.
  const r = await plugin.commands.run('component.add', { target: 'resn REA', label: 'Retinoic acid' });
  // Switch to an assembly: components re-resolve, looks stay; one undo step.
  await plugin.commands.run('structure.set-assembly', { structure: '1cbs-structure', assembly: '1' });

  // A property, on demand.
  await plugin.models.properties.ensure('1cbs-structure', 'secondary-structure');
  return r;
}

// An extension's scene kind.
export const MembraneKind: SceneKind = {
  kind: 'ext:membrane',
  group: 'other',
  match: (c) => c.transformer === 'anvil:membrane',
  parent: (c) => c.structureRef,
  label: () => 'Membrane',
};
```

Compiled in the storybook package's `packages/struct/storybook/src/_stories/design/code/examples/scene-model.ts`.

## Features

In [features.md](features.md): F-SCENE-10 to F-SCENE-14; particle lists as nodes: F-PART-1, F-PART-2, F-PART-4, F-PART-8, F-PART-12.

## Edge cases

In [edge-cases.md](edge-cases.md), Scene model: EC-260 to EC-269; particle lists: EC-373, EC-376.

## Defaults

What the scene model draws is the default UI's, in [views.md](views.md), Scene: the virtual tree of structures, their
Entities, Sequence, Components with their representations, Other, then Volumes, Particles, Shapes and Measurements, each
row an icon, a label, its facts muted on the label's line, the eye and "…". Empty: "Nothing loaded. Open Home or drop a
file here."; crowded: the first eight children and Show all (N) (`viewerSpec.scene.showAllAfter`); lazy contents a Loading
row in place; long names are cut with the full name as the tooltip. **Mock**: `Viewer/Scene` (the mock retired) (one structure; mesoscale; same
names; lazy expand; an extension row with a fetch). **Precedent**: a 3D editor's outliner.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `config.scene.current.rule` | named, focused, selection's, every visible | F-STRUCT-8's order | a host's order |
| `config.component.fromSelection.maxRanges` | 1,000 ranges | an address list readable and re-resolvable; past it, the atoms | a host's number |
| `config.component.reresolveOnFrame` | off | a position query per frame is costly and surprising | on |
| `scene.behavior.properties-on-load` | off; `properties`: none | properties cost time; attach when something needs them | on, with ids to attach on load |
| `config.scene.facts.lazy` | on | counts of a huge structure cost time nobody asked for | eager |
| `config.scene.visibilityUndoable` | on (coalesced per gesture) | hiding is an edit of the picture | off: visibility as view state |
| `focus.behavior.on-switch` | off (the focus stays cleared) | the focused atoms may not exist after a switch; focusing again moves the camera unasked | on: the cleared focus's target focused again, re-resolved |
| `config.scene.switch.emptyComponents` | `keep` (says "empty") | a component may fill again on the next switch | `remove` (as `nullIfEmpty`) |

## Rejected alternatives

- **A component as a bundle of atoms** (what was picked): it does not survive an assembly switch, a model change or a
  re-download; kept only past the address-list limit.
- **The scene model as state of its own** (written by commands beside the tree): two truths; it is derived.
- **Rebuild the hierarchy after every tree update**: cost grows with the scene, not the change.
- **A new structure node per assembly** (switching makes a sibling): components and looks would have to be copied.

## Consequences

- session.md: `cell:hidden`, `cell:label` and a group's hidden set; which properties are on; large bundles as assets.
- commands.md: `scene.set-visibility`, `structure.set-assembly` and `.set-model` keep the structure's id; `component.add`
  returns the existing component on a duplicate.
- plugin-context.md: the custom-properties row gains the lifecycle model; the structure-hierarchy row names this draft;
  `models.scene` with a group's state, a row's `fetch` and `opens`, `label` stored plain.
- extensions.md, Scene row: a `SceneKind` with `opens` (an async command allowed, the row busy until it settles).
- presets.md: results land as component cells with targets as queries (already so).
- extensions.md: the scene row place registers a `SceneKind`.
- plugin-context.md: `models.particles` (each list's facts, targets, frame and tiles) over the engine's particle cells.
- Tests: the kind mapping over every built-in transformer (a cell either matches a kind or is plumbing); a one-node
  change re-derives one node (counted); an assembly switch keeps components and looks (fixture with two assemblies);
  properties' status transitions and cancellation; a session round trip keeps visibility, labels and hidden sets.
- Performance: derivation per changed node; facts of a 1,000,000-atom structure off the frame; Entities of a 2,000-chain
  structure listed under one frame once computed.
- Particle lists: a list's facts off the frame (attribute ranges of a million particles in one pass); a tiled list's
  facts are the tile catalog's, never a pass over the particles.

## Tensions

- **Visibility as committed** makes each eye an undo step; coalescing per gesture keeps History readable, and
  `config.scene.visibilityUndoable` lets a host make it view state.
- **Address lists by author numbering** read well and re-resolve, but a structure with duplicate author numbers
  (alternate locations, odd insertion codes) is ambiguous; the bundle fallback covers it, said in the facts.

## Self-check

The claim: a component is what it selects. Negated: a person picks atoms precisely and expects exactly those, whatever
the structure becomes. Within one structure the address list is exactly those atoms; across a switch the same residues
are the reasonable reading, and the bundle form remains for picks too scattered to write. Carried as the limit.

## In the specs

| Decision | Where |
|---|---|
| The scene derived from the engine's tree per changed cell; nodes by cell ref | plugin/scene › Scene |
| The kind registry; hidden plumbing cells | plugin/scene › Scene › Kinds |
| A component is a target with a label and tags | plugin/scene › Scene › Components |
| Switches update the structure cell in place and re-resolve | plugin/scene › Scene › Switches |
| The custom-property lifecycle | plugin/scene › Properties |
| Rows that open a view; fetch and group states; plain labels | plugin/scene › Scene |
