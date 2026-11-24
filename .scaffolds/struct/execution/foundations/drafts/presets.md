# Presets: a preset is data out, applied as one undo step

**Provisional: for review with the other drafts.**

## Intent

A person opens a structure and sees a sensible picture at once; one click turns it into another (cartoon, atomic
detail, a surface, illustrative); a host ships its own looks; a person keeps the look they made and applies it to the
next structure. That is what presets are for (F-LOAD-11, F-STRUCT-5, F-COMP-3). This draft says what a preset is in
the plugin, so presets are previewable, undoable in one step, recorded in the session, drawn by the one params form,
added by extensions and tested headless.

The plugin's part: the preset registry, the apply command, the automatic choice, the session record. The viewer's: the
Preset group of the structure menu and the command menu, the preset's form in the inspector, "Save look as preset".

## Precedents

- **The Mol\* plugin engine's presets** (hierarchy presets on a trajectory, representation presets on a structure):
  taken, the catalog (auto, atomic detail, polymer cartoon, polymer and ligand, protein and nucleic, coarse surface,
  illustrative, molecular surface, level of detail, mesoscale, empty; default, all models, unit cell, supercell,
  crystal contacts, crystal symmetry), their params (common: hydrogens, quality, theme with carbon and symmetry colors,
  focus), the size thresholds of the automatic choice. Not taken: a preset as a function that builds through the
  state builder as it goes (its effects cannot be previewed, diffed or tested without an engine, and its result is
  known only after the fact).
- **MolViewSpec**: a declarative tree of components (by selector) and representations (by type, with colors): taken,
  a preset's result has the same shape and can be written as one.
- **Seq\*'s track templates**: a template expands to nodes against the data it meets: taken, components written as
  queries, resolved against the structure the preset is applied to.

## Decision

### What a preset is

```ts
interface StructPreset<P extends PD.Params = PD.Params> {
  id: string;                          // 'atomic-detail', 'ext:anvil-membrane'
  kind: 'hierarchy' | 'representation';
  title: string; description?: string; group?: string;      // the menu's grouping (Basic, Surfaces, Quality, …)
  params(facts: StructureFacts): P;    // ParamDefinition params; a provider in the editor registry
  applies?(facts: StructureFacts): boolean | string;        // false or a reason: listed greyed with it
  build(facts: StructureFacts, values: PD.Values<P>): PresetResult;   // pure: no engine, no effects
}

interface PresetResult {
  nodes: SceneNode[];                  // components (a query, a label, tags) with their representations, as repr nodes
  view?: { focus?: Target; camera?: 'reset' | 'keep' };     // what the view does after
  issues?: Issue[];                    // "no ligand found": said, not failed
}
```

- **`build` is pure**: it reads `StructureFacts` (sizes, entity kinds, polymer gaps, has carbohydrates, has a
  confidence score, the space group, the model count; computed once per structure and cached), never the engine.
  Components are written as **queries** (keywords or an expression), never refs, so a result applies to any structure
  and reads the same in a session. Why: previewable (build, then preview the patch), diffable, testable in Node with no
  engine, and the same result written into a session or a MolViewSpec.
- **Hierarchy presets** build what a trajectory becomes (which models, which assembly, symmetry); representation
  presets build what a structure shows. A load names one of each, or neither (the configured defaults).

### Applying a preset

`structure.apply-preset({ target, preset, params, mode })` (commands.md) builds the result and applies it in **one
engine transaction with a checkpoint** ([plugin-context.md](plugin-context.md), Commands and undo): one commit, one undo
step, one history label ("Preset: Atomic detail"). Modes:

| Mode | What happens | Default for |
|---|---|---|
| `replace` | the structure's components and representations are replaced | the menu's Preset group, a load |
| `keep-mine` | only the components a preset made are replaced; the person's own stay | when the structure has components the person made (asked once in the menu as a toggle) |
| `add` | the result is added beside what is there; a same-named component gets "(2)" | an extension's preset (a membrane, a quality look) |

- **Tags**: every node a preset makes carries `preset:<id>` and its params' hash; a person's own nodes carry none. The
  scene panel tells them apart (EC-34), `keep-mine` reads them, and the session keeps them.
- **Preview, pure presets only**: hovering a pure preset in the menu (after the browse delay) builds its result
  (a dry run) and shows it as a transient overlay, reverted on leave, never a commit, and only under
  `config.preview.maxAtoms` (plugin-context.md, Commands and undo). A wrapped preset has no hover preview: its row
  shows its thumbnail and description, and it applies on click (review 1, A3).
- **The session records the result and the preset**: the nodes (the truth) and, on the structure, `appliedPreset: { id,
  params }`, so "Apply again" and "Reset to preset" work after a reload, and a session opened without the preset's
  extension still draws (the nodes are there; the preset is greyed with its reason).
- **Selection and focus** are not touched by a preset; `view.focus` moves the camera only (a view effect, not undone).

### The registry

`plugin.models.presets` (reactive): the composed presets by kind, each with its `applies` per structure. Features and
extensions add presets declaratively (`StructFeature.presets`, `StructExtension.presets`, composition.md); a lazy
extension's presets are in its stub (title, group, kind) and load on first apply. A preset is a provider in the editor
registry under `preset:<id>` (commands.md, Parameter UI everywhere): its params are drawn by the one form, and a preset
may bring its own quick view (a tile with a painted thumbnail) and editor.

### The engine's presets, wrapped

Until each is ported, an engine preset is wrapped as a `StructPreset` with `wrapped: true` and no `build`: it **applies
for real**. The engine's state tree has no branches, and an engine preset commits through the builders step by step,
reads the component manager's options and updates the focus representation, so it cannot be run aside and read back
(review 1, A3). Applying a wrapped preset takes the command's checkpoint, runs the engine preset inside the command's
transaction, and records `appliedPreset` and the `preset:<id>` tags on what it made (the cells added under the
structure during the run); undo restores the checkpoint. What a wrapped preset lacks: hover previews, a dry run, a Node
test without the engine. Each is a row of plugin-context.md's replacement list (trigger: the preset wanted in previews,
or the engine's builder in the way). The built-in catalog is ported first (it is data-shaped already: components by
static type, representations with a theme); extensions' presets stay wrapped until their packages port them.

### The automatic choice

The `auto` representation preset is a rule over facts, every number in it configured:

| Size (atoms, configured) | Preset |
|---|---|
| small | atomic detail (carbohydrate symbols on) |
| medium | atomic detail, or polymer and ligand when polymer gaps are frequent (`gapRatio`) |
| large | polymer cartoon |
| huge, gigantic | coarse surface; level of detail when the model is mesoscale |

A model carrying a confidence score opens colored by it (F-LOAD-1) through the same rule (`auto.qualityTheme`).

### Saved presets

"Save look as preset" (`preset.save-current({ target, title })`) writes the structure's components (as queries,
generalized from the structure: chain and entity names by role where the facts allow, else as written) and their
representations as a **data preset**: a `repr` subtree with a title, kept in the `storage` port (the person's) or
shipped by an app (`config.presets.saved`). A data preset is a `StructPreset` whose `build` instantiates the subtree;
it can be exported as a file (the session's encodings), and a MolViewSpec file holding one structure's components can
be read as one (gate question).

### Code mocks

```ts
// A feature's preset, pure.
export const PolymerAndLigand: StructPreset<typeof CommonPresetParams> = {
  id: 'polymer-and-ligand', kind: 'representation', title: 'Polymer and ligand', group: 'Basic',
  params: () => CommonPresetParams,
  build: (facts, p) => ({
    nodes: [
      component('polymer', 'Polymer', [repr('cartoon', { color: p.theme.global ?? 'chain-id' })]),
      component('ligand', 'Ligand', [repr('ball-and-stick', { color: 'element-symbol', carbon: p.theme.carbon })]),
      ...(facts.hasCarbohydrates ? [component('branched', 'Carbohydrate', [repr('carbohydrate')])] : []),
    ],
  }),
};

// Applying, headless; one undo step.
await plugin.commands.run('structure.apply-preset', { target: '@structure-1', preset: 'polymer-and-ligand', mode: 'replace' });
await plugin.api.structure.applyPreset({ preset: 'auto' });            // the selection's structures, else all

// Previewing what a preset would do, without applying.
const result = plugin.models.presets.build('@structure-1', 'molecular-surface', { quality: 'high' });
const patch = plugin.models.scene.diff('@structure-1', result.nodes);  // what would change

// A load with presets and the auto rule's numbers set by the host.
const plugin2 = await createStructPlugin(DefaultStructPluginSpec(), {});
await plugin2.api.data.loadEntry({ ids: ['1cbs'], hierarchy: 'default', preset: 'auto' });
```

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `config.presets.defaultRepresentation` | `auto` | a sensible picture for any size | any representation preset id; per load (`preset`) |
| `config.presets.defaultHierarchy` | `default` (first assembly, else the model) | what a deposited entry means | any hierarchy preset id; per load (`hierarchy`) |
| `config.presets.auto.sizeThresholds` | the engine's structure size thresholds | one notion of size across the engine and the plugin | a host's numbers |
| `config.presets.auto.gapRatio` | 3 (residues per gap) | below it, a cartoon breaks too often to read | a host's number |
| `config.presets.auto.qualityTheme` | on | a predicted model's confidence is the first thing to see | off |
| `config.presets.applyMode` | `replace`; `keep-mine` when the person has components | a person's work is never lost silently | per call (`mode`) |
| `config.presets.preview` | on for pure presets, after the menu's browse delay, under `config.preview.maxAtoms` | see before choosing | off |
| `config.presets.saved` | none | a library ships no looks of its own beyond the catalog | an app's data presets |
| `config.presets.omit` | none | a composition may hide catalog presets | ids to leave out of the menu |

## Rejected alternatives

- **Keep the engine's presets as the model** (functions that build as they go): no preview without effects, no diff,
  no Node test without an engine, and the session would record only their effects; kept as the wrapped form, not the
  model.
- **Record only the preset in the session** (`appliedPreset` and replay it on open): a preset changed or missing
  would change or lose the scene; the nodes are the truth, the preset is a note on them.
- **Components by ref in a preset**: a preset would apply to one structure only; queries generalize.

## Consequences

- composition.md: `StructFeature.presets` and `StructExtension.presets`; a lazy stub lists its presets.
- commands.md: `structure.apply-preset` with `mode`; `preset.save-current`, `preset.remove-saved`, `preset.export`;
  the menu's Preset group reads `plugin.models.presets`.
- formats.md: loads take `hierarchy` and `preset` (names or `{ id, params }`); URL parameters map onto them.
- session.md: `appliedPreset` on a structure node; `preset:<id>` tags on the nodes a preset made.
- plugin-context.md: the presets row of the ownership table (registry, apply in one transaction with a checkpoint,
  over wrapped engine presets); a replacement-list row per wrapped preset group.
- views.md: the structure menu's Preset group with painted thumbnails, the mode toggle when the structure has the
  person's components, "Apply again" and "Reset to preset" in the inspector, "Save look as preset" in the structure
  menu. Mock: `Mocks/Presets` (the group with thumbnails and a preview; keep-mine; a preset that does not apply with its
  reason; a saved preset).
- extensions.md: Anvil, Model Archive, DNATCO, RCSB, PDBe, wwPDB, G3D add presets through the registry; their
  preset forms are editors (`preset:<id>`).
- Edge cases: EC-34 (preset components and a person's), EC-252 to EC-255 below.
- Tests: every built-in preset's `build` in Node against a fixture's facts (snapshot of its nodes); apply then undo
  restores the tree exactly; each wrapped preset applied and undone through the engine (the medium lane); a session
  saved after a preset opens with the same nodes when the preset is missing.
- Performance (budgets in plugin-context.md, Performance): `build` for the catalog on a 1,000,000-atom structure's facts
  within one frame; facts computed once per structure; a preview shown as an overlay without rebuilding untouched
  representations.

## Edge cases

In [edge-cases.md](edge-cases.md), Presets: EC-252 to EC-255, and EC-34.


## Tensions

- **Wrapped presets have no preview** until ported; the catalog is ported first, so the menu's common presets preview
  from the start.
- **Generalizing a saved look's components into queries** is heuristic (chain names by role); what cannot be
  generalized is kept as written, and the preset then applies only where those names exist (said by `applies`).
- **MolViewSpec as a preset format**: close in shape; whether a one-structure MVS file is a preset is a gate question.

## Self-check

The claim: a preset is a pure function from facts to nodes, applied as one undo step. Negated: a preset must observe the
built scene as it goes (a later component depends on what an earlier representation computed). The engine's presets
do not today beyond reading the structure and the configuration; a preset that did would stay wrapped. Carried as the
wrapped form.

## In the specs

| Decision | Where |
|---|---|
| A preset is pure data out, applied in one transaction; wrapped presets apply for real | plugin › Presets |
| Apply modes and tags | plugin › Presets › Apply |
| The automatic choice and its configuration | plugin › Presets › Auto |
| Wrapped engine presets | plugin › Presets › Wrapped |
| Saved presets | plugin › Presets › Saved |

## Gate questions

1. **A preset is pure** (`build(facts, params) → nodes`), engine presets wrapped until ported: recommended yes.
2. **`keep-mine` as the default** when the person has components of their own: recommended yes.
3. **Preview on hover** in the menu (transient, after the browse delay): recommended yes.
4. **Saved presets** in the first version, or later: recommended first version (small, and the look a person made is
   what they want next time).
5. **A one-structure MolViewSpec file as a preset**: recommended later.
