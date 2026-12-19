# Selection: one target type, and what is selected, focused, hovered and marked

## Intent

Commands, events, components, presets, style layers, measurements and a host's code all need to say *which atoms*.
This draft gives them one serializable type, `Target`, and says how it resolves, which numbering addresses use, what
the live selection is and how it differs from named selections, focus, hover, highlight and marks, and what each costs
on a structure of a million atoms. It also settles two contradictions between the drafts (focus, and the selection's
"groups, history").

The plugin's part: `Target`, its reader and resolver, `plugin.models.{selection, focus, hover}`, named selections,
the keyword registry. The viewer's: the selection bar, the Selection panel, the target field's editor
([commands.md](commands.md), Parameter UI everywhere).

## Precedents

- **The Mol\* plugin engine's selection manager** (a `Loci` per structure, add, remove, set, toggle with a
  granularity, a history of additions): taken, the operations, the granularity, the additions' order. Not taken:
  `Loci` as the stored and exchanged form.
- **MolViewSpec selectors** (`{ label_asym_id, beg_label_seq_id, … }`, keywords like `polymer`, `ligand`): taken, the
  address forms as data, keywords as a closed set an extension extends.
- **Seq\*'s queries and addresses** (an expression language, addresses by id, resolution per section): taken, parse
  once, resolve per scope, cache by version.

## Decision

### `Target`: the one addressing type

```ts
type Target = {
  structures?: 'current' | readonly string[];   // scene node ids; default 'current' (scene-model.md)
  select: Address;
};

type Address =
  | { all: true }
  | { selection: true }                                  // the live selection, resolved at run time
  | { keyword: string }                                  // 'protein', 'ligand', 'water', … (the keyword registry)
  | { address: string; numbering?: 'auth' | 'label' }    // 'A:12-40.CA', 'A:12, B:30-35', '2' (an entity)
  | { query: string; language: 'molscript' | 'pymol' | 'vmd' | 'jmol' | string }
  | { expression: MolScriptExpression }                  // a query already compiled (JSON)
  | { bundle: ElementBundle; structureHash: string }     // exact atoms of one structure version
  | { node: string }                                     // a scene node: its component's target, or the whole structure
  | { combine: 'union' | 'intersect' | 'subtract'; of: readonly Address[] }
  | { around: Address; radius: number; wholeResidues?: boolean }
  | { live: 'selection' | 'focus' };                     // the current selection or focus, read at resolution
```

- **Serializable**: plain JSON; what a session stores, a command takes, an event carries, a component holds. The text
  forms of commands.md's Targets (`selection`, `protein`, `A:12-40`, `@node`, a query) are read into a `Target` by
  the target reader; `printTarget(t)` gives the text back where one exists.
- **One normal form**: `normalizeTarget(t)` (keywords and addresses compiled to an expression, unions flattened,
  bundles sorted) gives a canonical key; equal targets resolve once (the cache) and duplicates are found by it
  (F-COMP-1).
- **`Loci` on request**: `toLoci(plugin, resolved)` in `@molstar/struct-plugin/loci` (the entry that imports
  `@molstar/model`; the plugin's scene, since the bundles name its structures): a `ReadonlyMap<Ref, Loci>`, one per
  structure the target selects atoms in, a structure gone since the resolve left out; the main entry's types never name
  `Loci` (plugin-context.md, Tensions).

### Resolution

`plugin.targets.resolve(target) → ResolvedTarget`: per structure in scope, an element bundle and its counts
(atoms, residues, chains), cached by (canonical key, structure version). A target that resolves to nothing is
`not-found` with what was searched (commands.md); one that should name one structure and finds several is
`invalid` on its `target` field: its result's hint and `allowed` name the structures it found, and the target field's completion offers the text once
per structure (`1CBS · A:12-40`, `4HHB · A:12-40`), so a person picks before running instead of after failing
(`Viewer/Command menu` (the mock retired)).

- **Parse once, resolve per structure**: a query is parsed and compiled when read (errors with their position, never
  run, EC-5); the compiled expression runs per structure.
- **Numbering**: addresses read **author** numbering by default (chain, residue number and insertion code as papers
  print them, `config.targets.numbering`); `numbering: 'label'` or a `label:` prefix reads label numbering. The hover label
  and the address printed for a pick use the same numbering, so a person can type back what they read.
- **Keywords** are a registry: each a name, a description and an expression; the built-in set (protein, nucleic,
  ligand, water, ions, polymer, branched, backbone, sidechain, hydrogens, …) and an extension's
  (`StructFeature.targets.keywords`: `membrane-residues`, `clashes`). A keyword an extension owns is unknown when the
  extension is not composed (`not-found`, naming the extension when the session says it).
- **Languages** are composed (`StructFeature.targets.languages`): MolScript is built in; PyMOL, VMD and Jmol come
  from `@molstar/struct-query-language`'s transpilers as features, so a minimal plugin carries none.
- **The default language** of typed query text (`config.targets.defaultLanguage`) is **PyMOL** in the default
  composition and MolScript in the minimal one (the only one it carries). Why: typed text is what people already know
  (PyMOL's selection syntax is the most widely typed in structural biology); MolScript stays the form every language
  compiles to and the one a `Target` stores once compiled (`expression`), so the stored form does not depend on the
  default (F-SEL-9).

### The live selection

`plugin.models.selection`: what is selected now, **view state**: never saved, never an undo step (plugin-context.md's
undo table), with its own short history instead (below). It is written **through the engine's selection manager**
(an adapter): the engine's select behavior re-applies its marks from that manager on every representation rebuild,
so the plugin's model and the engine's manager never disagree.

```ts
interface SelectionModel {
  readonly byStructure: ReadonlyState<ReadonlyMap<string, { bundle: ElementBundle; count: Counts }>>;
  readonly summary: ReadonlyState<{ label: string; count: Counts; structures: readonly string[] }>;
  readonly additions: ReadonlyState<readonly Target[]>;    // the order of additions (F-SEL-12), newest last
  readonly granularity: ReadonlyState<Granularity>;        // what a click selects (F-SEL-2): `config.interaction.granularity.select`
  readonly mode: ReadonlyState<'interact' | 'select'>;     // the canvas's click mode (ux-principles.md, 2)
  readonly lastPicked: ReadonlyState<Target | undefined>;  // where Shift+click extends from; none: a plain add
  readonly previous: ReadonlyState<readonly SelectionEntry[]>;  // the selection history, newest first, bounded
  readonly named: ReadonlyState<readonly NamedSelection[]>;     // the session's named selections, by name
  asTarget(): Target;                                       // the selection as a target: an address list, else bundles
}
```

- **The truth is the bundle per structure** (fast for picks, toggles and 3D marks); `asTarget()` writes it as an
  address list (by author numbering, ranges compressed) when it is named, made a component, sent in an event or
  shown, and as `{ bundle, structureHash }` past `component.fromSelection.maxRanges` (scene-model.md).
- **Operations** (`selection.set`, `.add`, `.remove`, `.toggle`, `.extend`, `.invert`, `.expand`, `.around`,
  `.clear`) take a target and the granularity; each is one model write and one marks update per frame (coalesced).
- **Extend** (Shift+click, `selection.extend`): from `lastPicked` to the target along the sequence (or the structure's
  order for non-polymers), toggled: removed when all of it is selected, else added (v5's toggle-extend, SELECT-3,
  2026-11-27); with no earlier pick it is a plain toggle (`Viewer/Selection` (the mock retired)). Every
  pick and toggle sets `lastPicked`; a clear unsets it. One grammar on every surface and in both modes
  (ux-principles.md, 2).
- **Additions** (F-SEL-12) are the order of what was added, used by measurements and superposition; bounded
  (`config.selection.additions.limit`), remapped when a structure changes (as components are), dropped with it. They
  are not an undo history. **Measure from the selection** reads the additions only: the last two, three or four atoms
  added make a distance, an angle or a dihedral; a selection made as a range (a residue, a query) says "A distance
  needs 2 atoms" and offers the Measure tool for picking. Why: the order of atoms in a range is not one the person
  chose.
- **`selection.set-granularity` takes the gestures whose pick reads a level at run time**: `select` now; `hover`
  joins with the canvas toolbar's level sets (F-HOVER-3), `measure` with the Measure tool's click, `focus` with the
  double click's normalization, `lasso` when built. Until then their levels are `config.interaction.granularity.*`.
  Why: a gesture no pick reads would make a command that changes nothing.
- **On a structure switch** the selection re-resolves from `asTarget()` taken before the switch (scene-model.md).
- **The selection history** (the author's A5): every change that replaces or clears a non-empty selection pushes the
  one before it (as `asTarget()` plus its label and count) onto `previous`, bounded by `config.selection.historySize`;
  `selection.previous` restores the newest (again: the one before), `selection.restore { index }` any entry (the
  summary menu's list). A clear says "Selection cleared · Restore" (a toast with the action, for `viewerSpec.restoreMs`,
  the one restore time of every Restore in the viewer); a stray click cannot clear it at all when the press moved past
  `viewerSpec.interaction.clickSlopPx` (a rotate). A double-click in Select mode runs its two clicks at once (no wait
  for a second click) and then `focus.set`; the repeat of the same click writes no second entry, so the history keeps
  one. Transient: never saved, never undone; a structure removed drops its entries.
- **In a session**, a bundle past `config.session.inlineMaxBytes` (a named selection, a component made from a large
  selection) is written as an asset (session.md).

### A selection of any kind

The author, 2026-11-27 (SELECTION-ANY, its draft in the slice-2 work folder agreed "As recommended"): "our 'selection
manager/model' should be able to persist any kind of selection. and the depeding on the UI that uses we filter that.
And this shoudl lead to clipping volumes etc. and also this means there is a gap in the 'granularities' .. e.g. to be
able to select entire 'shape'". Why: v5 drew a volume's or a shape's selected parts as marks but kept only structures,
so no action read them and a rebuild lost them.

- **Parts by node, one kind each**: the live selection holds, per node, one part of the node's kind: `structure` (the
  bundle, as above), `volume` (cells, segments or the whole volume), `shape` (groups, instances or the whole shape),
  `particles`. A streamed density is its own node, its own part.
- **An adapter per kind** (lazy past structures): add, subtract, toggle, extend, is-empty, count and words ("14
  cells", "1 shape"), bounding sphere, remap on a rebuild. Extend is along an order where the kind has one (residues,
  particle and cell indices, numbered groups); otherwise a toggle.
- **The same rules as structures'**: view state, never saved and never an undo step; the selection history, the
  summary and Restore cover every kind. Named selections, `asTarget()` and components stay structure parts (a target
  addresses atoms).
- **Consumers filter**: Color, Show as, Make a component, Superpose, Move, Measure's atoms and the sequence band read
  structure parts; Clipping (placed from the selection), Focus, the camera's frame, Expand to and Around read every
  part (by its bounding sphere or box); a volume's tools read volume parts. A section with nothing of its kind is greyed
  with its reason; one reading one kind of several says what it uses ("Colors the 2 residues; volume cells are not
  colored"). Invert and Select all act within the kinds already selected.
- **Granularities per kind**: Structure (Atom … Structure, All instances), Volume (Cell, Segment where segmented,
  Whole volume), Shape (Group, Instance, Whole shape), Particles (Particle, Whole list); one level kept per kind, each
  kind's default its finest but structures' (Residue). The engine's `Loci.Granularity` gains the volume, shape and
  particle levels (`@molstar/model`, measured: none on the hot path).
- **Particles are in now** (their picks exist).

### Acting on the selection

The selection is shown with what you do with it (the author: "combine the "selections" with the actions on them";
views.md, Selection): the actions that take a target (`representation.color`, `representation.set`,
`representation.hide`, `component.add`, `measurement.add`, `clipping.add`, `superposition.*`, `focus.set`,
`focus.keep`) take `target: { select: { selection: true } }` (the live selection, resolved at run time; an alias of
`asTarget()`), so one form serves the Selection panel's sections, the selection bar and the command menu. Each runs as
one step and says what it acted on ("Colored 8 residues"); an empty selection makes them `blocked` with "Select
something first" (EC-70). A layer made from the live selection keeps each structure's own part (themes.md, Style
layers; SELECTION's fix round, 2026-11-26).

- **Color** is `representation.color { target, color }`, the sentence, compiled into a color style layer
  (themes.md, Style layers): the layers model is the truth, the bar and the section run the same command. A second
  color on the same atoms replaces the layer of the same place and kind; other kinds stack (themes.md).
- **Actions that need input** (Make a component, Measure, Clip, Superpose) open their section of the Selection panel
  from the summary's menu ("…" on the label), never run at defaults; Focus and Show in Scene run at once.
- The history and the named selections are reached from the summary's menu, not as lists in the panel's body.
- **The summary across structures** names each structure with its count up to `viewerSpec.selection.summary.namedStructures`
  (3), then "and N more structures" (EC-72).

### Named selections (no "groups")

A **named selection** is a committed query: `selection.save-named({ name })` stores `asTarget()` (an address list or a
query, never bundles where an address list fits) in the session's `selections` level; `selection.apply-named` resolves
it again. An undo step; saved. Saving under a name that exists replaces it (a commit, so Undo brings the old one
back), never asks. Offered in three places: the summary's menu, the target field's completions, and the command
menu's Select group. "Groups" are not a separate concept: a named selection is the group.

### Focus

Focus is **transient** (session.md is right): what the person is looking at closely, never saved and never undone.

```ts
interface FocusModel {
  readonly current: ReadonlyState<{ target: Target; options: FocusOptions } | undefined>;
  readonly history: ReadonlyState<readonly Target[]>;      // recent foci, newest first (F-FOCUS-2), bounded
}
interface FocusOptions { surroundings: number; showInteractions: boolean; frame: boolean }
```

- `focus.set` resolves the target, draws its surroundings (the focus representation within `focus.radius`), frames the
  camera when `frame`, and dims the rest when asked; focusing the same again changes nothing (F-FOCUS-1).
- **Not in the session**: snapshots keep the camera (a view effect), not focus; a v5 focus is dropped on translation
  (session.md). A host that wants a story step to focus writes the camera and a component.
- **History** is a short list of recent foci for "Focus again…", bounded (`focus.history.limit`), transient.

### Hover, highlight, selection, focus, marks

| | What | Owner | Set by | Saved | Undone | Drawn as |
|---|---|---|---|---|---|---|
| hover | what the pointer is over | `models.hover` | the canvas, a row, the sequence; `hover.set` from code | no | no | the hover highlight and label |
| highlight | something shown from code or another view | `models.hover` (a second channel) | `highlight.set` (the sequence, a card) | no | no | the highlight color |
| selection | what operations act on | `models.selection` | clicks in Select mode, `selection.*` | no (named: yes) | no (named: yes) | the selection color |
| focus | what is looked at closely | `models.focus` | a click (Interact), a double click (Select), `focus.set` | no | no | surroundings, framing, dimming |
| marks | ranges a view points at (F-FOCUS-5) | `models.marks` per owner | `highlight.mark` | no | no | two tones, optional dimming |

Each surface binds the same models (ux-principles.md, one grammar); a host reads and sets them through the same
commands.

### Measurements

A measurement addresses its atoms by **bundle and structure hash** (exact atoms of one structure; a distance between
two atoms is two atoms, never a query). On a switch they are re-mapped by atom identity, else dropped with an issue
(scene-model.md, EC-261). Measurement cells keep their bundles in the session; their labels print the atoms in the
selection's numbering.

### Queries in the principles

Struct\* needs query rules (a target language, parse once, resolve per scope, errors as data). Seq\*'s `queries`
module **moves into the shared principles package** (a module moves when a second scaffold needs it,
`.scaffolds/AGENTS.md`, Rules: Struct\* is the second), with its dependency on the agent-interface module made
optional (Struct\* adopts no agent tools), and Struct\*'s manifest lists it.

### Performance

- Resolving a keyword on a 1,000,000-atom structure under one frame once compiled; a cached target costs a lookup.
- A click toggle costs the residue's atoms, not the selection's size (bundles as ordered sets, `@molstar/core`'s
  `OrderedSet`).
- Marks are written once per frame however many operations ran (coalesced).
- The hover path allocates nothing when no host listens (events.md); `asTarget()` is computed only when asked.

### Code mocks

The public surface as a host uses it; `../api/index.js` stands for `@molstar/struct-plugin` and `@molstar/struct-viewer`, and what the host brings is declared at the top.

```ts
import { type StructPlugin, type Target } from '@molstar/struct-plugin';
import { toLoci } from '@molstar/struct-plugin/loci';

export async function exampleSelection(plugin: StructPlugin) {
  // Text and data are the same target.
  const t1 = plugin.targets.read('A:12-40'); // { select: { address: 'A:12-40' } }
  const t2: Target = { select: { query: 'resn REA', language: 'pymol' } };
  const r = plugin.targets.resolve(t2); // per structure: bundle, counts

  // The selection as a target, kept as a named selection.
  await plugin.commands.run('selection.set', { target: { select: { keyword: 'ligand' } } });
  await plugin.commands.run('selection.save-named', { name: 'Ligands' });

  // A host passes an event's target straight back.
  plugin.on('click', (e) => e.target && plugin.commands.run('focus.set', { target: e.target, frame: true }));

  // Loci for a host that speaks @molstar/model: a map, one per structure (Ref → Loci).
  const loci = toLoci(plugin, plugin.targets.resolve(t1));
  return { r, loci };
}
```

Compiled in the storybook package's `packages/struct/storybook/src/_stories/design/code/examples/selection.ts`.

## Defaults

What the selection draws is the default UI's, in [views.md](views.md): the selection bar on the stage (the summary,
Color, Show as, Clear, the mode), the Selection panel (the structures with their counts, named selections, the actions'
sections; Superpose's reference the first of the selection's structures, five listed then "Show all (N)", EC-368), the
Select-mode hint in one line, and Restore after a clear (`viewerSpec.restoreMs`). **Mock**: `Viewer/Selection` (the mock retired).
**Precedent**: a 3D editor's selection bar over the viewport, its actions beside the selection.

## Features

In [features.md](features.md): F-SEL-13 to F-SEL-16.

## Edge cases

In [edge-cases.md](edge-cases.md), Selection: EC-270 to EC-279.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `config.targets.numbering` | `auth` | what papers and people read | `label` |
| `config.targets.languages` | MolScript; PyMOL, VMD, Jmol in the default composition | a minimal plugin carries no transpilers | per composition |
| `config.targets.defaultLanguage` | `pymol` (default composition), `molscript` (minimal) | what people type | any composed language |
| `config.selection.historySize` | 10 | a lost selection is one Restore away | 0 (off), any |
| `viewerSpec.restoreMs` | 8,000 ms | one restore time for every Restore (selection, snapshot, layer) | any |
| `config.selection.additions.limit` | 64 | measurements need four, superposition a few; bound the memory | a host's number |
| `config.selection.saveNamed.onExisting` | `replace` (undoable) | a name means one thing; Undo brings the old back | `suffix` ("Ligands (2)") |
| `config.selection.measureFrom` | `additions` (atoms in the order added) | a range has no order the person chose | `additions-or-range` (a range's first and last atoms) |
| `viewerSpec.selection.summary.namedStructures` | 3 | the summary stays one line | any |
| `viewerSpec.selection.namedIn` | summary menu, target completions, Select group | a named selection is found where a target is typed or picked | any subset |
| `config.focus.history.limit` | 10 | "Focus again" lists recent ones | a host's number |
| `config.focus.radius` | 5 Å | the usual surroundings | a host's number; per call |
| `config.focus.frame` | on | focusing means looking at it | off; per call |
| `config.targets.cache.size` | 256 resolved targets | repeated targets (hover label, layers) resolve once | a host's number |

## Rejected alternatives

- **`Loci` as the public type**: not serializable, ties every host to `@molstar/model`; kept behind `toLoci`.
- **The live selection saved and undone**: looking around must not cost undo steps (commands.md); named selections
  are the saved form.
- **Selection groups** as a concept beside named selections: two ways to keep a set of atoms.
- **Focus in the session**: a story step is a camera and the scene; focus is a way of looking now.
- **Measurements by query**: a distance is between two exact atoms.

## Consequences

- commands.md: `selection.save-named`, `.apply-named`, `.remove-named`, `.extend`, `.restore { index }`;
  `representation.color` compiled into a color layer; the target param's type is `Target`; Targets read into it.
- plugin-context.md: `models.selection` with `mode`, `lastPicked`, `named` (the interface above).
- events.md: `Target` is this type.
- session.md: `selections` holds named selections as `Target`s; focus is not saved (already so).
- plugin-context.md: the selection and focus rows (Edits below); the `Loci` tension settled.
- scene-model.md: components hold `Target`s.
- The principles: `queries` moves into the shared package, in its own change to `.scaffolds/principles`.
- Tests: the target reader over every text form (round trip with `printTarget`); normalization equal for equal
  targets; resolution cached by structure version; author and label numbering on a fixture with insertion codes;
  the selection's operations headless with counts; `asTarget()` round trip on picks; focus not in a saved session.
- Performance: keyword resolution on 1,000,000 atoms; toggles independent of the selection's size; marks coalesced.

## Tensions

- **The bundle as the live truth, the target when asked**: picks stay fast; the address list written on demand can be
  long for scattered picks, and past the limit the saved form is exact atoms of one structure version.
- **Author numbering by default** reads as people expect but is not unique in every file; label numbering is always
  unique, and the result says which one was read.

## Self-check

The claim: one serializable `Target` serves every place that names atoms. Negated: a place needs atoms that no
`Target` can name (atoms of a structure version that no longer exists). The bundle with its structure hash names
them, and fails honestly when the version is gone; carried as that limit.

## In the specs

| Decision | Where |
|---|---|
| `Target`, its normal form, `Loci` from the `loci` entry | plugin/commands › Targets |
| Resolution, numbering, keywords, languages | plugin/commands › Targets › Resolution |
| The live selection as view state; additions | plugin/scene › Selection |
| Named selections replace groups | plugin/scene › Selection › Named |
| Focus is transient, with a short history | plugin/scene › Focus |
| Hover, highlight, selection, focus, marks | plugin/scene › Selection › Channels |
| Measurements by bundle and structure hash | plugin/scene › Measurements |
| Extend from the last pick; measure from the additions; ambiguity per structure | plugin/scene › Selection |
| `queries` in the shared principles package | design-only: a principles change |
