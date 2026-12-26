# CDN and call: `molstar` composes ways to say a scene; MolViewSpec is one, parts are another

**Where it stands (2026-12-25).** Built, and their specs are the truth: MolViewSpec in a page, a place in and out, the click, the parts, `superpose`, `transform`, `definePart` (Decisions 1 to 3 below are their design, kept for the reasons), panels, Scene and one control alone. 5.x's pages and `molstar`'s own entry and files (Decision 5) are built too. **To build, and what this draft is now for: the guide's module (Decision 4), Seq\* in a page.** Scripts as scenes are built by their own lane ([languages.md](languages.md), Decision 5).

*Read*: in the code or the published 5.14.0. *Run*: tried. *Measured*: gzip. *Estimated* and *assumed* say so. The author's rulings: [rulings.md](rulings.md); nothing is published from this branch.

## Intent

- "it should be composable, like a monad. because everyone wants their different flavor of 'simple'" (the author). A person's own "simple" is a function of theirs that returns a part. Ours are written with the same parts. Seven kinds are the core's until `definePart` (the second release); a flavor needs none of its own.
- "mol\* should feel as a natural extension of whatever app embeds it": the app has the layout, the words and the click; the picture stands in it.
- "we should actually expose molviewspec (and potentially) other 'Specs' easily", and the parts are "another 'extension'", "which the main molstar just 'composes'".
- An agent writes it from one example line; where its guess is wrong, there is a way from the mistake to the right line. A page written for `molstar@latest` in 5.x runs on 6 unchanged.

## Precedents

- `StructPluginSpec`: ordered lists, joined by id, checked (`packages/struct/plugin/src/compose.ts`). React: the page's function is called again at each change, its result compared. PyMOL and ChimeraX: what, then where (`color red, resi 45`). MolViewSpec: the words. 5.x: one script, one global.

## Decision 1: parts (stage 2)

**As built (PARTS-1), where it differs from the text below; `packages/extensions/parts/_spec/README.md` says the rest:**

- **`distance` and `angle` are the document's nodes** (ruled 2026-12-25), not `measurement.add-*` runs: one undo step with the update, saved and written out with their part, gone with it. They are not in Measure's list. An end that is not one atom, or not there, is an issue and nothing is drawn: no number for other atoms than named.
- **Parts read with a file's rights** (ruled), as a document in the same `mount` does: the page's folder and public `https:`; `readAs: 'host'` widens, with the same hint. A default can be widened later, not narrowed.
- **`mount(element, scene | scene[], options?)`, `update(scene | scene[], options?)`** (ruled, after the review of `mount`): `scroll` (`page`, default) and `background` beside `readAs`, `guide`, `name`; options by their place alone. Told by shape, a stranger's list that ends in `{ "readAs": "host" }` raises what all of it reads. `update`'s `readAs` only narrows, for one scene.
- No look at a file's first bytes: a name that says no format is an issue that asks for `format`.
- In the first set: `background`, `angle`, `words`, `toMVS`. Not yet: `view.add`, `on` as a part, `look`, rows, `from`, `highlight`, `sequence`, `without`; `superpose` and `definePart` throw with what does it today; a MolViewSpec document among parts throws, alone it is a scene of the same `mount`.
- `focus` is `focus.set`, a node only in `toMVS`. Two alike without a `ref` end the update as an issue.

```js
mount('app', structure('1cbs', show('cartoon', 'polymer'), show('sticks', 'ligand'), color('red', 'resi 45-60')), background('white'));
```

**Parts are values. A list of parts is a part. A function of what was loaded is a part.** That is all of it: no `compose`, no builder.

```ts
type Part = PartNode | readonly Part[] | ((s: StructureInfo) => Part) | null | undefined | false; // `ligand && focus(ligand)`

function mount(element: HTMLElement | string, ...parts: (Part | MountOptions)[]): View;    // `createMount`'s, Decision 3
function attach(plugin: StructPlugin, ...parts: Part[]): View;                             // the same parts on any plugin, the full viewer's too (later)
interface MountOptions { origin?: 'host' | 'url'; guide?: boolean; name?: string }         // last, a plain object no spec knows as its own

interface View {
  readonly ready: Promise<ViewResult>;             // never rejects
  update(...parts: Part[]): Promise<ViewResult>;   // the whole picture again
  add(...parts: Part[]): () => void;               // over the page's parts, kept through updates, until the returned function is called
  on(event: 'click' | 'hover', handler: (e: PickEvent) => void): () => void; // for a document too
  describe(): Promise<string>;                     // the guide module's, fetched when called
  readonly plugin: Promise<StructPlugin | undefined>; dispose(): Promise<void>;
}
interface ViewResult { ok: boolean; issues: readonly { code: string; message: string; where?: string }[] } // where: 'structure 1cbs › color 2'
```

One order for every part, **what, then where**; a `Where` left out is everything the part stands for.

```ts
structure(source: string | StructureSource, ...inside: Part[])
show(type: RepresentationType, where?: Where, options?)      // color, opacity, and MolViewSpec's of the type
color(what: string | { theme } | { rows, field_name?, palette? }, where?: Where)
label(what: string | { each: 'residue' }, where: Where)
distance(from: Where, to: Where, options?)                   // one atom each; color
focus(where: Where)      highlight(where: Where)      background(color: string)   // highlight: lit as by the pointer
on(event: 'click' | 'hover', handler: (e: PickEvent) => void)
superpose(onto?: string)      look(preset: string)      sequence(source?: string | { letters, label?, features? }, ...inside: (Part | { in?: HTMLElement })[])
from(address: string, then: (rows) => Part)                  // data that arrives late
mvs(scene: MVSData | Root | { url })                         // stage 1's, a part too; toMVS(view) writes one

type Where = string | Place | readonly Place[] | { around: Where; radius: number };   // 'ligand', 'chain A and resi 45-60', 'ligand and chain A'
interface Place { chain?: string; residue?: number; residues?: { from: number; to: number } | string | readonly (number | { from: number; to: number } | string)[]; insertion?: string; name?: string; atom?: string; copy?: string; structure?: string } // the authors' numbers
//   … or MolViewSpec's own names (`ComponentExpression`), either numbering; never mixed with these
interface StructureInfo { ref: string; label: string; chains: readonly Place[]; ligands: readonly Place[]; copies: readonly string[]; models: number }
interface StructureSource { entry?; source?; url?; data?: string | Uint8Array; encoding?: 'base64'; format?; ref?; type?: 'assembly' | 'model'; assembly_id? }
```

**What `structure('…')` reads**, by the text alone:

| Text | Is | Then |
|---|---|---|
| `1cbs`, `pdb_00001cbs` | a PDB entry, both forms; `pdb_0000…` is read by its last four, which every server has | the biological assembly (the author, 2026-12-24), its first; `type: 'model'` for the file as it is |
| `PDBDEV_00000012` | a PDB-IHM entry | the model. An integrative entry with a PDB id (`8zzc`) is not at PDBe: the issue says `{ entry: '8zzc', source: 'pdb-ihm' }` |
| `AF-P04637-F1`, with an isoform, a `-v4` or the file's `-model_v4`; `AF-0000000066074510` | an AlphaFold DB entry, its newest version | the model: such a file has no assembly |
| an address, or a path with a `/` or a known ending (`./my.cif`, `https://…/x.pdb.gz`) | a file | its assembly if it has one, else the model |
| `P04637` | none of them: a protein, not a structure | an issue: "a UniProt accession: write `structure('AF-P04637-F1')`" |
| anything else | – | an issue with these forms |

**A file's format** is `format` if given (`structure({ url, format: 'pdb' })`), else the ending (`.gz` looked through), else the first bytes, as the plugin finds it
for every load (`FormatRegistry.detect`); none of them: an issue that lists the formats. A MolViewSpec `parse` node must name its format, so an address that does not
say it is read first, through the same shared read, and the node is written after. A server that refuses other sites (CORS) is an issue that says so.
Other databases by name: `{ entry: 'Q9Y2I8', source: 'swissmodel' }`.

**The first parts**: `structure`, `show`, `color`, `label`, `distance`, `focus`, lists, functions. *Next*: `background`, `on`, `mvs(…)`, `view.add`, `toMVS`, `look`, themes and rows, `from`, `highlight`, `superpose`, `sequence`, `without`. *After*: `attach`, `definePart`, maps.

**A distance is in the base set.** Both small lessons designed so far need it, and a distance is the first thing said about two atoms. Cost: a name; MolViewSpec has the node (`distance_measurement`). One atom each: a residue would be measured from its middle, a number nobody means, so more than one atom is an issue that lists them; the parts count, since the node measures from the middle in silence.

**Words for a place.** MolViewSpec's nine words (`ligand`, `polymer`, …) and PyMOL's, alone or together: a text goes through the plugin's target reader, which knows both inside a query (`packages/struct/plugin/_spec/commands.md` › Targets), not to the PyMOL compiler, which throws at `ligand` (run). A place that selects nothing loads without a word (run): "no such place" is the parts' to say.

**Copies.** In an assembly made by symmetry a place is in every copy. *Recommended*: `show` and `color` mean every copy; `label`, `distance` and `focus` the first, both ends of a distance in the same one; `copy` (MolViewSpec's `instance_id`) names another. A click fills `copy` where there is more than one, so what was clicked comes back as that one. Why: a style that colors half a homodimer looks like a mistake, and so does a label twice, or between the copies, where the `label` node puts it today.

### What a part acts on

- **A structure owns what is inside it.** `show`, `color`, `label`, `distance`, `focus` inside act on that one; beside, on every structure. A function likewise: inside, called with that structure; beside, with each. `superpose()` beside puts each onto the first.
- **Beside adds.** A structure with no `show` or `look` *inside* has Mol\*'s look (an AlphaFold entry's is by confidence, with `model-archive`'s theme, which `molstar` composes); one inside turns it off, `look('none')` too. One beside never does. So `[theirs, show('surface', 'ligand')]` is theirs and a surface.
- **Later over earlier**: colors, those beside a structure after those inside, `view.add`'s after the page's. Of `focus`, `background`, `look` and `superpose` the last one counts. Nothing else depends on order. `background` and `on` are the page's wherever they stand.
- **A missing place is not everything.** An argument that is there and `undefined` (`s.ligands[0]` of an entry without one) shows nothing and is an issue, "no such place". Everything is the argument left out, or `'all'`. The types cannot catch it: an index into an array is typed as there.

### Combining

- **The list is a monoid**: `[]` and `null` are empty, grouping never matters, at an update neither; order does. **`bind(part, then)` is a monad**, with "the same picture once settled" for equality and pure functions only; it takes any part, and all three laws hold (run: 15,000 trees each). It is for a part that depends on another's result; functions and `from` cover the rest, so it is a paragraph in `library/parts.md`. **Taking away**: `without(label, lesson('1cbs', words))` drops what one maker made in all below, functions included. It names a maker, so nodes stay private. Not run.

### Updating

1. **Lay out.** For each structure one list: its own parts, then those beside, then `view.add`'s; what a function returned stands where the function stood. Again whenever something arrives.
2. **What describes is written whole**: a structure's source and place, `show`, `color`, `label`, `distance`, `background` and `superpose` (a `transform`, worked out before the tree) become one MolViewSpec tree, each node with a **key** from its part's place in its scope and its value. Equal to the last tree: nothing. Else it is loaded: what keeps its key keeps its cells. Needs K1 and K2 (Decision 3).
3. **What acts** (`focus`, `highlight`, `on`, `sequence`) is compared by itself, a `focus` with the last one of last time, and runs as commands.
4. **A part that names another structure** (`superpose`, a `Place` with `structure`) depends on it, and runs again when that one is new, changed or gone. One that never comes is an issue once everything has settled.

- **Compared by value**: data is walked and copied, so an object changed in place and a framework's proxy are seen; bytes by identity. A function is called again and what it returns compared; a handler is replaced in silence. Closures written inline at each render cost no command. A `structure` is known by its `ref`, else its source; two alike without a `ref` throw.
- **New structures first: the last tree with them added, then the whole one**, so the picture is never empty and a new source is read before the old goes. A first mount starts with the structures alone. Places are found between the two; a part that fails is left out, its neighbours stay. Of three updates in a row the last wins; the overtaken one loses its loads, never a write half done, and resolves with `view.superseded`.
- A failed load is a result and is kept: an equal update does not ask again, Retry does. The camera moves for a new source and a changed `focus`, else never.

**Undo, sessions, a person's hands** (the history holds 10 steps, `config.ts:136`): updates with nothing of the person's between are one step, so a slider is one. After an undo or an opened session the next update writes only what the page says differently from what it had said there ([page-document.md](page-document.md)). A document owns what it made and nothing else: a focus, a measurement, what a command or a person added stays while its structure does.

### In the app around it

- **The app's layout**: `mount` fills the element it is given and touches nothing else in it. `sequence({ in: element })` puts the letters where the app has room. No panel, no toolbar, no "Load structure".
- **The click is the app's.** `on('click')` gets plain data, and Mol\*'s own act on a click goes; without it a click focuses. For a document: `view.on('click', …)`. The double click focuses either way. `attach` changes neither.
- **`PickEvent`** is `{ at: Place, component: ComponentExpression, label, surface: 'picture' | 'sequence', modifiers }`; `at` is `{ chain: 'A', residue: 273, name: 'ARG', atom: 'NH1', structure: '1cbs' }`, `component` the same in MolViewSpec's names. `at` goes into a table row, and back into `focus(e.at)`. An ion and a letter of DNA come out the same way. A click on nothing, and a hover's end, is an event with `at` undefined, never `null` (ruled after the review of `mount`): `({ at }) =>` is what everyone writes. `on('hover')` is not told of the page's own `highlight`.
- **The app's look**: no background is the element's own; distance lines take a color, by default one that reads on it. *Not in*: where a residue is on the screen, for an app's own words beside it; letters longer than the structure's (UniProt's). Both are wanted by the first lesson: next after the release.
- **For everyone**: the picture takes focus and has a name (`name`, else the structure's label), turns by the arrow keys, and follows the system's reduced motion. The bare canvas has none of these today (read).

### Errors and the page

- **A wrong shape throws at once**: no such element, a thing that is no part, an unknown type or option. **A wrong value never throws or rejects**: an id, a selection, a color, a load, and all that a function returned. It is in `ready` or the update's result, and what stops a picture also in the element: a sentence and Retry. Why: a throw in an effect takes React's tree down, and values are what visitors type.
- 300 ms, then one quiet line with `role="status"`. An element of height 0 gets 320 px, taken back on `dispose`. Texts are text, never HTML. A share link holds what a flavor takes (`?entry=1cbs`), not parts; values from an address go in with `{ origin: 'url' }`, which gives loads a link's rights (`security.md` › Origins).
- `element.molstar` is `{ version, describe, app }`, gone after `dispose`: `describe()` prints the parts and what each became.

### What an agent writes first

The review asked two fresh agents, given the names and one line of parts: both took up parts at once, and 1 request of 8 was right as drafted. Now, by reading, six of eight; to be measured.

| Written | Now |
|---|---|
| `mount('app', a, b)`; `'#app'`; `show('sticks', …)`; `label('Holds it', { chain: 'A', residue: 111 })`; `{ residues: { from: 45, to: 60 } }`; `superpose()` beside | right; `sticks` is a second word for `ball_and_stick`, as in the menu (`features/representation/index.ts:75`) |
| `sequence('1cbs')` | right: a text with a digit is an entry, never letters. In the view: its sequence, linked. Not in it: its sequence alone |
| `label('ligand')`; `label({ … }, 'text')`; `superpose(a, b)`; `{ resi: 45 }`; `color((r) => …)`; `view.focus(…)` | throws, with the line: "where? `label('Ligand', 'ligand')`"; "the text first"; "`superpose()` after them"; "`residue: 45`"; "`color({ rows })`"; "`view.add(focus(…))`" |
| `view.update(focus(at))` | done as written, an issue: "this update has no structure, the last had one. To add to it: `view.add(focus(at))`" |
| `mount('app', { structure: '1cbs' })` | throws: "not a part. Write: `mount('app', structure('1cbs'))`" |
| `structure('1cbs').cartoon()` | the browser's "not a function", nothing of ours |

**The honest cost**: asked with no names at all, neither agent guessed parts; one wrote an object of fields. One line teaches the shape, so what is met first (the README, npm's description, the first type's comment, each thrown message) is a line with parts, never prose about them.

## The requests, and people's "simple"

```js
mount('app', structure('AF-P04637-F1', color({ rows: scores })));                    // own scores on a model
mount('app', structure('1cbs'), structure('1cbr', superpose(), color('orange')));    // two, one on the other
mount('app', structure('1cbs', from('/scores.json', (rows) => color({ rows }))));    // values that arrive late
mount('app', sequence('MPNFSGNWKIIRSENFEELLK', color({ rows })));                    // letters alone: no structure code
const view = mount('picture', structure('1tup', on('click', (e) => {
  card.show(e.at.name, e.at.residue);              // the app's own card, beside the picture
  look?.(); look = view.add(focus(e.at), distance({ ...e.at, atom: 'CA' }, { chain: 'E', residue: 9, atom: 'P' }));
})));
// A teacher
const lesson = (entry, words) =>
  structure(entry, show('cartoon', 'polymer'), show('sticks', 'ligand'), words.map(([text, where]) => label(text, where)), background('white'));
// A lab's paper style: a constant, given inside any structure
const paper = [show('cartoon', 'polymer'), show('sticks', 'ligand'), color('#8aa1b4', 'polymer'), background('white')];
// Drug design: the first ligand's site, from what was loaded
const site = (radius) => ({ ligands: [ligand] }) => ligand && [
  show('cartoon', 'polymer', { opacity: 0.4 }), show('sticks', { around: ligand, radius }),
  label({ each: 'residue' }, { around: ligand, radius }), focus(ligand),
];
const reader = (open) => (open ? structure('1cbs', paper, sequence()) : sequence('1cbs')); // the sequence first
const Variant = ({ entry, position, onPick }) => // a wrapper with its own component (Decision 2)
  <Molecule parts={[structure(entry, paper, color('crimson', { residue: position })), on('click', (e) => onPick(e.at))]} />;
// Someone else's, from the teacher's, with only its import
const evening = (entry, words) => [without(label, lesson(entry, words)), background('black'), color('gold', 'ligand'), (s) => focus(s.ligands[0])];
mount('app', scene);                                                                  // a MolViewSpec document as it is
mount('app', mvs(scene), color('gold', 'ligand'), on('click', (e) => onPick(e.at)));
```

## Decision 2: React and others: no component

```tsx
function Molecule({ parts }: { parts: Part }) {
  const element = useRef<HTMLDivElement>(null);
  const view = useRef<View>(undefined);
  useEffect(() => { const v = (view.current = mount(element.current!)); return () => void v.dispose(); }, []);
  useEffect(() => void view.current?.update(parts)); // each render: equal parts cost a comparison
  return <div ref={element} style={{ height: 400 }} />;
}
```

`mount(element)` makes nothing; the plugin is made a microtask after the first part, so StrictMode makes one. On a server importing is safe. Vue, Svelte, Angular: mount, `update` on change, `dispose`.

## Decision 3: MolViewSpec first class (stage 1), the parts on top of it, and a further spec

**As built (SPECS), where it differs from the text below and Decisions 1 and 2; the specs say the rest** (viewer › Hosts › A scene in a page; plugin › Loading › A scene in a page, Targets › Places):

- `mount(element, scene, options?)`: one scene, options last; `update(scene)`. No `view.add` and no list until there are parts. `show(values)` keeps the list, `SceneSpec.example` says what to write, `Scene` has no `dispose` and no `signal` (the last wins by the document's own queue).
- **Reads**: a document reads as a file, in a mount too: the page's own folder and public `https:`. `readAs: 'host'` is the page's explicit word; the refusal's issue names it. `origin` says only who asked for the scene's address. So `/data/my.cif` and `http:` need `readAs`, `./my.cif` does not.
- **A story** is an issue of `ready` with the way to show it, not a scene.
- An issue is `{ code, message, hint? }`: no `where` yet, the message names the part.
- `at.structure` is the entry (`1CBS`) or a node; `copy` as drafted. A residue alone has no insertion code.
- A second `mount` in one element throws. No height: 320 px.
- Not built: `molstar`'s entry and `build/view`, `attach`, `mount`'s own reduced motion and keys on the canvas, `start/in-a-page.md` (the text is in `viewers/embedding-struct`, with the example's source). For parts: the default look's table, K3.

### What the parts add over MolViewSpec's builder, with good docs

```js
const mvs = createMVSBuilder();                                                       // the builder, from the same `molstar`
const s = mvs.download({ url: 'https://files.rcsb.org/download/1cbs.bcif' }).parse({ format: 'bcif' }).assemblyStructure();
s.component({ selector: 'polymer' }).representation({ type: 'cartoon' }).color({ color: '#8aa1b4' });
s.component({ selector: 'ligand' }).representation({ type: 'ball_and_stick' });
const view = mount('app', mvs);                                                       // or its JSON, or 'scene.mvsj', or mvs({ url })
view.on('click', (e) => card.show(e.at.name, e.at.residue));                          // view.update(next) writes the next document
```

| | MolViewSpec | The parts add |
|---|---|---|
| saying a scene | all of it: JSON, checked by a schema, Python, stories, animation, volumes, shapes | shorter: three nodes for a structure are one; PyMOL's text for a place |
| a look for any structure | a function of the builder does it: `paper(s)` | the same as a value; lists that add, `without` |
| updating | the document again | the page's function at each render; one thing more: `view.add` |
| what depends on what was loaded; a focus, a light on demand | –; `view.plugin`, then commands, which last (K2) | a function of the structure; `focus`, `highlight` |
| a sequence; one structure on another; a label a residue | –; a matrix worked out elsewhere; a node each | `sequence`, `superpose` |
| known to an agent beforehand | likely, not measured | no: neither of two agents guessed parts |

**The honest answer**: what *describes* becomes MolViewSpec; what Mol\* adds goes into `custom`, and `toMVS` names it. `structure`, `show`, a plain `color` and `distance` are its nodes written shorter. Mol\*'s look and themes are nodes with `custom`; a `label` is a text among its `primitives`, or several. A second meaning for any of these would be decided twice. New, and about a page, are lists, functions of what was loaded, `view.add`, the sequence. If the probe finds the builder as good, the parts are not built, and "one's own simple" is a function of the builder.

### How they meet

- **One tree.** `structure` makes download, parse and structure; each `show` a component of its own with a representation; the colors go in order under every representation of the structure. A `show` without a color gets the theme by element: a bare representation is white (`packages/struct/mvs/runtime/src/load-helpers.ts:763`). `mvs(scene)` puts its nodes in beside. A story of several scenes stands alone.
- **Mol\*'s look is written by name**: once the structure is there, representations with `molstar_color_theme_name`, never `molstar_use_default_coloring`, which a second color turns off (run). A table to make. A theme keeps its rank among colors (run); one that needs data (secondary structure, confidence) gets none under another today: K3.
- **`toMVS(view)`** gives `{ data, lost }`, once ready. *Kept*: all that describes, a function as what it gave, rows as a `data:` address, a superposition as its matrix. *For Mol\* only*: themes and its look, by `custom`. *For readers that know MolQL*: places written as text. *Lost*, each named: clicks, `highlight`, `sequence`, a focus by a click, the page's own background, a file given as bytes (it needs an MVSX).

### What a further spec supplies

```ts
interface SceneSpec<T> {                      // in @molstar/struct-plugin; MolViewSpec's is some forty lines over `data.load-mvs`
  readonly id: string;                        // 'mvs', 'parts', 'chimerax'
  is(value: unknown): value is T;             // its own values, told apart without its code
  open(host: SceneHost): Scene<T>;
}
interface SceneHost { plugin(needs?: Pick<StructPluginSpec, 'features' | 'extensions'>): Promise<StructPlugin>; readonly element?: HTMLElement; readonly origin: 'host' | 'url' }
interface Scene<T> { show(values: readonly T[], when: { signal: AbortSignal; again: boolean }): Promise<readonly ViewIssue[]>; dispose(): Promise<void> }
const mount = createMount([MolViewSpec, Parts], { extensions: [ModelArchive] }); // @molstar/struct-viewer: the element, its height, the queue, Retry, React's double mount
```

- **Every spec says a whole scene.** `values` is the whole list in order, `view.add`'s last; `again` is true when the scene is no longer what `show` left (an undo, an opened session), so nothing of it may be taken as there. A `show` takes away only what the last one made. All values of a call belong to one spec, else it throws with the line ("write `mvs(scene)` among parts"). A spec is asked before a plain object is taken for the options, and tells its own by shape, without its code.
- **Someone's own JSON needs none of it**: a function to parts or to a MolViewSpec tree, `mount('app', fromMine(json))`. The contract is for what is neither.
- **Scripts fit, commands do not, and are no spec.** `mount('app', chimerax('open 1cbs; color /A red'))`: a script on an empty scene says what there is (LANGUAGES, Decision 5: added lines run alone, any other change runs all again). A command given to a scene changes it and answers, so it is the extension's own function, `run(view, script)`, over `view.plugin`: `{ ok, issues, outputs }`. With K2 what it made on a page of a document or of parts stays, while its structure does. The contract stays internal until a second *document* format wants it.

### The work in the plugin

K0 to K4 are built: [page-document.md](page-document.md), and the specs. Left: `attach`, the same parts in the full viewer.

## Decision 4: the guide, a development module that is asked for

**As built (SPECS)**: the one line is the first problem itself with its hint, then how to see more (`Said once. Every problem as it comes: mount(element, scene, { guide: true })`). `guide: true` prints each problem, once each, from the start's code: there is no module yet, and nothing stands in for it. `describe()` is a chunk of its own. The line names no README, no `sessionStorage` switch and no "guide on" line until GUIDE.

**Off by default. One line, once a page, at the first problem** (ruled):

`[molstar] 1 problem. To see it and the fix: mount(…, { guide: true }). More: node_modules/molstar/README.md`

- For issues only: a thrown message is enough by itself and the browser prints it. None from a view with `origin: 'url'`, where a wrong id is a visitor's typing. `guide: false` leaves it out. In Node nothing is printed. The build puts in the address: the package that was installed, or the README on the CDN at this version. Once, by a mark on `globalThis` (`Symbol.for('molstar.guide-said')`): for all views, two copies of the script, hot reload, StrictMode. A reload starts again.

**On**, by `{ guide: true }`, or `sessionStorage.molstar = 'guide'` and a reload where the code cannot be changed:

```text
[molstar] guide on, 6.0.0. Take { guide: true } out before you publish. How to: node_modules/molstar/skills/molstar-start/SKILL.md
[molstar] color("red", "resn RET"): no atom of 1CBS. Its ligand is REA. Write: color("red", "resn REA")
[molstar] color("red", "ligand"): not seen, the later color("blue") covers it. Write it after.
[molstar] structure 1cbs › show("cartoon", "polymer"): 137 residues; 34 ms. Could take: color, opacity, tubular_helices
[molstar] parts: structure show color label distance focus highlight background on superpose look sequence from without mvs
```

- Plain strings, corrections first, each once a place. **Never printed**: a file's text, rows' values, the text of labels and letters, a full address (`redactText`, `packages/struct/plugin/src/security/text.ts:83`). A name from a file and the text of a function's error: quoted, cut, on one line. No address turns it on: a visitor's link must not fill a console that a site collects.
- **What stays in the start**: the checks that throw with their messages, codes, the line, the switch; 2–3 kB, estimated, not checked. **The module** has the rest, `describe()`'s code too: 30–50 kB, estimated. An issue is made once, `{ code, message, where }`, in the shape of the plugin's catalog (`reporting/codes.ts`); the module adds the line to write, by code. It holds no state, so a second copy does no harm.
- **How it comes**: from the CDN's module and from npm, an `import()` in our code behind the option, so a finished page never asks (a bundler writes a file nobody fetches: assumed for Vite, webpack, Next until the test); for the plain script, `molstar-guide.js` by a script tag from its own address, exact version, its `nonce`. For one's own plugin or viewer: `const { guide } = await import('@molstar/struct-plugin/guide'); guide(plugin)`, also in `struct-viewer` and `seq-viewer`.
- Not by `NODE_ENV` or an export condition: a page without a tool has neither, and a finished page that misbehaves could not be asked. Forgotten, the option costs each visitor the fetch and a talkative console with nothing private in it. Not to be had (a policy, offline, a file missing): one line with the file's name; the view goes on. Another version: "guide 6.1.0, page 6.0.3: names may differ".
- **Texts on npm**: `skills/<name>/SKILL.md` in `@molstar/parts-extension` (stage 2), `mvs-builder` (`molstar-start`: a scene in a page; `molstar-select`), `struct-plugin`, `struct-viewer`, `seq-viewer`, each about its package; `molstar` has copies of the two it starts with. No agent looks into `node_modules` by itself: the README's first screen, the first type's comment, the one line and the guide's first line lead there.
- **What prints today**, whatever the guide (read): a failed load, `console.error` (`packages/struct/viewer/src/canvas.ts:95`): kept. An element of no height (`canvas-words.ts:38`). `<struct-viewer>`'s failed creation (`element.ts:241`). `@molstar/ui`, some eighteen warnings to its developers. Graphics: what the backend turns off, once (`supported-props.ts:104`). Core, engine, model and readers: some ninety lines, not each read.

## Decision 5: `molstar`'s entry and files

**Built**: `distributions/molstar/_spec/README.md` is the truth (the entry, the global, the files, the form of the module and why, the stubs of `lib/`). Left: `build/view/molstar-seq.js` (a sequence alone, 583 kB) and `mountSequence` are built too (seq-viewer's and struct-viewer's specs). **Not in the first version**: the guide as a script, `molstar-seq.global.js`, `CommandLanguage` in `extensions`. Panels are not in the plain script: alone they cost 338 kB, over the 150 ruled.

### What a page writes

```html
<!-- 1. a structure, by parts: the module, exact version -->
<div id="app" style="height: 400px"></div>
<script type="module">
  import { mount, structure, show, color } from 'https://cdn.jsdelivr.net/npm/molstar@6.0.0/build/view/molstar-view.js';
  mount('app', structure('1cbs', show('cartoon', 'polymer'), show('sticks', 'ligand'), color('gold', 'ligand')));
</script>

<!-- 2. the same from the plain script: from a disk, a notebook, a zip -->
<script src="https://cdn.jsdelivr.net/npm/molstar@6.0.0/build/view/molstar-view.global.js"></script>
<script>
  const { mount, structure } = molstar;
  mount('app', structure('1cbs'));
</script>
```

```js
// 3. a scene said another way: a MolViewSpec document, or a script
mount('app', await (await fetch('./scene.mvsj')).json());
mount('app', pymol('fetch 1cbs; hide everything; show cartoon; color red, resn REA'));

// 4. a sequence: alone, or a structure's, linked
mountSequence('letters', 'MPNFSGNWKIIRSENFEELLK');   // from build/view/molstar-seq.js: no structure code
mountSequence('letters', mount('app', structure('1cbs')));   // hover, selection and focus are one
```

**`mountSequence(element, what)`** is new and small. `what` is letters, a Seq\* spec, or a view. Of a view it is `mountSequenceBand` (built) on the view's plugin, which needs the feature `Sequence` composed: without it the band never shows (read; not run). Otherwise it is `createSeqViewer`, fetched then. `molstar-seq.js` has the same function without the view, so a page of letters loads no structure code.

- It answers `{ ready, update, dispose }` as `mount` does. Of a view, `update` is refused (the view is what changes), and the view's `dispose` ends the band.
- A text with a digit is refused, naming both ways: `mountSequence(el, mount(…, structure('1cbs')))` for an entry's, letters alone for one's own. No sequence has a digit, every entry's id has.
- A part `sequence()` inside a scene stays for later: where the letters stand is the app's layout.

### One global

Built (the spec). Where two scripts have a fuller and a smaller of one name (`mountSequence`), the fuller wins.

### Pages of 5.x

`build/viewer/*` and `build/mvs-stories/*` stay the classic viewer's, whole files at the same paths. **Run, no network, the published pages' own text against 5.14.0's files and ours (2026-12-25)**: mol-view-spec's viewer page and stories page (the Python and TypeScript templates) and `PluginExtensions.mvs.loadMVS` draw the same in both, without an error. The globals, walked two names deep with `Viewer`'s methods: of 5.14.0's 172 names one is gone, `ExtensionMap['mp4-export']`; of `mvsStories`' 16 none.

| Break | What happens now | Do |
|---|---|---|
| `preferWebgl1`, `PluginConfig.General.PreferWebGl1` | ignored in silence, the viewer opens (run; `apps/viewer/src/plugin-spec.ts:96`) | read as `graphicsBackend: 'webgl1'` |
| the extension `mp4-export`, now `video-export`; any unknown id | **no viewer**: "Cannot read properties of undefined (reading 'transformer')" (run; `plugin-spec.ts:65`) | the old id read as the new, in `ExtensionMap` too; an unknown one skipped, with a warning |
| WebGPU as `auto` | where it is on, `canvas3d.webgl` is gone (run) and a pick may answer `'pending'` | ruled: WebGPU where supported. `canvas3d.webgl` is gone with every backend, `'webgl2'` too: a page reads `canvas3d.graphics`; the migration page has the line |
| `examples/mvs/*.mvsj` moved to `data/examples/mvs/` | 404 at the old GitHub addresses, in 23 public files, mol-view-spec's docs among them | back at `examples/mvs/`, copies from the repository's history (ruled): 7 files, 186 kB. Nothing else 5.x had under `examples/` is named by an address in this repository's docs and templates or in the two projects (searched) |
| **npm**: `lib/…`, the command-line `bin`s | not found; `mol-view-stories`' own code imports `lib/`, its pages do not | no shim: `^5` is safe, the README's table |

**How it is checked, with no network**: a smoke mode `pages`. A browser opens each page as its project publishes it, byte for byte; the test answers `cdn.jsdelivr.net/npm/molstar@<any>/…` from the packed tarball and structure addresses from `data/examples`; any other request fails it. The pages (the landing page, a React app, is not among them): mol-view-spec's docs' three, the Python widget's two templates; mol-view-stories' embedded and self-hosted template; one each for `preferWebgl1`, `mp4-export`, an unknown id, and every loading call. The projects' texts are copied to `smoke/pages/` with their commit and licence. **The options of `Viewer.create`** are compared with 5.14.0's list too, and one that is ignored says so. Asked of each page: no page or console error, a drawn representation, the canvas not blank. Beside them the list of 5.14.0's 184 names, recorded, none missing. A software GPU has no WebGPU: `auto` with a device is run by hand on a Mac before a release.

### Loading from elsewhere

- **Which version to write**: exact, for both. The module must be: a range is served file by file from caches of different age, and an old entry asks for a chunk that is gone. With `integrity` also `crossorigin="anonymous"`.
- **From disk** (`file://`, assumed until the smoke run): the script works, and an inline module that imports the CDN's address; a module file beside the page does not, nor a structure file: the error names `data`.
- **Content policy**: `script-src` and `connect-src` the CDN, `connect-src` the databases; no `unsafe-eval`; `style-src`: assumed free.

## Defaults

A click focuses unless the page takes it; hover lights and names; empty space resets the camera; WebGPU where it does what WebGL2 does, else WebGL2. Own files stay in the page, an id asks its public server.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| a structure's text | an entry's id, its first assembly | an address there would send a wrong id to the page's server | `{ url }` |
| a palette | continuous, `Viridis`, the values' range | readable with a color vision deficiency | MolViewSpec's three |
| `origin` | `'host'` | the page wrote it | `'url'` |

## Rejected alternatives

- **One object and a merge function.** Best to guess, and data. But merging is a table of rules a field, "any structure" has no place in it, nor what depends on a result, and an outsider's field is second class.
- **A chained builder.** Reads well. But a chain is a run, not a value: an update has to undo by hand, an outsider adds methods to our class, an unused method is never left out of a bundle.
- **`@molstar/view`, a library of its own under `packages/`**: the parts would be Mol\*'s own way and MolViewSpec a guest.

## Consequences

About twenty names are held for 6.x; ten are enough for a first page. ASK-TASKS and LANGUAGES write `mount` and parts in place of `createView`. The plain object is `{ chain, residue, name, atom }`; PyMOL's words stay in text.

## Tensions

- `residues`: a list is those residues (`[45, 60, 72]`), a range `{ from: 45, to: 60 }` or a text (`'A:45-60'`), both allowed in a list. Ruled after the parts' code review: `[45, 60]` as from and to gave sixteen residues in silence to who meant two.
- `on('click')` takes Mol\*'s own zoom away, a surprise to who only wanted to log. The other way each app must first silence it, as the lesson had to.
- A page's document leaves alone what it did not make, so the picture is no longer only what the document says. A change of one color writes the whole tree: 5 to 11 ms without drawing (run); drawing a large structure is not measured.

## Lanes

| Lane | What | Size | After |
|---|---|---|---|
| **CDN-1** | the two aliases, unknown ids; smoke `pages`, the recorded names | normal | now, by itself |
| **SEQ-MOUNT** | `mountSequence`, alone and of a view | normal | CALL-1 |
| **CALL-1** | the README's first screen (one whole page that works, an exact version, no css file, where 5.x's `Viewer` is), the entry, `package.json`, the two builds, the global in either order, budgets, `import 'molstar'` bundled | normal | now with parts and MolViewSpec; the scripts' and the sequence's lines as their lanes end |
| **GUIDE** | the module of Decision 4, its file for the script | normal | CALL-1's build for the file; the module by itself |
| **CDN-2** | `start/migrating-from-v5.md`, the four cases above as an example | small | CALL-1 |

## Tests

- **Laws and updates**, on the tree, then on the real plugin, headless: a mount of b is a mount of a and an update to b, over random trees *and close ones* (one part kept, moved, added, dropped: wholly random pairs hid most faults); results late, in any order; the same tree with new closures runs no command. The review's cases by name (two colors swapped; red, blue, red; a `superpose` whose structure changes, goes, comes late; two labels alike, one removed; a failing part between two good ones).
- **A document in a page**: a part in front, in the middle, a structure in front, two swapped, one taken away: the others keep their cells, files and selection; a focus, a command's measurement and an app's component are there after an update; no moment without representations; background, outline, spin untouched; a bad node among good ones; a hundred updates are one step; sessions with old refs open; the stories' golden files unchanged. `toMVS` and `mvs` of it draw the same picture.
- **The page**: an ion, a ligand, a letter of DNA and an atom of a second copy out by a click and in again; focus and name; StrictMode, Vue, Svelte; dispose at each wait; HTML stays text.
- **Words**: every row of "What an agent writes first", its suggested line run; each correction of the guide run, with none left after. Guide off: requests and flavors print nothing, a hundred updates with a mistake print the line once. Planted secrets in no line. The guide not fetched and not in the start: the CDN's two, and builds by Vite, webpack, Next.
- **Smoke**: `pages` (5.x's, above); the four cases of Decision 5 from the packed tarball; both scripts in both orders; another origin, disk, a policy; `import 'molstar'` bundled by esbuild and Vite, one plugin in the result. Budgets on each file's start and on its number of requests.

## Risks

- **The module's start is many files.** 233 for the first structure, 144 of them under 2 kB, up to 16 imports deep (measured, esbuild's splitting). On a slow line each depth is a round trip. CALL-1 begins here: small chunks merged (by a bundler that can, or a second pass), `modulepreload` lines in the example; the aim is under twenty files, with a bound. If it cannot be had, the module is one file and what is lazy a few.
- **`@latest` pages turn to 6 on release day**, and with them to WebGPU and to larger files: the viewer 2,027 kB (5.14.0: 1,504), the stories 1,733 (1,115). `next` first, for weeks: the release branch's.
- **Two copies**: the CDN's module beside npm's `@molstar/*` are two plugins; a part of one is refused by the other's `mount` only if its number differs. The guide says so when it sees two.
- **The plain script grows with each language and tool**; its budget is the brake.
- A function that makes something new at each call loads at each render: an issue after the third.

## Questions for the author

None open. Answered (2026-12-25): the example files go back with CDN-1; one plain script with everything; asking MolViewSpec's and Mol\* Stories' authors to write a version is the release branch's.

## In the specs

| Decision | Where |
|---|---|
| K0 to K4, `SceneSpec` | `packages/struct/mvs/runtime/_spec/load.md` §2; `packages/struct/plugin/_spec/`: `loading.md` › MolViewSpec, `commands.md` › Targets, `events-and-canvas.md`, `scene.md` |
| `createMount`; parts, the tree, updating, the guide | `packages/struct/viewer/_spec/README.md` › Hosts; `packages/extensions/parts/_spec/README.md` (new); the printing in `@molstar/ui`'s spec |
| the files, the global, versions | `design-only: the distribution has no spec`; the rules go into `distributions/molstar/README.md` |
| lanes, questions | `design-only: the work's` |
