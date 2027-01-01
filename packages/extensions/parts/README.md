# @molstar/parts-extension

Say a molecular picture in a page as small parts that combine: a structure, how it is shown, colors, labels, distances.

```js
import { color, focus, label, mount, show, structure } from '@molstar/parts-extension';

const view = mount(
  'app', // an element or its id
  structure('1cbs', show('cartoon', 'polymer'), show('sticks', 'ligand'), color('red', 'resi 45-60'), focus('ligand')),
);
```

Parts are plain values. A list of parts is a part, a function of what was loaded is a part, and `null` or `false` is
none, so your own "simple" is a function:

```js
const site = (radius) => ({ ligands: [ligand] }) =>
  ligand && [show('cartoon', 'polymer'), show('sticks', { around: ligand, radius }), focus(ligand)];

await view.update([structure('1cbs', site(4))]); // the whole picture again: only what differs is drawn
```

## You need this, use that

| You need                                         | Use                                                                                                                                                   |
| ------------------------------------------------ | ----------------------------------------------------------------------------------------------------------------------------------------------------- |
| an entry of the PDB, of AlphaFold DB, a file     | `structure('1cbs')`, `structure('AF-P04637-F1')`, `structure('./my.cif')`                                                                             |
| a file whose name does not say its format        | `structure({ url, format: 'pdb' })`; your own text, bytes or a visitor's file: `structure({ data, format })`                                          |
| the file as it is, not the assembly              | `structure({ entry: '1cbs', type: 'model' })`; another assembly: `structure({ entry: '1cbs', assembly_id: 1 })`                                       |
| one structure twice                              | `structure({ entry: '1cbs', ref: 'left' })`, and in a place `{ structure: 'left', residue: 111 }`                                                     |
| Mol\*'s own look                                 | `structure('1cbs')` with no `show` inside; a `show` beside the structure adds to it                                                                   |
| a picture of a part of it                        | `show('surface', 'chain A', { color: 'gold', opacity: 0.4 })`                                                                                         |
| to say where                                     | `'ligand'`, `'chain A and resi 45-60'` (PyMOL's words), `{ chain: 'A', residue: 45 }`, a list of those                                                |
| the same in another program's words              | the language first: `'vmd: resname REA'`, `'chimerax: :REA'`, `'jmol: [REA]'`, `'molscript: (sel.atom.res (= atom.resname REA))'`; PyMOL's need none  |
| a place no text says: rings, a value you compute | MolQL, as `MolScriptBuilder` gives it, wherever a place goes: below                                                                                   |
| several residues; from one to another            | `{ chain: 'A', residues: [111, 132] }`; `{ chain: 'A', residues: { from: 45, to: 60 } }`, `'A:45-60'`                                                 |
| what is around a place                           | `{ around: 'ligand', radius: 4 }`                                                                                                                     |
| a color, your own values                         | `color('red', where)`, `rows.map((r) => color(r.color, { residue: r.residue }))`                                                                      |
| one of Mol\*'s color themes                      | `color({ theme: 'hydrophobicity' })`; with its params: `color({ theme: 'uncertainty', params: { domain: [0, 80] } })`                                 |
| text at a residue                                | `label('Holds it', { chain: 'A', residue: 111 })`; every one: `label({ each: 'residue' }, where)`                                                     |
| more in the tooltip at a place                   | `tooltip('Holds the acid', { chain: 'A', residue: 111 })`                                                                                             |
| the tooltip in your own words                    | `tooltip((e) => (e.at?.residue === 111 ? 'Holds the acid' : e.label))`; none at all: `tooltip(false)`; its look: `[data-molstar-tooltip]` in your CSS |
| a distance, an angle, a torsion                  | `distance(atom, atom)`, `angle(atom, atom, atom)`, `dihedral(atom, atom, atom, atom)`, an atom `{ chain: 'A', residue: 45, atom: 'CA' }`              |
| it turning by itself                             | `spin()`; slower, the other way: `spin({ speed: -0.02 })`, turns a second                                                                             |
| sticks with the carbons in your color            | `show('sticks', 'ligand', { carbons: 'teal' })`                                                                                                       |
| the side it is seen from, a direction            | `focus('ligand', { radius: 0, from: [0, 0, 1] })`                                                                                                     |
| to look closely; with the camera alone           | `focus('ligand')`; `focus('ligand', { radius: 0 })`                                                                                                   |
| words of your own for places                     | `words({ name: 'pocket', select: 'resi 111+132', about: 'Holds the ligand' })`                                                                        |
| one structure on another                         | `structure('1cbr', superpose('1cbs'))`; by the fold: `superpose('1cbs', { by: 'tm-align' })`                                                          |
| how well they fit                                | `superpose('1cbs', (r) => label(r.text, 'polymer'))`; the numbers: `r.rmsd`, `r.paired`, `r.pruned`, `r.tmScore`                                      |
| which chains, a ligand, atoms of your choice     | `superpose('1cbs', { from: 'chain A' })` (`to`: its chain), `superpose('1cbs', { by: 'ligands' })`, `{ by: 'atoms', pairs: [[here, there], …] }`      |
| structures side by side, one turned              | `structure('1cbr', superpose('1cbs'), translate([50, 0, 0]))`, `rotate('y', 90)`                                                                      |
| a matrix of your own                             | `transform({ matrix })`, `transform({ rotation, translation })`, MolViewSpec's                                                                        |
| the crystal around it                            | `structure({ entry: '1cbs', type: 'symmetry_mates', radius: 5 })`                                                                                     |
| what a Mol\* command does and no part says       | `definePart({ name, make })`, below                                                                                                                   |
| what the reader clicked                          | `view.on('click', ({ at }) => …)`; `at` is a place: `color('gold', at)`, none on nothing                                                              |
| what was loaded, for your own table or plot      | `await view.residues('chain A')`, `await view.atoms('ligand')`: rows whose `at` is a place                                                            |
| it as MolViewSpec                                | `const { data, lost } = await toMVS(view)`                                                                                                            |
| parts beside another way to say a scene          | `createMount([Parts, MolViewSpec], …)` of `@molstar/struct-viewer/mount`, `Parts` of `@molstar/parts-extension/parts`                                 |

- **The biological assembly** is what an entry shows. `show` and `color` are of every copy in it; a label, a focus and a
  measurement of the first; `copy` in a place names another (`{ chain: 'A', residue: 111, copy: 'ASM-2' }`; a function's
  `s.copies` has the names).
- **Two structures** each lie at their file's coordinates, so two entries mostly lie over each other. Put one on the
  other (`superpose`), beside it (`translate`), or show them in two elements, `mount('left', …)` and
  `mount('right', …)`. Their chains go on in one palette, so the second is not in the first one's colors.
- **`superpose` stands in the structure that moves** and names the other; beside the structures it puts each on the
  first. By `chains` it takes the two chains whose sequences align best and pairs their residues; proteins with little
  sequence in common need `tm-align`. A fit that says little is a hint in `issues`. What follows it moves on from there.
- **The fit leaves out the pairs over 2 Å apart**, in rounds, as ChimeraX does, so what the two share lies on itself;
  `superpose('1cbs', { fit: 'all' })` places it by every pair. `r.pruned` has the RMSD a paper quotes, `r.rmsd` that of
  all pairs. A TM-score is by the length of the other's chain (`r.tmScore`) and of its own (`r.tmScoreOwn`).
- **A label** is drawn before all of what it names, so one of a whole structure (`'polymer'`) is never hidden by it. One
  of a residue inside is hidden by what is in front of it, as the residue is.
- **A spin** stops at your reader's first touch, and never starts for who asked for less motion.
- **`rotate` turns about the structure's own middle**, a `rotation` in `transform` about the picture's origin.
- **What went wrong** is a value: `const { ok, issues } = await view.ready`. A place that is not there is an issue that
  says what is. What is no part at all throws, with the line to write.
- **What a person did stays theirs.** A part they removed or a background they set is left as they have it, until your
  page says something else there. To start afresh: `await view.update(null)`, then your parts again. Their undo and redo
  are of what they did, never of what your page said.
- **What is there** in words: `await view.describe()` has each structure's `ref`, what it lies on, what is hidden, what
  a person moved, each measurement with its value and its atoms, and the residues a part selects. What there could be:
  `await view.describe({ can: true })`, and of one thing `await view.describe({ can: 'representation' })`.
- **What was loaded** as plain rows: `await view.residues('chain A')`, each with its `at`, `name`, `code` (its letter),
  `kind` and how many `atoms`; `await view.atoms('ligand')`, each with its `at`, `element`, `position` as it lies in the
  picture, `b` and `occupancy`; of everything with no place. `at` goes back into a part:
  `(await view.residues('ligand')).map((r) => color('red', r.at))`. Everything else is the plugin's:
  `await view.plugin`.
- **Files** are read as a file's: your page's own folder and public `https:`. For any other your page can read, say that
  the page wrote the address: `mount('app', parts, { readAs: 'host' })`, and for parts with an address a visitor gave
  you `view.update(parts, { readAs: 'file' })`.
- **A measurement** is part of the picture: it is saved with it and goes with its part, and is not in the viewer's
  Measure list.

## A place in MolQL

Mol\*'s own query language, written in code. An expression of `MolScriptBuilder` is a place as any other: in every part,
in a list, as what `{ around: 'ligand', radius: 4 }` is around, as the `select` of a word. This one is the nucleotides
of whose base, an aromatic ring, an atom is within 4 Å of a protein:

```js
import { mount, MolScriptBuilder as MS, show, structure } from '@molstar/parts-extension';

const { generator, filter, modifier } = MS.struct;
const dna = generator.atomGroups({
  'entity-test': MS.core.rel.eq([MS.ammp('entitySubtype'), 'polydeoxyribonucleotide']),
});
const p53 = generator.atomGroups({ 'chain-test': MS.core.rel.eq([MS.ammp('auth_asym_id'), 'B']) });
const bases = generator.queryInSelection({ 0: dna, query: generator.rings({ 'only-aromatic': true }) });
const read = modifier.wholeResidues([filter.within({ 0: bases, target: p53, 'max-radius': 4 })]);

mount('app', structure('1tup', show('cartoon', 'polymer'), show('sticks', read)));
```

Each symbol is called, one that takes nothing too (`MolScriptBuilder.struct.generator.all()`). A mistake in one, or an
argument left out, is an issue that names it. What a text can say is shorter as a text; the languages are in the
[docs](https://molstar.org/docs/v6/selections/query-language/).

## A part of your own

A function that returns parts is one, and mostly all you need. Where only a command of Mol\* does it, give the command:

```js
import { definePart, mount, structure } from '@molstar/parts-extension';

// Mol*'s own look, without what is named
const hide = definePart({
  name: 'hide',
  async make({ run, structure }, target) {
    const set = (visible) => run('contents.set-visibility', { structure: structure.ref, target, visible });
    await set(false);
    return () => set(true); // how it goes; or the ref of what was made
  },
});

mount('app', structure('1cbs', hide('water')));
```

It is made once, again when its value is another, and taken away when your page no longer says it. Define it outside of
what runs again. If a command fails, all of that `make` is taken back and the part is an issue; the rest is shown.

A command answers with what it made, `r.value.ref`, for the next one to use:

```js
import { definePart, mount, structure } from '@molstar/parts-extension';

const surfaceOf = definePart({
  name: 'surfaceOf',
  async make({ run, structure }, target) {
    const r = await run('component.add', { structures: [structure.ref], target, label: 'Site' });
    if (r.ok) await run('representation.set', { target: `@${r.value.ref}`, type: 'molecular-surface' });
  },
});

mount('app', structure('1cbs', surfaceOf('ligand')));
```

- **How it goes**: what its commands added goes by itself, and what they changed in what was there (what is hidden, a
  setting) goes back where nobody changed it since. Where that cannot be done an issue says so: give back a function.
- **Where**: a command's target is a text (`'chain A and resi 45'`), or a place as every part takes it,
  `{ chain: 'A', residue: 45, atom: 'CA' }`, of this structure. A command of `await view.plugin` takes the same, of the
  structures shown: `plugin.commands.run('focus.set', { target: e.at })`.
- **It must end.** A `make` that waits for something of its own ends when `signal` aborts: your page's next update came,
  and does not wait for it.
- **Which commands a page has**: `(await view.plugin).commands.commands.value.map((c) => c.id)`. For those of another
  feature make your own `mount`: `createMount([Parts, MolViewSpec], { features: [Tools, Measurement] })`, with
  `createMount` and `MolViewSpec` of `@molstar/struct-viewer/mount`, `Parts` of `@molstar/parts-extension/parts`, the
  features of `@molstar/struct-plugin/default`. A command that is not there says which.

A page made with it: [`examples/parts-in-page`](https://github.com/molstar/molstar/tree/master/examples/parts-in-page).

## Install

```sh
npm install @molstar/parts-extension@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers, which npm installs with it: keep them at
one version, so the app has one copy of each.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/parts>
- Licence: MIT
