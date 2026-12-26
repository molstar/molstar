# Languages: PyMOL's and VMD's wrong readings are fixed, `words` add what is missing, ChimeraX comes next, and a script is a scene `mount` takes

**Counted**: run on the built packages against a count over the file's `atom_site` rows, no MolQL in it; 1CBS (1,213 atoms, 238 residues) and 1TUP
(5,828, 1,014), secondary structure attached. **Read**: from our source. **Doc**: ChimeraX's or VMD's user documentation, paraphrased. **Assumed** says so. Decision 1 is **built** (lane 1); all else is a design.
`QL` is `packages/struct/query-language/src`, `SP` `packages/struct/plugin/src`, `CL` `packages/extensions/command-language/src`.

## Intent

- A line copied from a PyMOL or VMD tutorial selects the atoms it selects there, or says that it does not and what to write.
- A person's agent that misses a word adds it in a line, in a package or among a page's parts, from the CDN or in React, and it works in targets and in commands.
- Who knows ChimeraX writes `chimerax: #1/A:45-60@CA`, later `mount('app', chimerax('open 1cbs; color bychain'))`.

## Precedents

- `TranspileOptions.resolveName` (`QL/transpilers/transpiler.ts`): a grammar built once asks its caller about a name it does not know. Taken for all added words.
- `pymolSelection` (`CL/language/selection.ts`): a text compiled once per object, a name being all of it there and nothing elsewhere. Taken for `#1`.
- Data kept on the model (`_staticPropertyData`, `packages/model/src/model/structure/model/model.ts:95`). Taken for own values.
- `sstrucListMap` (`QL/transpilers/pymol/properties.ts:90`): a loop is a polymer's residue that is neither helix nor sheet. Taken for ChimeraX's `coil`.

## Decision 1: what was wrong is fixed before anything is added (built, but for one row)

Three causes gave most of the list: a value list stopped at any word of the language; an unknown word was a text compared with the next; a set of no flags meant its opposite.

- `flags.hasAny([x, none])` answers "has x any flag", `hasAll([x, none])` "has it none". Both stay: MolQL in saved scenes uses them. **No transpiler writes an empty set of flags.**
- **The runtime reads `3-10` and `310`**, and throws for a flag it does not know: an unknown name was no flag, so it selected the opposite.

### WORDS-0: PyMOL, Jmol, and what is shared

PyMOL's rows, by another hand, all done: a name that starts with a word (`allosteric`, `chainbreak`, `bychainlength`); `ss 'H'` 169 atoms, 22 residues in 1CBS and `ss L` 298, 40; `resi \-55`, `not(…)`;
`like` and `in` by name and author number; `bonded` by the runtime's `bondCount`.

| Text or place | Before | Now | State |
| --- | --- | --- | --- |
| `representation.color`, `.color-by`, presets, for PyMOL text, an address, `backbone`, an extension's keyword | fixed, no test | a test of each | done |
| the same on `helix`, `sheet`, as the first command | the structure perhaps not computed yet | `targets.prepare` before layers and presets; `color-by` compares keys and needs none | done |
| a layer made from text | holds the expression; the text is gone | the text kept beside it: `describe`, an editor and a session show what was written | **open**: a stored field, with DESCRIBE |
| Jmol `helix`; `sheet`; `turn` | 589, 163; 1,044, 216; 420, 141 in 1CBS: arguments swapped | 169, 22; 624, 75; none | done |
| Jmol `helix310`, `helixalpha`, `helixpi`; `structure = 0` | swapped too; helices and sheets | by flag; polymer, neither: 298, 40 | done, `structure = 3` and `!=` too |
| Jmol `within(5.0, [HEM])`; ten open parentheses; `AND`, `OR`, `NOT` | an error; 9.4 s; match the start of a word | read; at once; whole words | done |
| a MolQL symbol of an older extension in text | "Unknown callable symbol" | `compileScript` takes `getSymbol`; the plugin passes it | done |
| `targets` on an extension mounted late | ignored, not said | in `NotApplied` | done |

### VMD-FIX: every wrong reading found, with the right one (all done)

Counts are atoms, residues.

| Text | Before | Now | Change |
| --- | --- | --- | --- |
| `name CB CG`, `name CA CB CG` | nothing: "CB, and in a C or G nucleotide" | `name CB CG`: 208, 129; 1TUP 882, 546 | V1 |
| `name CG`, `chain X`, `resname ATP`, `resname ZN`, `element ZN` | "values must be part of an comparison" | `name CG` 79, 79; `resname ZN` 3, 3 in 1TUP | V1 |
| `chain 1`, `resname 017` | nothing; an error: read as a number | the chain named 1; the residue 017 | V2 |
| `resname 2AN`, `name 1HB`, `name O5'` | errors | the names; `O5'` 42, 42 in 1TUP | V2 |
| `resid "45"` | nothing: a pattern against a number | 9, 1 | V2 |
| `name "C.*"`, `=~`, `resname "A.*"` | nothing: the pattern is compared as text | 707, 138; 203, 25 | V3 |
| `index 0`; `index` in labels, `measure bond`, `$sel get` | nothing; one off | from 0 everywhere, as VMD; `serial` is the file's id | V4 |
| `same residue as (chain B and resid 100)` | 27, 3 in 1TUP: residue 100 of every chain | 9, 1 | V5 |
| `residue 5` | read as `resid` | refused: "`residue` is VMD's own count. Write `resid 5`" | V6 |
| `numbonds > 1` | an engine error when drawn | read, by `bondCount` | V6 |
| `structure C` | 793, 97: helices and sheets | as `coil`: 298, 40; 1TUP 1,585, 211, bends with it | V7 |
| `structure G`, `structure I` | G: as C above | 3-10 helices; pi | V7 |
| `structure H` | 1TUP 575, 69: every helix | alpha only, as `alpha_helix`: 392, 45 | V7 |
| `structure B`; `structure E` | every sheet; none for an AlphaFold file | the file's plain strands, as `bridge_beta`: none in 1CBS; every strand, as `extended_beta` | V7 |
| `chian A`, `foo 5`; `not chian A` | nothing; **everything** | an error: "'chian' is not a word of VMD. Did you mean `chain`?" | V8 |
| `noh`, `insertion`, `eq` … `ge`, `not within 5 of …`, `not(…)` | errors | read | V8 |

- **V1. A value list stops only at a word in lower case, whole.** VMD's words are lower case, names of atoms and residues upper. Outside a list a word still reads in any case, so
  nothing that works stops. A lower-case value that is a word needs quotes, and the error says so. `AND`, `OR`, `NOT` and words longer than four letters end a list in capitals too.
- **V2. The property decides what a value is, not its look.** A text property takes the token as written (letters, digits, `'`, `*`, `_`); a number property a number, quoted or not.
- **V3. Double quotes are a pattern** over the whole value, in lists and after `=`, `==`, `=~` (Doc); single quotes are plain text.
- **V7.** A letter a test, each `hasAll`, joined by `or`; `C` is written as `coil` is. AlphaFold's files say only "strand": so `E` is all strands, and there `B` is all of them too.
- **V8.** Two words side by side compare only if one is a property. `vmd/explain.ts` words it.

### The counting evaluator

`packages/model/src/script/_test/count.ts` (in `model`: the query language is below it): loops over rows of name, residue, numbers, insertion code, chains, element, B and place; no MolQL. `vmd-counts.test.ts` and
`jmol-counts.test.ts` beside it hold the tables, `[text, atoms, residues]` a structure. Secondary structure comes from the file's own records. Not compared with VMD or Jmol themselves.

**Every fix has its changelog entry**, `[Breaking]` where a text that read now means another thing or is refused: `index`, `residue`, `structure C/G/B/H`, `same residue as`, `chainA`.

## Decision 2: `words`

**One shape, a plain object, in two places: the field `words` of an extension, and `words(…)` among a page's parts or in a script's options.** Text first: an agent writes a selection better than an expression.

```ts
interface Word {
  /** `[a-z][a-z0-9_]*`, read in any case. A hyphen does not read inside PyMOL's text. */
  name: string;
  /** One line: what completion, help and `describe` say. */
  about: string;
  aliases?: readonly string[];
  examples?: readonly string[]; // each is read when the word is added; one that fails is said
  languages?: readonly ('pymol' | 'vmd' | 'chimerax' | 'jmol')[]; // where it is read; default: all
}

/** Exactly one of `select`, `values`, `value`, `run`. */
type AddedWord =
  /** A selection by a name. Text in `language` (default 'pymol'), or a MolQL expression. */
  | (Word & { select: string | Expression; language?: Language })
  /** Own values, a row a residue: the rows of `color({ rows })`. `field_name` default 'value'. */
  | (Word & { values: readonly (Residue & { [field: string]: unknown })[]; field_name?: string })
  /** The same by a function, called when a selection is evaluated. */
  | (Word & { value: (residue: Residue) => number | string | null | undefined })
  /** A command: text in `language` with `$name` for each argument, or a function. */
  | (Word & { args?: Args; run: string | RunFunction; language?: Language });

/** A kind is a required argument; a number or a boolean an optional one with that default. */
type Args = Readonly<Record<string, 'selection' | 'number' | 'text' | 'color' | number | boolean | { text: string }>>;
type RunFunction = (args: Record<string, Target | number | string | boolean>, plugin: StructPlugin) => unknown | Promise<unknown>;
```

`Language` is `'pymol' | 'vmd' | 'chimerax'`; `Residue` is the parts' `Place`, `{ chain: 'A', residue: 45 }`, or MolViewSpec's names, never mixed; so one table colors, selects and is a track.

### The three cases, in the three places

**A package.**

```ts
import type { StructExtension } from '@molstar/struct-plugin';

export const Acme: StructExtension = {
  id: 'acme',
  title: 'Acme',
  words: [
    { name: 'pocket', about: 'Residues around the ligand', select: 'byres (polymer within 5 of organic)' },
    { name: 'conservation', about: 'Conservation, 0 to 1', value: (r) => scores.get(`${r.auth_asym_id}:${r.auth_seq_id}`) },
    { name: 'pocketview', about: 'Sticks around a selection', args: { around: 'selection', radius: 5 },
      run: 'show sticks, byres (all within $radius of $around); zoom $around' },
  ],
};
// composed: { ...spec, extensions: [...(spec.extensions ?? []), Acme] }
```

**A page from the CDN, among parts.** A person's flavor carries its own words:

```html
<div id="app" style="height: 400px"></div>
<script type="module">
  import { mount, structure, show, color, focus, words, pymol } from 'https://cdn.jsdelivr.net/npm/molstar@6.0.0/build/view/molstar-view.js';
  const rows = await (await fetch('conservation.json')).json(); // [{ chain: 'A', residue: 45, value: 0.91 }, …]
  const pocket = { name: 'pocket', about: 'Residues around the ligand', select: 'byres (polymer within 5 of organic)' };
  const conserved = (rows, cutoff) => [
    words(pocket, { name: 'conservation', about: 'Conservation, 0 to 1', values: rows }),
    color('orange', `pocket and conservation > ${cutoff}`), focus('pocket'),
  ];
  mount('app', structure('1cbs', show('cartoon', 'polymer'), show('sticks', 'ligand'), conserved(rows, 0.8)));

  // The same words in a script (Decision 5: `words` in its options)
  mount('other', pymol('fetch 1cbs; show sticks, organic; color orange, pocket', { words: [pocket] }));
</script>
```

**React** is the page's own `Molecule` (`cdn-and-call.md`, Decision 2): `<Molecule parts={structure('1cbs', conserved(rows, cutoff))} />`.

- **`words(…)` is the view's wherever it stands**, as `background`, and is read before any other part. The same word twice with one definition is one; with two, the first stays and the second is an issue.
- **At an update** a changed `select` gives other MolQL, so the tree differs where it is used; new rows go to `plugin.targets.setValues(name, rows)`; a new function replaces the old. The plugin is never made again. A word gone from the parts is unknown from then on.
- So the plugin takes words while it runs: `plugin.targets.addWords(owner, words)`, all or none, and gives back what removes them. An extension's go in by the same way.

### How a word is read

**Grammars stay as they are, built once.** `TranspileOptions` gains `words`, a lookup; each grammar gets a last alternative, a name with a comparison or a list after it. A grammar a plugin would cost 0.6–1.9 ms (measured) and lets
an added word change how a built-in one reads.

| Place | `pocket` | `conservation` | `pocketview` |
| --- | --- | --- | --- |
| a target, PyMOL's text | `pocket and name CA` | `conservation > 0.8`; a text value `site active+binding` | – |
| VMD's | `pocket and name CA` | `conservation > 0.8`; `site active binding` | – |
| ChimeraX's | `pocket & @CA` | `::conservation>0.8`; `::site="active"` | – |
| Jmol's | read | refused | – |
| PyMOL's commands | `show sticks, pocket` | `color red, conservation > 0.8` | `pocketview organic, 6`, `radius=6` |
| VMD's | `mol selection pocket` | `mol selection {conservation > 0.8}` | `pocketview {resname REA} 6` |
| ChimeraX's | `show pocket` | `color ::conservation>0.8 red` | `pocketview :REA radius 6` |
| completion | with the language's words, `about` and the part's title | the same, then its operators | with the commands |
| `help`, `describe()` | name, `about`, `examples`, whose it is | the same, and the range of the rows | its line, made from `args` |

**Commands compile selections themselves and know none of the plugin's words** (read: `CL/language/selection.ts`), so `show sticks, protein` fails where `protein` is a target. `ScriptEnv` carries the plugin's
vocabulary, both selection functions pass it, and completion reads it in place of its static tables (`CL/language/completion.ts:83`). `select lig, …` then saves the plugin's named selection: one store of names, so `lig` is a target too.

**The order of a name**: the language's own word; an added word; a named selection or an object; Mol\*'s keyword. Own words first: `organic` in PyMOL's text means PyMOL's on every page. The same order everywhere, so a text is kept
compiled (`compileQuery`'s memo) unless it named a selection or an object.

- **`select`** is read once, when added: a bad one fails there, naming the word and the place. In it: the language's words, Mol\*'s keywords, other added words; never a selection or an entry. A circle is an error.
- **No value** is `undefined`, `null` and `NaN`: no comparison selects it, `!=` neither. (`null < 0.5` is true in JavaScript, and JSON writes `null`.)
- A row that names an atom makes the word an atom's; else it is a residue's. Two rows for one residue: the last, said once.

**`$name` in `run`**, by where it stands. It is put in before the text is read, so in VMD's text it is the word's argument, never Tcl's variable.

| `$around` stands | It is |
| --- | --- |
| in a selection, or as the whole of one | a name bound to the compiled selection, whatever language it was typed in |
| where a number, color or boolean is wanted | the checked value |
| inside quotes (a label's text) | the text as typed |
| where an object's or a file's name is wanted, or no such argument | an error when added |

A command is checked whole before anything runs and is one step of history. A function's commands run in that step, with their own permission checks. The IR stays private.

### Where values live

**One symbol, `atom.value(id)`, in the symbol table and the runtime for good; the values on the model.** `id` is the owner's id and the name (`acme.conservation`; `page.conservation` for a page's parts). The validator knows it, nothing is registered or counted, and
two viewers hold two functions under one id. Checked against the code:

| Checked | Found | So |
| --- | --- | --- |
| frames of a multi-model file | one `_staticPropertyData` for all (counted on 1GRM), as `withAtomicConformation` and coordinates files | attached once; the same values in each frame |
| when to attach | state events come after the whole update (`packages/core/src/state/state.ts:796`): a session's components are evaluated before | in the model's properties node, not by an event |
| that node (`hierarchy.ts:451`) | attaches only the properties its **params name**, hidden ones too; a session saved without the word, or MolViewSpec's node (`packages/struct/mvs/runtime/src/load.ts:648`), names none | it also attaches registered hidden properties that are not named: a small change in the engine |
| one trajectory object in two plugins | the frames are the same objects, so the models too. `CustomModelProperty.attach` returns when a value is there (`custom-model-property.ts`): the second plugin's words would be **missing in silence** | the provider has its own `attach`: it adds its ids to those there |
| the same id in both, other values | one place for two | the later wins and the plugin says so (`struct.word.shared-model`); no loading command of Struct\* takes a trajectory object (read), so only code on the engine meets it |

### Clashes, a second mount, a session

**Refused** is: an extension's, creation fails; a page's, an issue, the word left out and the rest drawn; a wrong shape throws at once, as for any part.

| Case | What happens |
| --- | --- |
| a word that is a language's own, in a language it is read in | refused (`struct.compose.duplicate-word`): "'sidechain' is PyMOL's. Take another name, or leave PyMOL out of `languages`" |
| two extensions with one word; a word that is Mol\*'s keyword | the same, naming both |
| a command's name that a dialect has | the same. One it lists as not supported is free: that is what `words` are for |
| none or two of `select`, `values`, `value`, `run`; a name that does not read | refused: "`words[1]` 'conservation' needs one of …" |
| a person saves a selection, or loads a file, named as a word | saving is refused, with why; the object gets a free name, said |
| two viewers, a word in one | the other does not know it |
| a second mount of the same component (StrictMode) | a view disposed before it was made makes nothing; made twice, each has its own. Nothing is left on the page |
| a lazy part | its stub lists its `words`; one with `run` as a function names it only, and its chunk brings it |
| a session without the part: a component or layer made from `select` | drawn: it holds plain MolQL. Editing says "'pocket' is not a word here (acme)" |
| the same from `values` | selects nothing, one issue naming the word and the part; the rest is drawn |
| a session with it | drawn again from the values there are now; the values are not in the session |
| `toMVS`, MolViewSpec from the scene | `select`: plain MolQL. `values`: the atoms it selects now, with a warning |

**An unknown word** says how to add it, in the issue and the Console, with the person's own word in it:
"'conserved' is not a word here. A page can add it: `words({ name: 'conserved', about: '…', select: '…' })`". After a comparison it says `values`; for a command `args` and `run`. A near word is named first.

## Decision 3: ChimeraX selections

A fourth transpiler, `QL/transpilers/chimerax/`, by the documentation, not from ChimeraX's source. `compileScript` and the plugin take `'chimerax'`; v5's `Script` and MolViewSpec's format do not.

**The rule.** `#` model, `/` chain, `:` residue, `@` atom. A lower symbol narrows what is before it; one of the same or a higher level starts another group that keeps the levels above. `:12:14@CA` is residue 12 whole and CA of 14. An attribute stands at
its level: `:asn@@bfactor>40`. Commas join values of one symbol, never two attribute tests.

| Construct | |
| --- | --- |
| `#1`, `#1,3`, `#1-3`, `#*`; `/A`, `/A,B`, `/A-C`; `:45`, `:45-60`, `:start-20`, `:HIS,LYS`, `:H*`; `@CA`, `@C*` | read. Chains, residues and atoms in any case, but chains by case where the structure has both. Author numbers and chains |
| `:52A` | the insertion code **and** a residue of that name; a name of digits only is `::name="276"` |
| `#1.2`, `#2.1-3,5`, `#1.2-end` | the models of an entry that has several loaded; else refused: "a surface has no number here: `surface hide #1`". Three levels, `#!1`: refused |
| `all`, `protein`, `nucleic`, `backbone`, `mainchain`, `sidechain` (with CA), `sideonly`, `ribose` | read; `protein` by the entity's type |
| `solvent`, `ions`, `ligand`, `main` | a partition, as there: water; ions; ligands, lipids, saccharides and polymers under 10 residues; the rest. *Differs* for another solvent than water and the rule by size |
| `helix`, `strand`, `coil` | flags; `coil` is a polymer's residue that is neither, never an empty set of flags |
| `C`, `Fe` | elements, spelled so; `c` says "`C`". Atom types and functional groups (`C3`, `aromatic-ring`) are refused: `@CG,CD1`, or a word |
| `sel`; a name | the selection; a named one or an added word, **after** ChimeraX's own words, which cannot be saved as names |
| `sel-residues`, `last-opened`, `pbonds`, `hbonds`, `=` for bonds | refused, each with what to write |
| `@@bfactor`, `occupancy`, `serial_number`, `name`, `alt_loc`; `::name`, `number`, `insertion_code`, `is_helix`, `is_strand`, `num_atoms`; `//chain_id`; `##name` | read, with `= != == !== > < >= <=` |
| `@@charge` (assigned by a command there), `@@display`, `area`, `phi`, `^` and others | refused, naming those that are read |
| `ligand :<5`, `@<4`, `/<5`, `:>5` | whole residues, atoms, chains, the reference with them; `>` is the rest |
| `&`, `\|`, `~`, `( )` | first a zone, then `~`, then `&`, then `\|`: `~ligand :<5` is not (near the ligand). `A & B \| C` without parentheses is read as documented and warned |

**A text is compiled once a structure**, `#n` being all of it there and nothing elsewhere. So `~#1` is every other structure, `ligand | #1/A` keeps all ligands, and two copies of one entry stay apart. The reader carries a query a structure already (`per`, `asQuery`,
`SP/selection/reader.ts:450`); a text that is one group starting with `#n` is that structure and the rest.

**A zone does not leave its structure.** A zone around `#2` in a text that names another model outside it is refused: "a distance between two structures is not measured here". A zone around a plain word is one a structure, noted when several are shown.

**A number is the scene's**, of what was loaded: a structure made again keeps it, one for each of its models is `#2.1`, `#2.2`; from 1, given at load, never reused while anything is open, part of the load's step (redo gives it again) and of the session. VMD's id is one less. Without a viewer `#1` is refused.

**The language is never guessed.** The plugin's `language` names it, a prefix another. **Among parts a text is PyMOL's, always**, another by its prefix: with a setting for the page, a flavor written
in PyMOL's text would change its meaning in a page set to ChimeraX.

| Text | `language: 'pymol'` | `chimerax: …` | `language: 'chimerax'` | a command |
| --- | --- | --- | --- | --- |
| `/A:45`, `#1/A`, `:HIS`, `ligand :<5` | an error that ends "This is ChimeraX's: `chimerax: /A:45`" | read | read | read |
| `/A` | the object A, else the same error | chain A | chain A | chain A |
| `@CA`, `@@bfactor>30` | a node's reference; when there is none, "write `chimerax: @CA`" | read | the same as PyMOL's | read |
| `A:45` | our address | refused: "`/A:45`" | our address | refused |
| `ligand`, `protein` | Mol\*'s keyword | ChimeraX's | Mol\*'s keyword | ChimeraX's |
| `(…)` | MolScript if it reads so, else a group | a group | the same as PyMOL's | a group |

## Decision 4: ChimeraX commands, sixteen

`;` and new lines separate; `#` is a comment only where a command starts. **A spec is the longest beginning that reads as one**, spaces inside allowed; a bare word only if it is a known one; none is everything. So `color red` colors all. **A shortened word** must be the only one among
ChimeraX's commands, whose names are kept as a list. Files are `.cxc`.

| Command | Reads |
| --- | --- |
| `open` | `1abc`, `pdb:`, `alphafold:`, a URL, a given file; as the file or its assembly: question 1. `from rcsb_bio` refused. `sym #1 assembly 1` sets one |
| `close` | `#1`, nothing for all, `session` |
| `show`, `hide` | atoms (default), `cartoons`, `ribbons`, `surfaces`, `models`; `target acs`. A shown cartoon does not hide its backbone's atoms: *differs*, noted |
| `cartoon`, `ribbon`, `~cartoon` | on and off; `style`, `suppress` and other options refused |
| `style` | `sphere`, `stick`, `ball`: **kept for each atom, shown or not**, read by a later `show`; stick at first. A field beside the display flags (`CL/struct/names.ts`) |
| `color` | a color, `byelement`, `byhetero` (carbon stays), `bychain`, `bymodel`, `bfactor` with `palette` (names, or `blue:white:red`) and `range`; `target a c s`, `r`. By element: atoms and surfaces only, never the cartoon. `l` noted, `fromatoms` refused |
| `transparency` | percent; surfaces, unless `target` says more |
| `surface` | the polymer, a surface a chain; other atoms only when the spec has nothing else. A part of a chain: its patch if hiding the rest works (tried in the lane), else a closed one, warned. `close`, `hidePatches`, `~surface` |
| `select` | a spec, `add`, `subtract`, `intersect`, `clear`; nothing is all; `~select` |
| `name` | kept as text and read at each use; `frozen` at once; `delete` |
| `view` | a spec, `orient`, `initial`; `clip`, `pad` noted. Named views refused |
| `label` | residues (default: name and number) or atoms, `text`; `delete`, `~label` |
| `delete` | whole chains or entities, as PyMOL's `remove` |
| `matchmaker`, `mmaker` | `#2 to #1`; our alignment, said, with RMSD and pairs |
| `set bgColor`, `graphics bgColor` | |

**All others are refused by name**, with a sentence: `size`, `distance`, `hbonds`, `lighting`, `graphics silhouettes`, `rainbow`, `turn`, `zoom`, `save`, … The next by what the tasks (ASK-TASKS) meet. **The IR gains** `style`, `color.reps`, `color` with a `domain` (PyMOL's
`spectrum minimum, maximum`, VMD's `scaleminmax`), `select` with `intersect`. The dialect's name, separator, prefix and placeholder become its fields in place of `=== 'pymol' ? …` (`completion.ts`, `prefixes.ts`, `console-view.tsx:200`, `console-model.ts`). The Console offers ChimeraX when the selections were compared with the program.

### Plan of the lane CHIMERAX-2 (read and answered; steps 1 to 3 are built)

**The order is by use**: what a person types to make one picture of one entry, then to compare two. It is a judgement from ChimeraX's own tutorials and quick-start pages, not a count; the tasks (ASK-TASKS) may move a command up a step.
Each step is useful alone and ends with its rows in `script-commands.md`.

| Step | Commands | Becomes (IR) |
| --- | --- | --- |
| 1. a picture | `open` (several ids; the first assembly), `sym #1 assembly 1`, `close`, `show`, `hide`, `~show`, `cartoon`, `~cartoon`, `color` (a color, `byelement`, `byhetero`, `bychain`), `rainbow`, `view`, `zoom`, `turn`, `select`, `select up`, `~select`, `camera ortho`, `set bgColor`, `distance`, `~distance`, `angle`, `torsion`, `save` (an image), `undo`, `redo` | `load`; `assembly`; `object.remove`; `display` with the mode on or off; `color`; `camera`, `camera.zoom`, `camera.turn`; `select`, `select.clear`; `canvas`; `measure`; `export.image`; `history` |
| 2. a figure | `style`, `surface`, `~surface`, `transparency`, `label`, `~label`, `color` by `bfactor`, `bymodel`, `name`, `delete` | `display` and the new `style`; `transparency`; `label`, `label.clear`; `color` with a `domain`, which extends what `spectrum` does; `name.set`, printed as "saved as these 22 atoms"; `hide-contents` |
| 3. two structures | `matchmaker`, `mmaker`; `show`, `hide` with `target m`; `#1.2` in all of them | `superpose`, whose RMSD (over the pairs kept and over all) and pairs are printed; `object.visibility` |

**Added to the IR**: `assembly`, `select` with `intersect` and `up`; in step 2 `style` (kept for each atom, read by a later `show`), `color.reps` (`target a c s`), `color` with a `domain`. No command writes the scene by a way of its own: each runs through the same
operations as PyMOL's, so one undo takes a script back and a link's script has a link's rights.

**Reading a line.** The command's name, whole or the only one it starts; then the specification, the longest beginning that `compileScript('chimerax', …)` reads; then the keywords. So a comma and a `#` need no quotes here, and the prefix `chimerax:` is refused as not needed.
A line is read whole before the first one runs. A specification that finds nothing is an error in `color`, `show`, `style`, a note in `hide`, `~show`, `delete`. A `#` with 6 or 8 digits at the end is a color first (`color #1 #800080`).

**What only adorns warns, what would give another picture than asked is refused.** One cosmetic line never loses the picture: `lighting`, `graphics silhouettes`, `set silhouettes`, `label height`, `clip`, `pad`, `log`, `frames` warn, name the nearest thing, and the script runs on.
`size`, `cartoon style`, `from rcsb_bio`, `fromatoms`, a named `view`, `hbonds`, `contacts`, `volume`, `morph`, `movie`, `alias`, `runscript` and the rest are errors that say what is there instead. `cartoon suppress false` is read. `delete :10-20` is refused where it cannot delete those.

**Said once where it differs**: `open 1abc` shows the first assembly, as `fetch` and all else here, and says `open 1abc coordinates` for the file's; the backbone's atoms beside a cartoon; `matchmaker`'s RMSD; `view spec`. An AlphaFold entry opens colored by its confidence.

**The Console has it from step 1**, marked "beta" in its help until someone compared it with the program.

**The number in the Scene panel.** A structure's row begins with `#1`, quiet, as wide as its text, only when a number can be of use: two structures are open, or a language of the plugin (its default or the Console's) is ChimeraX's. One structure in a PyMOL
viewer shows none. `scene.describe` and the row's menu ("Copy #1") say it always. It is `scene.numberOf(ref)`, `2.1` for a model open apart. It is read as "number 1" by a screen reader. A story with one, two and five models.

**Tests first**: each row of the tables as a line with the scene it gives; ten short scripts from the tutorials' tasks, written by us; every refused name; random lines end in time. **Size**: about 10 kB gzipped (step 1, measured by its share of the chunk's 62), all in the command language's chunk; at the start only the stub's words.

## Decision 5: a script is a scene, by the contract for a further spec

**Built** (command-language `_spec` §12, which holds from here on). Other than below: a page's script is no step of the history (`unrecorded`), the example is `examples/script-in-page`, the docs are a section of Embedding Struct\*, and a line added that fails on what a person changed runs the whole text.

Mended after `mount`, the parts and CHIMERAX-2 were built; not built. **Read** in `struct-viewer/src/mount.ts`, `struct-plugin/src/scene-spec.ts`, `load/tree-changes.ts`, `parts/_spec`, `command-language/src/struct/{plugin,names}.ts`.

```js
import { chimerax, mount, pymol, run } from '@molstar/command-language-extension/mount';

const view = mount('app', pymol('fetch 1cbs; hide everything; show cartoon; color red, resi 45'));
const { ok, issues } = await view.ready;                        // never rejects
await view.update(pymol('fetch 1cbs; hide everything; show cartoon; color blue, resi 45'));
const r = await run(view, chimerax('select ligand :<5'));       // once, as if typed: r.outputs, r.files
```

```ts
interface ScriptOptions { files?: readonly (File | { name: string; data: string | Uint8Array })[]; words?: readonly AddedWord[] }
function pymol(text: string, options?: ScriptOptions): Script;                     // `vmd`, `chimerax` alike; frozen, marked by `Symbol.for('molstar.script')`
const Scripts: SceneSpec<Script>;                                                 // `/scripts`: for one's own `createMount([Scripts, …])`
function run(view: View, script: Script, options?: { readAs?: SceneReads; signal?: AbortSignal }): Promise<ScriptResult>;
interface ScriptResult extends ViewResult { outputs: readonly ScriptOutput[]; files: readonly ScriptImage[] }
```

`/mount` composes `createMount([Scripts, MolViewSpec])`, as the parts' does; `molstar`'s entry composes `Parts, Scripts, MolViewSpec` later. `SceneSpec` and `mount` need no change.

### What is run

**The text is the whole scene.** What of it the scene has is a **checkpoint level** beside the names (`names.ts`), so an undo, a failed run and a rollback put it back with the scene, and nothing has to be told apart by the history's steps.

| The page says | What runs |
| --- | --- |
| the same script | nothing, no step |
| the last one with more lines at its end | the new lines, on the scene as it is; the person's own changes stay |
| another text whose lines up to its last `open`, `load` or `fetch` are the last one's (a color, a cutoff changed) | the scene goes back to a mark taken after that line (the tree, the names, every other level), then the rest: **no structure is read again** |
| anything else; other `files` or `words` | what it loads is read first, then the scene is emptied and all of it runs. The old picture stays until then |
| `null`, or a script with no line | an issue that says what to write; the scene stays |

- Each is one group: one step, all or nothing. The first scene is a step of its own, later ones share the gesture `mount`, as a document's.
- **The person's changes go in rows three and four**: commands say what to do next, so there is no telling what of theirs still holds. A page whose values change under a person's hands wants parts; the guide says so first.
- **The camera** stays where the reader has it when a script runs again, unless a line that moves it (`zoom`, `view`, `turn`, `orient`) is another than before.
- Lines are compared as each language splits them, so spaces and comments are no difference. An issue names the line of the whole text, also where only its end ran.
- **Variables are the scene's own** (Tcl's `set`, the styles): a session of its own, marked with the rest, not the Console's.
- **What the tree does not hold** (background, projection, outlines) is put back to the page's before rows three and four run, else a removed `bg_color` would stay.
- One script at a time: an update ends the one still running, which is taken back and says `overtaken`.

### Undo

`mount` passes over the page's own steps and then shows the scene again with `restored`. The level answers: after an undo of the person's own step all of the script is there, nothing runs, **and Redo stands** (a document's rewriting loses it). Where the undo went past an update, the level holds the text before, and the table's row brings the rest back.
`undo` and `redo` in a script stay refused.

### Rights

- **A script reads as a file unless the page says otherwise**, as a document and the parts do: PDB, AlphaFold DB and the other known sources, public `https:`, the page's own folder. `readAs: 'host'` widens it, `origin: 'url'` narrows it. Why: a page hands on what a visitor typed.
- `load model.cif`, `open model.cif`: first `files`, then the page's own folder. Now a name not in `files` is an error; the parts taught that a page has its files beside it.
- **No file is written by a scene.** `save` and `png` in a mounted script are a hint: "`await run(view, …)` gives the image". Why: every visitor would get a download at each update. `run` returns the images in `files` and downloads none; the Console goes on downloading. So `script.run` gets `download?: boolean`.
- `run` reads as a file too, and `readAs` in its options is the page's word. It cannot know the view's own `readAs`; the page's code calls it, so nothing is widened that the page could not do by `view.plugin`.
- A word's function has the page's rights; a word that is a command is refused with `origin: 'url'`.

### What is said

- **Issues**: one for each error of the text (all of them before anything runs), `command-language.invalid`, "line 3: …", its `hint` a line that works; one for a line that failed as it ran. What only adorns (`ray`, `lighting`) is a hint (`isHint`), `ok` stays true. Notes ("Mol\* draws the backbone's atoms …") are in `outputs`, not issues: the console prints the first problem only, and a note is none.
- **An error leaves the picture that was there**; at the first scene none, with the message and Retry in the element. A part refuses itself alone; a script cannot, for the next line stands on the one before.
- **`describe()`**: on a structure's line its number and its name in the script (`#1, 1cbs`); beside: the language, how many lines ran, the saved names with their atoms, what was passed over. No text of the script: the page has it.
- A plain text (`mount('app', 'fetch 1cbs')`) is refused with the line that names the language; which one is never guessed.
- `run` before `ready` waits for it. After it the scene is not what the page said: a later `update` of row two or one keeps it, three and four take it away.

### With other kinds

A script stands alone: `mount(el, [structure('1cbs'), pymol('color red')])` throws, saying both ways to write it. Two languages at once: the second by `run`; they share the names and the numbers. No list of scripts and no `view.add`: `mount` shows one scene, and a longer text says the same.

### Size

- **In the page's start**: three functions, `Scripts`, `run`: under 1 kB gzipped (assumed) over `mount`'s 1,155.
- **With the first script**: the dialects and the host, 62 to 70 kB (measured at CHIMERAX-2), and the features a scene's plugin has not: measurements, superposition, trajectory. They are named by that chunk (`host.plugin(needs)`), so not in the start; superposition's fitting stays lazy. Sum assumed about 100 kB, to be measured first, by `_measure/script-mount.ts` with a bound.

### Needed

From `struct-plugin`, both small: `checkpoint.mark()` for an extension, a mark of the tree and all levels to go back to inside a run (`returnToMark` is the tree alone); and `script.run` using `before`, as `data.load-mvs` does, so that files are read outside the lane. A page's own folder is resolved by the read policy already (`pageLocation`).

## Jmol

Kept as 5.x reads it, with the fixes above. No commands, no new constructs: `*.CA` and `*:A` stay errors. Its page says "for new work, PyMOL".

## Configuration

| Item | Default | Why | Alternatives |
| --- | --- | --- | --- |
| `language`: `config.targets.defaultLanguage` and the Console's dialect, a plugin's; none for parts | `pymol` | the author's; what agents know best | `chimerax`, `vmd` |
| ChimeraX's selections in Struct\*'s default composition | on, if the start's budget holds | a target is read at once, so it cannot be fetched then | fetched when asked for. PyMOL is 10.2 kB gzipped, VMD 6.6 (measured); this about 9 (assumed) |
| ChimeraX's commands | in the command language's chunk | the start pays nothing | |
| `Word.languages` | all | one definition | a list |

## Rejected alternatives

- **Guessing the language**: `/A` reads in two, as different atoms.
- **All of a changed script again, structures too**: a color moved by a slider would read the file each time.
- **The history's steps to know what of a script is there**: they are bounded, and an opened session has none.
- **A `SceneSpec` a language**: three ids for one engine, and a VMD line after a PyMOL one would be refused.
- **`molstar.addWord(…)`**: shorter, but every viewer of a page shares it.
- **Expressions, helpers and the IR as the way to add**: four ideas and 35 kinds of command made public, for what a line of text says.
- **A function a plugin in the page's symbol table**: one id, two functions, one overwrites the other (`packages/model/src/script/runtime/query/base.ts`); the usual case in React.
- **An added word over a built-in one, prefix operators as words**: not asked for yet; one script would mean two things.

## Tests

1. **Counts**: a table a language, against the evaluator; the docs page's table is the same one. A construct in a table above without a row fails.
2. **Languages agree**: 25 meanings, a column a language, one set of atoms.
3. **The program**: a script a person runs in each prints its counts to a file kept with the tests. First its four texts on order: `~ligand :<5`, `sidechain & ligand :<4`, `A & B | C`, `C | A & B`. Until then the ChimeraX page says "not compared with the program".
4. **Scripts**: each row of Decision 5's table, headless; ten scripts grown line by line, and with one line in the middle changed, give the scene of the whole text run once; no read in row three (counted); an undo and a redo across an update; every right by origin and `readAs`; `save` writes nothing; mounted and disposed ten times leaves nothing.
5. **Words**: the cases as `examples/words-*`, run: each word as a target, a part's place and inside a command of each dialect; each row of the clash table; two plugins on one trajectory object; frames; a session with and without; ten mounts and disposals leave nothing.
6. **Time**: random text and 30 open parentheses end within a bound (quick: the parentheses; heavy: 10,000 texts).

New fixture: ten atoms with chains `1` and `a`, a residue `017`, an atom `1HB`. Insertion codes: `data/examples/ins1.cif`.

## Lanes

| | Lane | Size | What |
| --- | --- | --- | --- |
| 1 | WORDS-0, VMD-FIX | normal | **built**, uncommitted; a layer's kept text left to DESCRIBE |
| 2 | WORDS | core | **built**, uncommitted, but for the part `words` among a page's parts (after VIEW-2). As built: `plugin/_spec/commands.md › Added words`, `command-language/_spec` §4.5. It parts from Decision 2: values compile to MolQL when a text is read, nothing is kept on a model; `await targets.addWords` is the door |
| 3 | CHIMERAX-1 | normal | scene numbers; Decision 3 |
| 4 | SCRIPTS | normal | Decision 5, all three languages: 1. values, `Scripts`, the whole text; 2. the level, rows two and three, undo; 3. `run`, rights, `files`; 4. `describe`, size, `examples/view-script`, the docs page |
| 5 | CHIMERAX-2 | normal | Decision 4 |

**Needed from others**: under Decision 5, Needed; `words` among the parts is built.

**Docs** (`apps/docs/src/content/docs/v6/library/`): `vmd-selections.md` (written, with lane 1); `adding-words.md` with 2, also the packaged page; `chimerax-selections.md` with 3; `script-commands.md`, made from the tables, with 4 and 5. Changed: `pymol-selections.md`, `query-language.md`, `viewers/struct.md`.

**Risks**: right counts on two structures are not right everywhere: the program's counts are the end of it. The engine's node attaching unnamed properties: MolViewSpec's and v5's scenes must attach nothing more than now without words.
A slow `value` stalls a draw; one that throws is "no value", said once.

## Where this parts from the review and the rulings

- **Ruling 6, `language` for all selection text**: not among parts, for the reason under Decision 3.
- **M4, elements must be capitalized "by the documentation"**: the page on specifications says case does not matter for chains, residues and atoms and nothing on elements. Kept as the safe reading; the program decides.
- **M10, "the plugin attaches" and no more**: it needs the engine's change and its own `attach`, as the table shows.

## In the specs

| Decision | Where |
| --- | --- |
| each language's readings | `design-only: @molstar/struct-query-language has no spec; the tested tables and pages hold them` |
| `words`: shape, order, clashes | `packages/struct/plugin/_spec/commands.md › Targets`, `architecture.md › Composition` |
| the language, scene numbers, a query a structure | `packages/struct/plugin/_spec/commands.md › Resolution`, `scene.md › Scene` |
| values on the model; lazy and late words | `packages/struct/plugin/_spec/security.md › Extensions` |
| sessions; a layer's text | `packages/struct/plugin/_spec/session.md › Opening`, `› Layers` |
| `Scripts`, `run`; commands, one store of names | `packages/extensions/command-language/_spec/README.md` |

## Questions for the author

1. (Answered: the first assembly, and the printed line gives `open 1cbs coordinates`.) **When someone types `open 1cbs` or `fetch 1cbs`, do we show the molecule as it is in the file, as PyMOL and ChimeraX do, or in its biological assembly, as Mol\* does?** Recommended: as in the file for typed commands, with a line that names the assembly; the viewer's own loading
   stays. Else `hide chain C` can find no chain C, or chain A twice.
2. **Can someone with PyMOL, VMD and ChimeraX installed run one script in each and send us its output?** Recommended: yes, before we say publicly that ChimeraX selections work. We have none of the three here.
3. **May every default viewer grow by about 9 kB (gzipped) so that ChimeraX selections always work in it?** Recommended: yes, once measured; otherwise only pages that ask for ChimeraX pay. A page whose scene is a script never needs it: it has the languages' chunk.
