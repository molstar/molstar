# Parts

A page's picture said in values.
`mount('app', structure('1cbs', show('cartoon', 'polymer'), show('sticks', 'ligand')))`. Over a page's `mount` (viewer ›
Hosts › A scene in a page) and a document of an app (plugin › Loading › MolViewSpec).

## 1. What it stands on

- A `SceneSpec` as MolViewSpec's is (`Parts`): a flavor of `mount` composes it (`createMount([Parts, …])`). Nothing in
  Struct\* needs it, and it uses nothing another extension could not.
- What describes becomes one MolViewSpec document; a second meaning for a picture would be decided twice. What Mol\*
  adds is in `custom`.
- All of it is in `src/struct/`: it is Struct\*'s, with no v5 entry.
- `@molstar/parts-extension` is the parts with a `mount`; `/parts` the parts and `Parts` alone, for one's own
  `createMount`. The first exports all of the second, so a page learns one name. The parts import types alone of the
  plugin: a value of its index is the whole plugin in the start (`_measure/parts-alone.ts`).
- In the start: the values, their checks, `mount`. `scene/` is a chunk of the first scene.

## 2. Values

- A part is a frozen value with `PartVersion` under `Symbol.for('molstar.part')`; one of another major is refused by
  name (two copies of the package in a page).
- A list of parts is a part, grouping never matters; `null`, `undefined` and `false` are none
  (`ligand && focus(ligand)`); a function of a `StructureInfo` is a part, called again at each update, its result
  compared.
- What, then where. **A wrong shape throws** where it is written, with the line to write; **a wrong value is an issue**
  (an id, a place, a color, a number, all a function returned): values are what visitors type, and a throw in an effect
  takes a page's tree down.
- **A structure in a structure** is refused by its type too (`InnerPart`), as is `data` as a text without its `format`.
  A vector is a list of any length to its type, so that one held in a `const` first needs no type of its own; a wrong
  length is refused in words at the call (`translate`, `rotate`), `focus`'s `from` is an issue.
- **A prediction's confidence comes with the parts**: the scene's own chunk asks its host for the extension
  `ModelArchive` (`SceneHost.plugin`), so any `createMount([Parts, …])` has `plddt-confidence`, at no cost to the start.
- An argument too many, an option or a param nobody has is refused with the right form, never left out. A text or an
  object that is no part names the line it seems to mean (`'white'`: `background('white')`): advice is never a second
  wrong line.
- **A part refuses itself, never the picture**: what it cannot be written as is its issue, the others stay. Each problem
  is told once, however many structures or documents meet it.
- That holds for whatever throws as a part is made, in the parts, the theme or the engine: its line is told, by the node
  the failed cell is of. A node no document may have is left out and the rest sent again.
- A function is judged by what it returns, never by its source: `undefined` is nothing to say, as `null` and `false`.
  One may be there to read what was loaded.
- An argument given as `undefined` is no place (`s.ligands[0]` of an entry with none): an issue. Everything is the
  argument left out, or `'all'`.
- No part has a field `then`: JavaScript would take it for a promise, and an `await` would call it.

## 3. What `structure` reads

By the text alone (`source.ts`): an entry (`entryOf`, plugin › Loading › Entries), a file (a `/`, a scheme or a known
ending), else an issue with the forms. Defaults: an entry's and a file's first assembly (the model where it has none), a
prediction's model.

- A file's format is `format`, else its ending: `.gz` looked through, `?` and `#` left out. Neither: an issue that asks
  for `format`. No look at the bytes: a document names its format, and a file is read once.
- An entry's file is found by the plugin's own table (`entryFile`), AlphaFold DB's by its index; found once a view, a
  failed one again at the next update.
- **Reads are a file's** (plugin › Loading › A document of an app, Whose reads), as a document's in the same `mount`:
  the page's own folder and public `https:`. `readAs: 'host'` is the page's word, and an update may read less. Then no
  structure of the last picture is taken over. Why: a page hands on what a visitor typed; a default can be widened
  later, not narrowed.
- A structure is known by its source (and `ref`): two of one source need a `ref` each, else the first alone is shown. A
  place names one by that `ref`, by its entry, or as a click says it.
- `data` is a file's text, its bytes or the file itself (an `<input type="file">`'s, its format by its name), known by
  identity.
- An assembly the file has not, and a file with no atoms, are issues. Each structure lies at its file's coordinates
  until the page puts it elsewhere (§9). Two entries with chains that lie over each other are a hint: each is as it was
  deposited. Of a file, of one entry twice, of small molecules and of one the page placed nothing is said: they are
  where they are meant.
- The crystal: `type: 'symmetry_mates'` with `radius`, `'symmetry'` with `ijk_min` and `ijk_max`, as MolViewSpec's; up
  to 100 Å and five cells a way, for a visitor's number is not to end the page. A file with no crystal, and `ijk_min`
  above `ijk_max`, are issues.

- **A page that reaches no server** (a preview pane, a file from a disk) is told so, with the host, and that a file's
  own content is given by `data`: the reader's list of possible reasons sends an agent to change the id.

## 4. Where

- `residues` of a list are those, `{ from, to }` or `'45-60'` a range (plugin › Targets › Places). A list has texts and
  `{ around }` in it too.
- A text that is no place tells the line it seems to mean (`'A45'`: `'chain A and resi 45'`, `meant.ts`), only where
  that finds something.
- A text goes through the plugin's targets (every language of the page, added words); a place, MolViewSpec's names, a
  list of either, `{ around, radius }` (whole residues, itself in it).
- **MolQL** (`MolScriptBuilder`'s expression) is a place wherever one goes, a word's `select` too. In the call only its
  shape is looked at, and that each symbol in it was called, for the parts are in a page's start and the symbols' table
  is not. Before anything walks it, one that contains itself, is nested past 1,000 calls or uses its own parts without
  end is refused there too (`nestingProblem`). Its names, its arguments (one left out, one that came out undefined, one
  certainly of another type than declared) and that it selects are an issue of the part (`expressionProblem`). In the
  document its fields are in one order, so an equal one is the same picture however it was written. In a message:
  `MolQL` and its MolScript, cut.
- What reads the live selection in MolQL is refused: the text `selection` says it, written down as it is now.
- What is meant as MolQL throws with the line to write: a 5.x `Script` (a text, its language before it), a `Loci`, a
  query or a selector with the expression inside.
- `MolScriptBuilder` is exported beside `mount`, which has it in its start already, and not by `/parts`: there it would
  be most of the bundle.
- Written in the shortest form that says the same: one of MolViewSpec's words, a row in the author's numbers (not where
  the structure has insertion codes: a row's 52 is 52A too), else MolQL. An added word is so never in the document.
- A live text (`selection`) is what it is now.
- **Copies**: `show` and `color` are of every copy; a label, a focus and a measurement of the first, all ends of a
  measurement in one that has them all; `copy` names another (`StructureInfo.copies` has the names).
- A list of residues or of places is what is there of it; each that is not is an issue, the rest is drawn. A gap inside
  a range is none.
- A ligand's name that is not there, where one other is: the line with that one, as "if you mean", for it is another
  molecule.
- A place that selects nothing is an issue with what there is, one inside a structure that names another (`structure`)
  too. One beside several structures only when none has it.
- A structure's number (`chimerax: #1/A`) is refused, with what to write: it is the viewer's, so the page would draw by
  what was shown before.

## 5. Laying out, and an update

1. The page's data copied in the call: what it changes in place later is another update.
2. New structures first, beside all that is there; then the whole document. So the picture is never empty, a new file is
   read before the old goes, and places and functions have a structure to ask.
3. What is inside a structure is of that one; what is beside, of each. Colors: the later over the earlier, those beside
   after those inside. The last `focus` counts, one beside over one inside; the last `background` (`transparent`: as if
   none were said, the page shows through).
4. Each node is known by what it is (MolViewSpec runtime › load §2): a part removed takes back what it made, one changed
   changes only that. The same picture said again writes nothing.
5. Nothing of it is a step of the history (plugin › History, Outside it), an own part's commands neither.
6. What a person removed or set (a representation, the background) stays theirs until the page says something else
   there; an update with nothing (`null`) forgets it (MolViewSpec runtime › load §7).
7. Of updates in a row the last is shown; the others end as `overtaken`.

## 6. The nodes

- A component a place, a representation each `show` of it; under every representation its own color, then the picture's,
  from the last that is of everything on. A `show` without a color has Mol\*'s for its type, by name (a bare
  representation is white in MolViewSpec, and `molstar_use_default_coloring` ends at a second color).
- **No `show` inside a structure: Mol\*'s look**, what its automatic preset builds, written out by name, so a color goes
  over it. A `show` beside adds to it. Huge structures: a coarse surface.
- **Two `show`s of one type with atoms in common**: the earlier has the later's color there (`laterOf`), under the
  picture's own. The atoms are drawn twice in one place and the renderer keeps the first, so "around it, then it in
  orange" stayed without its orange. Why not the renderer: which is drawn first is not the page's order there. A later
  one seen through (`opacity`) changes nothing below it.
- A color theme is any of Mol\*'s by name, loaded as it is said. Its params are read by its own definitions
  (`theme-values.ts`): a color by name, a choice by its name alone, a color where one of the choices is a color
  (`carbonColor: 'red'`), a palette by name or as a list. Then the theme is made once and asked one atom, before the
  document has it: it is part of a representation, so one that throws would take all it colors.
- `label`, `distance`, `angle` and `dihedral`: a `primitives` node each. Its position is one row or MolQL: a primitive
  takes no word. **A measurement is of one atom each end**: more is an issue that lists them, since the node would
  measure from their middle. The atom is named whole (chain, residue, its name, copy; its number where it is in two
  places), so an update or another frame never shows a number for other atoms: with one missing nothing is drawn. It is
  the document's: not in Measure's list.
- **`carbons`**: the elements' colors, the carbons in one of the page's: Mol\*'s own give carbons the chain's color, a
  stranger to a page's palette.
- **`dihedral(a, b, c, d)`**: a tube a bond and a label in the middle one, "−61°", the sign IUPAC's, measured as it is
  written: MolViewSpec has no primitive for one, so the node says what it is (`custom.molstar_measurement`), for
  `describe()`. Two of its atoms the same, or three on a line, have none: an issue.
- **A label's depth**: MolViewSpec draws it before all of what it names (its radius toward the viewer), so that of a
  whole structure is in front of all of it, at the camera's near plane: ours adds nothing there, or it is cut off. A few
  atoms' is 2 Å before them. No "always in front" for one inside: a depth in Å that clears the structure from every side
  is past the near plane from some; it wants a clamp in the text shaders.
- `size` is a text's height in Å. A measurement's `color` is its lines' and its sector's; its number is in it where it
  reads on the background, else in the ink.
- Measured values are as a page says them, `2.3 Å` and `109°` (`custom.molstar_label_digits`): MolViewSpec's own default
  is two decimals, and stays.
- **`tooltip(text, where)`** is a component of its own with a `tooltip`: more in Mol\*'s tooltip there, in the document.
  A function, or `false`, is of the whole picture and the page's code: told to the mount (`SceneHost.tooltip`), the last
  said counts, taken back with its part, `lost` in a document.
- Text and lines without a color read on `background`, else on either. Text is edged with the background where it is
  given, else with its opposite, and stands in front of the atoms it is of.

## 7. What acts

- **`focus`** is `focus.set`, compared with the page's last, not with what is looked at: a person's stays until the page
  says another. Removed, it is cleared only if it is still the page's. `radius: 0`, and of everything, the camera alone
  moves (`fit.ts`): as near as every atom of the place has room for in the picture, `from` a side, upright by the file's
  axes however it was turned before, or its own. Why not `camera.frame`: a sphere leaves a long structure small in a
  tall picture.
- **Another structure in the place of all there were** is framed (`camera.frame`: seen from the same side): the engine
  frames only what came out of view, and a larger one was cut off. Not with a `focus`, nor where either was laid
  somewhere (they are compared in one place), nor once somebody ran `camera.set` (`camera.reset` ends that), nor after
  an undo.
- **`spin({ speed })`** is the device setting `animate`, turns a second about the screen's axis: set as the page says it
  anew, off at the person's first touch (`SceneHost.touched`) and with `reducedMotion`, given back when it is no longer
  said. A person's own change stays while the page says the same. A document stands still: `lost`.
- **`words`** are added (awaited) before any place is read, wherever they stand, and go with their part. Compared by
  value, a function by itself.

## 8. Written out

`toMVS(view)`: the document last shown (one that was refused is not), the focus a `focus` node, with what a document
cannot say (`lost`): what a focus draws or how near it is, a file by a page's own path. No address in it has a
`user:password@`, and one with an access key is kept: `lost` says either, by the file's name (plugin › Security ›
Redaction: a document is a file given on).

## 9. Where a structure lies

`superpose`, and `translate`, `rotate` and `transform` (MolViewSpec's params): of the structure they are in, beside the
structures of each (`placing.ts`).

- **One place, one matrix**: the superposition, then the transforms in the order written, as one `transform` node of the
  structure. What a person moved is a cell after it: theirs through updates, and it goes on from a new place. Their undo
  ends at the page's.
- **`superpose(onto?, how?, then?)`**: `onto` by the other's `ref`, entry or file (two of one name: an issue with their
  refs); none: the first structure. Beside: each on it, that one stays. The last one counts, one beside over one inside.
  `then` is called with how well they fit (`Superposed`: `text`, all of it in words), and gives parts; another
  `superpose` among them is left out, said.
- **It is placed by the pruned fit** (`fit: 'all'`: by every pair). Why not the panel's default: a page shows what two
  structures share, and one moved domain drags all of it off itself.
- **A fit that says little is a hint**, for it is as the page said: a TM-score below 0.5 by the longer chain, or an RMSD
  over 5 Å with fewer than a third of the pairs within 2 Å. No advice to use TM-align where one is a nucleic acid.
- **Measured by the plugin** (`superposition.measure`: plugin › Tools › Superposition), from the coordinates as loaded,
  never by what is selected; a pair once a view. What differs in an update measures only itself. A slow method
  (TM-align) starts by itself; the old place stays until the new one is known, and the next update ends the wait between
  two pairs.
- A chain of them is multiplied from its end: what lies on a structure goes where the page puts that one, not where a
  person dragged it. A loop is an issue that names it by its refs, and its structures stay as loaded.
- `rotate` is about the structure's own middle, where it is by then: about the origin it would fly off. A `rotation` of
  `transform` keeps MolViewSpec's meaning, the origin, unless `rotation_center` says another.
- A matrix that would stretch or mirror is refused: no molecule is its mirror image. One of rounded numbers (each 0.02
  off at most) is made a turn again before it is written: the engine takes no other, and would refuse the structure.
- What cannot be placed is an issue and stays as loaded, its own transforms still done. A first structure that is not
  there is said once.
- The camera of a `focus` goes where the structure is, a person's move too; `from` is a side of the picture, not of a
  turned structure.
- Not of a `show`: it has a place and options, no parts inside. A part of a structure moved alone is the structure
  twice. No copies yet (`instance`): a label, a focus and a distance would be of every copy at once.

## 10. A part of one's own

`definePart({ name, make, toMVS? })` gives a function of a value (`own.ts`): for what a command does and no part says.
What parts can say needs none of it, a function that returns parts is one.

- `make({ run, signal, structure }, value)` once for each structure it is of, after the picture; again when its value is
  another (data by value, a function by itself), its structure is made anew or it is another definition. Never because
  of the rest of the picture.
- **What its commands made is known** (`changesSince` around each: plugin › Loading › A scene in a page) and goes with
  it, whatever it gives back: refs, a function, nothing. What they changed in what was there goes back value by value
  (`putBack`) where it is still as they left it: one changed since is another's and stays. A value changed on top of
  theirs, a node removed or put elsewhere cannot go back so: only a function puts it right, else an issue as it goes.
- **An undo or a redo can bring back what one made that the page no longer says**: every node any of them ever made is
  known, and one no part holds is removed as the scene is written again (`restored`).
- **A place among a command's args** (`{ chain, residue, atom }`, `{ around, radius }`, a list, also as a target's
  `select`) is given to it as a target in this structure, read as every command reads one (plugin › Targets › A where).
  Why: it is what every other part takes, so an agent writes it here too.
- **Each command is a short group of its own**, by the page's rights, not all of a `make` one: a `make` that waits for
  something holds nobody else's command. A failed one takes back what the `make` did, and is the reason told, before
  what the `make` then threw. What it throws and what throws on its way out are its own issue; the rest of the update
  goes on.
- **Nobody waits for one that does not end**: after `signal` aborts the next update goes on, what it made is taken back,
  and its `run` refuses. The same for a function that takes away.
- The record is the view's, as a focus's is: not in a session.
- The scene's plugin has the features of a document, `Superposition` and `StateTree`: a command of another is refused
  with the `createMount` that brings it, the features it needs too (`NeedsToo`) in it.
- `toMVS` gives nodes of a MolViewSpec `structure`; without it, or where it gives none, the part is named in `lost`.
- **`describe()`** (`Scene.about`, `Scene.beside`) says on a structure's line its `ref`, what it lies on with the fit in
  words and by what, how the page moved it then, and the spin.

## 11. Not here

One control in a page (viewer › Hosts), `view.add`, `on` and `sequence` as parts, colors by rows, morphs.
