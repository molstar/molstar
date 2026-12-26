---
title: ChimeraX selections
description: "Selecting atoms with UCSF ChimeraX's atom specifications in Mol*: what is read, what each selection gives, and what to write instead of what is not."
---

[Struct\*](/docs/v6/viewers/struct/) reads ChimeraX's selections after `chimerax:`; text alone is
[PyMOL's](/docs/v6/library/pymol-selections/).

```ts
await plugin.commands.run('focus.set', { target: 'chimerax: /A:45-60' });
```

In a target that names its language it is `{ select: { query: '/A:45-60', language: 'chimerax' } }`. To read every text
as ChimeraX's, set `config.targets.defaultLanguage` to `'chimerax'`. In the Console a PyMOL or VMD command takes one as
its selection, in quotes for PyMOL (a `#` or a comma would end it): `show sticks, "chimerax: ligand :<5"`.
[ChimeraX's own commands](#commands) are read there too.

A text is of one language: `chimerax:` is at its start, never in the middle of a PyMOL selection.

They are read by ChimeraX's documentation, and counted against the atoms in the files. They have not been compared with
the program.

## What each one selects

`/` is a chain, `:` a residue, `@` an atom, and `#` a structure by its number. The counts are for PDB entry
[1CBS](https://www.rcsb.org/structure/1CBS): one protein chain of 137 residues, a ligand (REA) and 100 waters, 1,213
atoms in all. They are of the file's coordinates, as ChimeraX opens an entry; Struct\* opens its first assembly, so an
entry with several copies in it gives as many times more.

| Selection              | What                                               | Atoms | Residues |
| ---------------------- | -------------------------------------------------- | ----- | -------- |
| `/A`                   | a chain, with its ligands and waters               | 1213  | 238      |
| `:45`                  | a residue by its number                            | 9     | 1        |
| `:45-60`               | a range                                            | 129   | 16       |
| `:45,46,50-52`         | several                                            | 49    | 5        |
| `:100-end`             | from a number to the last                          | 422   | 139      |
| `/A:45-60`             | in one chain                                       | 129   | 16       |
| `:LYS,ARG`             | residues by name                                   | 194   | 20       |
| `@CA`                  | atoms by name                                      | 137   | 137      |
| `@CB,CG`               | several names                                      | 208   | 129      |
| `@C*`                  | names that start with C                            | 707   | 138      |
| `:12:14@CA`            | residue 12, and CA of 14 (see below)               | 7     | 2        |
| `C`                    | atoms by element, spelled as in the periodic table | 707   | 138      |
| `protein`              | the protein                                        | 1091  | 137      |
| `solvent`              | water                                              | 100   | 100      |
| `ligand`               | ligands                                            | 22    | 1        |
| `backbone`             | the backbone                                       | 549   | 137      |
| `sidechain`            | side chains, with CA                               | 679   | 137      |
| `sideonly`             | side chains, without it                            | 542   | 129      |
| `helix`                | every helix                                        | 169   | 22       |
| `strand`               | strands                                            | 624   | 75       |
| `coil`                 | the protein's residues in neither                  | 298   | 40       |
| `@@bfactor>30`         | atoms with a B-factor over 30                      | 133   | 73       |
| `::num_atoms>=10`      | residues by a value                                | 230   | 19       |
| `ligand :<5`           | whole residues within 5 Å of the ligand, with it   | 191   | 29       |
| `ligand @<4`           | atoms within 4 Å of the ligand, with it            | 46    | 20       |
| `ligand :<5 & protein` | of those, the protein's                            | 161   | 20       |
| `protein & ~backbone`  | without the backbone                               | 542   | 129      |
| `:45 \| ligand`        | either                                             | 31    | 2        |

A symbol narrows what is before it, up to the next one of the same or a higher level: `/A:12:14@CA` is all of residue 12
and one atom of 14. Commas list values of one symbol.

A distance binds the tightest, then `~`, then `&`, then `|`: `~ligand :<5` is what is not near the ligand. Use
parentheses for another order. A distance does not reach from one structure into another.

A chain or a residue is all of its copies: `/A:5` in an assembly of two is residue 5 twice. A number is every residue
that has it: `:52` takes 52A too, where a file has insertion codes.

`ions` are single atoms that are neither polymer nor water, noble gases aside.

Chains, residues and atoms are in any case. Where a file has a chain `A` and a chain `a`, the case counts. Numbers and
chains are the author's, the ones in papers and in PDB files.

## Structures by number

Structures are numbered from 1 in the order they are loaded. A number stays with its structure: remove `#1`, and `#2` is
still `#2`; the next one loaded is `#3`. When nothing is left, numbers start from 1 again. Undo and a saved session give
the numbers back. A structure made again (another assembly, a preset) keeps its number.

- `#1/A` is chain A of the first; `#1,2` and `#1-3` are several; `~#1` is every other structure.
- `#1.2` is the second structure of an entry opened as one for each of its models, and keeps that number when it is set
  to show another model. In an entry open with its models together, it is model 2.
- In code, `plugin.models.scene.numberOf(ref)` is a structure's number, a text: `'1'`, `'1.2'`. A number that nothing
  has is an error that lists the ones there are.
- The Scene panel shows the numbers when several structures are open, or while the Console or the plugin reads
  ChimeraX's text; a structure's menu copies its number. `scene.describe` always says it.

What you draw with a number is kept as the atoms it was, so it does not change when numbers do.

A page made of parts (`structure('1cbs', …)`) refuses numbers: it would draw another picture after another page. Write
the selection inside its structure, without one.

`sel` is what is selected; with nothing selected, a command says so.

## Names

A selection saved by name, in the viewer, by `selection.save-named` or in the Console, is a word here: `near & protein`.
It is the atoms it was saved with, each in its own structure; a structure opened later is not in it. A session keeps it.

## Commands

The Console, the command menu (`chimerax show ligand`) and `script.run` read ChimeraX's commands, and a `.cxc` script
opens in the Console:

```ts
await plugin.commands.run('script.run', {
  dialect: 'chimerax',
  source: 'open 1cbs; hide solvent; style ligand stick; color ligand orange; color ligand byhetero; view ligand',
});
```

They come with
[`@molstar/command-language-extension`](https://github.com/molstar/molstar/tree/master/packages/extensions/command-language).
They are in beta: written from ChimeraX's documentation, not yet compared with the program.

These are read, whole or cut short; `help` lists them:

| For                | Commands                                                                              |
| ------------------ | ------------------------------------------------------------------------------------- |
| structures         | `open`, `close`, `delete`, `sym`, `matchmaker` (`mmaker`)                             |
| what is drawn      | `show`, `hide`, `style`, `cartoon`, `surface`, `~surface`                             |
| colors             | `color` (also `bychain`, `byhetero`, `bymodel`, `bfactor`), `rainbow`, `transparency` |
| atoms and names    | `select`, `name`, `label`, `~label`, `distance`, `angle`, `torsion`                   |
| the view, an image | `view`, `turn`, `zoom`, `camera`, `set bgColor`, `save`                               |
| steps              | `undo`, `redo`                                                                        |

- `open 1cbs` shows the first assembly, as Struct\* does everywhere; ChimeraX shows the file's coordinates, which is
  `open 1cbs coordinates` here.
- `matchmaker #2 to #1` pairs the two chains that align best and leaves out pairs over 2 Å apart in rounds, as ChimeraX
  does; the line says both numbers, `RMSD 0.42 Å over 193 of 196, 0.97 Å over all`.
- `lighting`, `silhouettes` and others that only adorn are passed over with a warning. A command that would leave
  another picture than you asked for stops the script before anything runs, and says what to write instead.
- `save fig.png width 2000` makes the image of the view as it is at that line; the height follows the view's shape. A
  browser downloads it once the whole script ran; the run's `files` hold it too. A script from a link saves nothing.
- A note after a command needs a `;`: `color #1 red ; # the first`. Without it `#` is a model, as in ChimeraX.
- `name site ligand :<5` keeps the atoms there are now; ChimeraX looks again at each use.
- `delete` takes whole chains and structures. For a part of a chain: `hide /A:10-20 atoms,cartoons`.
- A name is one word in any case (`Site` is `site`), and not one ChimeraX reads already (`c`, `red`, `ligand`).
- `color bychain` and the other colorings replace the colors given to those atoms before, as in ChimeraX.
- `save fig.jpg` needs a browser: Node makes `.png` alone and says so.
- `#1.2` needs the file's models open each as a structure: Hierarchy preset, All Models, in the Scene panel's Source.

## When a selection is not read

The error names the word, and what to write:

| You wrote            | Write              |
| -------------------- | ------------------ |
| `A:45`               | `/A:45`            |
| `chain A`            | `/A`               |
| `45`                 | `:45`              |
| `LYS`                | `:LYS`             |
| `:LYS+ARG`           | `:LYS,ARG`         |
| `protein and ligand` | `protein & ligand` |
| `sheet`              | `strand`           |
| `c`                  | `C`                |
| `within 5 of ligand` | `ligand :<5`       |

Bonds (`hbonds`, `=`), functional groups (`aromatic-ring`), atom types (`C3`) and a number for a surface or a map
(`#1.1`) are not read.

Mol\*'s own words are read too where ChimeraX has none: `polymer`, `water`, `ion`, `lipid`, `branched`, `ring`, `trace`.
They mean what they mean in any [target](/docs/v6/viewers/struct/), and ChimeraX does not have them.

`solvent` is water only, and a polymer of fewer than ten residues is a `ligand`; ChimeraX decides both in more ways.

## Other languages

A word ChimeraX's language does not have [can be added](/docs/v6/library/adding-words/); a value for each residue is
written `::conservation>0.8`. A MolViewSpec document holds no ChimeraX text: give it the compiled selection,
[`compileScript('chimerax', …)`](/docs/v6/library/query-language/).
