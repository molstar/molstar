---
title: VMD selections
description: "Selecting atoms with VMD's selection language in Mol*: what is read, what each selection gives, and what to write instead of what is not."
---

[Struct\*](/docs/v6/viewers/struct/) reads VMD's selections where you name the language; text alone is
[PyMOL's](/docs/v6/library/pymol-selections/).

```ts
await plugin.commands.run('focus.set', {
  target: { select: { query: 'chain A and resid 45 to 60', language: 'vmd' } },
});
```

In the Console, set to VMD, a selection is written as in VMD (`mol selection {protein and chain A}`).

`resid` and `chain` are the author's, the ones in papers and in PDB files.

## What each one selects

The counts are for PDB entry [1CBS](https://www.rcsb.org/structure/1CBS): one protein chain of 137 residues, a ligand
(REA) and 100 waters, 1,213 atoms in all.

| Selection                                 | What                                                 | Atoms | Residues |
| ----------------------------------------- | ---------------------------------------------------- | ----- | -------- |
| `chain A`                                 | a chain, with its ligands and waters                 | 1213  | 238      |
| `resid 45`                                | a residue by its number                              | 9     | 1        |
| `resid 45 to 60`                          | a range                                              | 129   | 16       |
| `resid 45 46 50 to 52`                    | several                                              | 49    | 5        |
| `chain A and resid 45 to 60`              | both conditions                                      | 129   | 16       |
| `resname LYS ARG`                         | residues by name                                     | 194   | 20       |
| `name CA`                                 | atoms by name                                        | 137   | 137      |
| `name CB CG`                              | several names                                        | 208   | 129      |
| `name "C.*"`                              | a pattern, in double quotes: names that start with C | 707   | 138      |
| `element C`                               | atoms by element                                     | 707   | 138      |
| `index 0 to 9`                            | the first ten atoms: an index is from 0              | 10    | 2        |
| `serial 1 to 10`                          | the same by the numbers in the file                  | 10    | 2        |
| `protein`                                 | residues with a protein's backbone                   | 1091  | 137      |
| `water`                                   | water                                                | 100   | 100      |
| `hetero`                                  | what is neither protein nor nucleic acid             | 122   | 101      |
| `backbone`                                | the backbone                                         | 548   | 137      |
| `helix`                                   | every helix                                          | 169   | 22       |
| `structure H`                             | alpha helices (`G` 3-10, `I` pi)                     | 169   | 22       |
| `structure E`                             | strands                                              | 624   | 75       |
| `coil`                                    | the protein's residues in no helix, strand or turn   | 298   | 40       |
| `beta > 30`                               | atoms with a B-factor over 30                        | 133   | 73       |
| `numbonds > 2`                            | atoms with more than two bonds                       | 376   | 138      |
| `noh`                                     | everything but hydrogen                              | 1213  | 238      |
| `within 5 of resname REA`                 | what is within 5 Å of the ligand, with the ligand    | 98    | 29       |
| `exwithin 5 of resname REA`               | the same, without the ligand                         | 76    | 28       |
| `same residue as within 5 of resname REA` | the whole residues of it                             | 191   | 29       |
| `(chain A and resid 45) or resname REA`   | groups, in parentheses                               | 31    | 2        |
| `water within 5 of protein and name CA`   | waters near the protein's CA atoms (see below)       | 81    | 81       |

Distances are from atom center to atom center.

As in VMD, `within … of` and `same … as` take everything to their right, `and` and `or` included, and so does a word
right before another selection (`water within …`, `protein name CA or name CB`). End them with parentheses. `not` binds
the tightest, then `and`, then `or`.

## Names and VMD's words

VMD's words are lower case, names of atoms, residues and chains are as in the file, mostly upper case. In a list of
values, `CG`, `ALL` and `X` are therefore names, though `cg`, `all` and `x` are words. A name that is spelled as a word
goes in single quotes: `chain 'x'`.

Double quotes are a pattern (a regular expression) over the whole value: `name "C.*"`, `resname "ALA|GLY"`. Single
quotes are text as it is.

A selection saved by name is a word too, where VMD has none of that name: `site and name CA`. After `name` or `chain` it
is a value, as any other.

`same residue as` takes the residues themselves; `same resid as` takes every residue with that number, in any chain.

## When a selection is not read

The error names the word, and what to write:

| You wrote          | Write                               |
| ------------------ | ----------------------------------- |
| `chian A`          | `chain A`                           |
| `residue 45`       | `resid 45`                          |
| `resid 45-60`      | `resid 45 to 60`                    |
| `resid 60 to 45`   | `resid 45 to 60`                    |
| `resid 52A`        | `resid 52 and insertion A`          |
| `resname LYS, ARG` | `resname LYS ARG`                   |
| `resname LYS+ARG`  | `resname LYS ARG`                   |
| `name CA or CB`    | `name CA or name CB`                |
| `ALA`              | `resname ALA`                       |
| `ligand`           | `not (protein or nucleic or water)` |
| `name all`         | `name 'all'`                        |

`residue`, `fragment`, `pfrag` and `nfrag` are numbers VMD gives by itself when it loads a file, so they are not read;
nor are `sequence`, `phi`, `psi`, `user` and `type`.

## Other languages

A word VMD's language does not have [can be added](/docs/v6/library/adding-words/).
[PyMOL](/docs/v6/library/pymol-selections/) is what text is read as when you name no language. Translating a selection
outside a viewer is [`@molstar/struct-query-language`](/docs/v6/library/query-language/)'s job.
