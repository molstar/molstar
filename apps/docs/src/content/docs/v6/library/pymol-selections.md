---
title: PyMOL selections
description: "Selecting atoms with PyMOL's selection language in Mol*: what is read, what each selection gives, and what to write instead of what is not."
---

In [Struct\*](/docs/v6/viewers/struct/), text that says which atoms you mean is a PyMOL selection: in the command menu,
in a command's `target`, and in `plugin.targets.resolve`. If you know PyMOL, write what you know.

```ts
await plugin.commands.run('focus.set', { target: 'chain A and resi 45-60' });

const { count } = plugin.targets.resolve('organic around 5');
```

Residue numbers (`resi`) and chains (`chain`) are the author's, the ones in papers and in PDB files.

## What each one selects

The counts are for PDB entry [1CBS](https://www.rcsb.org/structure/1CBS): one protein chain of 137 residues, a ligand
(REA) and 100 waters, 1,213 atoms in all.

| Selection                             | What                                                 | Atoms | Residues |
| ------------------------------------- | ---------------------------------------------------- | ----- | -------- |
| `chain A`                             | a chain, with its ligands and waters                 | 1213  | 238      |
| `resi 45`                             | a residue by its number                              | 9     | 1        |
| `resi 45-60`                          | a range                                              | 129   | 16       |
| `resi 45+46+50-52`                    | several                                              | 49    | 5        |
| `chain A and resi 45-60`              | both conditions                                      | 129   | 16       |
| `A/45/CA`                             | chain, residue and atom, the short way               | 1     | 1        |
| `/1cbs//A/45/CA`                      | the same in an entry, by its name in any case        | 1     | 1        |
| `A/LYS/CA`                            | residues by name, in the short way                   | 13    | 13       |
| `resn LYS+ARG`                        | residues by name, in any case                        | 194   | 20       |
| `name CA`                             | atoms by name                                        | 137   | 137      |
| `name C*`                             | names that start with C                              | 707   | 138      |
| `elem C`                              | atoms by element                                     | 707   | 138      |
| `polymer`                             | protein and nucleic acids                            | 1091  | 137      |
| `organic`                             | ligands                                              | 22    | 1        |
| `solvent`                             | water                                                | 100   | 100      |
| `backbone`                            | the backbone                                         | 549   | 137      |
| `ss H`                                | the helices (`ss S` the sheets, `ss L` the loops)    | 169   | 22       |
| `b > 30`                              | atoms with a B-factor over 30                        | 133   | 73       |
| `not water`                           | everything but the water                             | 1113  | 138      |
| `organic around 5`                    | what is within 5 Å of the ligand, without the ligand | 76    | 28       |
| `organic expand 5`                    | the same, with the ligand                            | 98    | 29       |
| `polymer within 5 of organic`         | the protein's atoms within 5 Å of the ligand         | 68    | 20       |
| `organic around 5 and polymer`        | the same: what is near, then the condition after it  | 68    | 20       |
| `(chain A and resi 45) or (resn REA)` | groups, in parentheses                               | 31    | 2        |
| `1cbs and chain A`                    | in one entry, by its name, when several are loaded   | 1213  | 238      |

The short way has five fields: entry, segment, chain, residue, atom; an empty one is any. After a slash they are read
from the entry on (`/1cbs//A` is its chain A), without one from the atom back (`A/45/CA`): `1cbs//A`, with no slash
before it, asks for atoms named A in a chain 1cbs, and selects nothing, as in PyMOL.

As in PyMOL, `not` binds the tightest, then `and`, then `or`; `around`, `expand` and `within` come after them
(`chain A and organic around 5` is what is near both), `byres` and `bychain` last.

Distances are from atom center to atom center. `byres (…)` takes the whole residues of a selection and `bychain (…)` the
whole chains. The words of Struct\*'s own targets that need nothing computed (`protein`, `water`, `ligand`) work inside
a selection too, as do the names you gave your selections.

## When a selection is not read

The error says where, and what to write:

| You wrote           | Write                     |
| ------------------- | ------------------------- |
| `chain A resi 45`   | `chain A and resi 45`     |
| `chain A, resi 45`  | `chain A and resi 45`     |
| `resi > 45`         | `resi 46-9999`            |
| `resi 60-45`        | `resi 45-60`              |
| `helix and name CA` | `ss H and name CA`        |
| `first name CA`     | the residue by its number |
| `bymol organic`     | `bychain organic`         |

## A word it does not have

[Add it](/docs/v6/library/adding-words/): a name for a selection (`pocket`), or a value for each residue
(`conservation > 0.8`).

## Other languages

MolScript, [VMD](/docs/v6/library/vmd-selections/) and Jmol are read when you name the language:

```ts
plugin.targets.resolve({ select: { query: 'chain A and resid 45 to 60', language: 'vmd' } });
```

Translating a selection outside a viewer is [`@molstar/struct-query-language`](/docs/v6/library/query-language/)'s job.
