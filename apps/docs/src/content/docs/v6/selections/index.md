---
title: Selections and commands
description: "Saying which atoms you mean in Mol*, in PyMOL's, VMD's or ChimeraX's words or in code: which to use where, and where each is described."
---

Write selections in the language you know. Text on its own is read as PyMOL's; another language is named.

| You have                                       | Read                                                                    |
| ---------------------------------------------- | ----------------------------------------------------------------------- |
| no language yet, or PyMOL's                    | [PyMOL](/docs/v6/selections/pymol/): `chain A and resi 45-60`           |
| VMD's                                          | [VMD](/docs/v6/selections/vmd/): `chain A and resid 45 to 60`           |
| ChimeraX's, its commands or a `.cxc` script    | [ChimeraX](/docs/v6/selections/chimerax/): `/A:45-60`                   |
| a word none of them has, or scores of your own | [Adding words](/docs/v6/selections/adding-words/): `conservation > 0.8` |
| a query your code puts together, or no viewer  | [Query languages in code](/docs/v6/selections/query-language/): MolQL   |

Each language's page lists what is read, how many atoms each example selects, and what to write instead of what is not
read. For a picture in a page made from commands, see
[Embedding Struct\*](/docs/v6/viewers/embedding-struct/#a-picture-in-pymols-vmds-or-chimeraxs-commands).
