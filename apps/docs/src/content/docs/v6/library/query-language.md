---
title: Structure query languages
description: 'MolQL and @molstar/struct-query-language: the builder, the MolScript parser, and the PyMOL, VMD and Jmol transpilers.'
---

`@molstar/struct-query-language` holds the structure query languages: MolQL, Mol\*'s query language as data (the
builder, the symbol tables, the MolScript parser), and the PyMOL, VMD and Jmol transpilers into it. Sequences have their
own, SeqQL, in [Seq\*](/docs/v6/viewers/seq/).

It lives with Struct\*, the structure module, but it is a library, not part of the beta: it depends only on
`@molstar/core`, and `@molstar/model` runs its queries over structures. So it can check and translate queries on its
own, and [MolViewSpec's builder](/docs/v6/library/molviewspec/) uses it without the rest of Mol\*.

| Module                                                         | What                                                             |
| -------------------------------------------------------------- | ---------------------------------------------------------------- |
| `@molstar/struct-query-language/language/builder`              | `MolScriptBuilder`, for writing expressions in code              |
| `@molstar/struct-query-language/compile`                       | `compileScript(language, text)`: text to a checked expression    |
| `@molstar/struct-query-language/language/validation`           | `expressionValidationIssues`, checking an expression's names     |
| `@molstar/struct-query-language/transpilers/<lang>/parser`     | one language's transpiler, without the others                    |
| `@molstar/struct-query-language/transpilers/<lang>`, `.../all` | enables a language in the plugin (an import for its side effect) |

```ts
import { compileScript } from '@molstar/struct-query-language/compile';

const expression = compileScript('vmd', 'within 5 of name FE');
```

Running a query against a structure is the model's job. `Script` from `@molstar/model/script/script` turns a script into
a query, and `Script.getStructureSelection` evaluates an expression on a structure:

```ts
import '@molstar/struct-query-language/transpilers/pymol';
import { Script } from '@molstar/model/script/script';
import { StructureSelection } from '@molstar/model/model/structure';

const selection = Script.getStructureSelection(
  (Q) => Q.struct.generator.atomGroups({ 'chain-test': Q.core.rel.eq([Q.ammp('label_asym_id'), 'A']) }),
  structure,
);
const loci = StructureSelection.toLociWithSourceUnits(selection);

const pymolLoci = Script.toLoci(Script('chain A and resn HEM', 'pymol'), structure);
```

In a plugin, MolScript is always available, and the other languages are available after their transpiler module is
imported. The default specs and the Viewer import `@molstar/struct-query-language/transpilers/all`; a custom spec
imports the languages it wants, and `Script.getAvailableLanguages()` lists them.
