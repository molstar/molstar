---
title: Query language
description: 'MolQL and @molstar/query-language: the builder, the MolScript parser, and the PyMOL, VMD and Jmol transpilers.'
---

`@molstar/query-language` holds MolQL, Mol\*'s query language as data: the builder, the symbol tables, the MolScript
parser, and the PyMOL, VMD and Jmol transpilers. It does not depend on the molecular model, so it can check and
translate queries on its own.

| Module                                                  | What                                                             |
| ------------------------------------------------------- | ---------------------------------------------------------------- |
| `@molstar/query-language/language/builder`              | `MolScriptBuilder`, for writing expressions in code              |
| `@molstar/query-language/compile`                       | `compileScript(language, text)`: text to a checked expression    |
| `@molstar/query-language/language/validation`           | `expressionValidationIssues`, checking an expression's names     |
| `@molstar/query-language/transpilers/<lang>/parser`     | one language's transpiler, without the others                    |
| `@molstar/query-language/transpilers/<lang>`, `.../all` | enables a language in the plugin (an import for its side effect) |

```ts
import { compileScript } from '@molstar/query-language/compile';

const expression = compileScript('vmd', 'within 5 of name FE');
```

Running a query against a structure is the model's job. `Script` from `@molstar/model/script/script` turns a script into
a query, and `Script.getStructureSelection` evaluates an expression on a structure:

```ts
import '@molstar/query-language/transpilers/pymol';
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
imported. The default specs and the Viewer import `@molstar/query-language/transpilers/all`; a custom spec imports the
languages it wants, and `Script.getAvailableLanguages()` lists them.
