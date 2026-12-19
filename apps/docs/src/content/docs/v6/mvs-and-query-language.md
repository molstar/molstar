---
title: MolViewSpec and the query language
description: 'Writing and validating MolViewSpec with @molstar/mvs-builder, loading it into a plugin with @molstar/mvs, and selecting with @molstar/query-language.'
---

## MolViewSpec

[MolViewSpec](https://molstar.org/mol-view-spec-docs/) (MVS) describes a molecular scene as data: what to load, which
components, how to show them. In v6 it is two packages:

| Package                | What                                                                                            |
| ---------------------- | ----------------------------------------------------------------------------------------------- |
| `@molstar/mvs-builder` | the schema, the builder, MVSJ and MVSX reading and writing, validation; no Mol\* runtime needed |
| `@molstar/mvs`         | loads MVS into a Mol\* plugin                                                                   |

### Writing MVS

`@molstar/mvs-builder` runs anywhere, in Node or a browser, without the plugin:

```ts
import { MVSData } from '@molstar/mvs-builder';

const builder = MVSData.createBuilder();
const structure = builder
  .download({ url: 'https://www.ebi.ac.uk/pdbe/entry-files/1cbs.bcif' })
  .parse({ format: 'bcif' })
  .modelStructure({});
structure.component({ selector: 'polymer' }).representation({ type: 'cartoon' }).color({ color: 'green' });
structure.component({ selector: 'ligand' }).representation({ type: 'ball_and_stick' }).color({ color: '#cc3399' });

const data = builder.getState();
const issues = MVSData.validationIssues(data); // undefined when valid
const mvsj = MVSData.toMVSJ(data);
```

`MVSData.fromMVSJ` reads a document back, and `createMVSX` (`@molstar/mvs-builder/export`) packs a document and its
assets into an MVSX archive.

Selections can also be written in a query language. `@molstar/mvs-builder/molql` compiles MolScript, PyMOL, VMD and Jmol
text into a MolQL expression and checks its syntax and names, without loading the molecular query runtime:

```ts
import { MolScriptBuilder as B, compileScript } from '@molstar/mvs-builder/molql';

structure.component({ selector: { molql: compileScript('pymol', 'chain A') } }).representation({ type: 'cartoon' });
structure.component({ selector: { molql: B.struct.generator.all() } }).representation({ type: 'ball_and_stick' });
```

The package installs two commands:

```sh
npx mvs-validate scene.mvsj         # exits with status 1 when a file has issues
npx mvs-print-schema --markdown     # the MVS tree schema
```

### Loading MVS into a plugin

`@molstar/mvs` loads MVS into a plugin that has the MolViewSpec behavior:

```ts
import { MVSData } from '@molstar/mvs';
import { MolViewSpec } from '@molstar/mvs/behavior';
import { loadMVS } from '@molstar/mvs/load';
import { PluginSpec } from '@molstar/plugin/spec';
import { createPluginUI } from '@molstar/plugin-ui';
import { DefaultPluginUISpec } from '@molstar/plugin-ui/default-spec';
import { renderReact18 } from '@molstar/plugin-ui/react18';

const base = DefaultPluginUISpec();
const plugin = await createPluginUI({
  target: document.getElementById('app')!,
  spec: { ...base, behaviors: [...base.behaviors, PluginSpec.Behavior(MolViewSpec)] },
  render: renderReact18,
});

const response = await fetch('scene.mvsj');
await loadMVS(plugin, MVSData.fromMVSJ(await response.text()), { sourceUrl: response.url });
```

`@molstar/mvs` re-exports `MVSData` and the rest of the builder's root module, so one import serves both. The Viewer has
the behavior already: `viewer.loadMvsFromUrl(url, 'mvsj')` and `viewer.loadMvsData(data, 'mvsx')`.

To render MVS files to images in Node, see [`mvs-render`](/docs/v6/headless/#mvs-render). The
[v5 MolViewSpec page](/docs/v5/extensions/mvs/) covers the format itself.

## The query language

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
