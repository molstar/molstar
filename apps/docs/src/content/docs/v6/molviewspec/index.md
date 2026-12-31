---
title: MolViewSpec
description: 'Write and validate MolViewSpec with @molstar/mvs-builder, and load it into a plugin with @molstar/mvs.'
---

[MolViewSpec](https://molstar.org/mol-view-spec-docs/) (MVS) describes a molecular scene as data: what to load, which
components, how to show them. In v6 it is two packages:

| Package                | What                                                                                            |
| ---------------------- | ----------------------------------------------------------------------------------------------- |
| `@molstar/mvs-builder` | the schema, the builder, MVSJ and MVSX reading and writing, validation; no Mol\* runtime needed |
| `@molstar/mvs`         | loads MVS into a Mol\* plugin                                                                   |

## Writing MVS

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
assets into an MVSX archive. `documentAddresses(data)` lists every file that a document reads, those of its texts too.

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

## Loading MVS into a plugin

`@molstar/mvs` loads MVS into a plugin that has the MolViewSpec behavior:

```ts
import { MVSData } from '@molstar/mvs';
import { MolViewSpec } from '@molstar/mvs/behavior';
import { loadMVS } from '@molstar/mvs/load';
import { PluginSpec } from '@molstar/engine/spec';
import { createPluginUI } from '@molstar/plugin-ui-v5';
import { DefaultPluginUISpec } from '@molstar/plugin-ui-v5/default-spec';
import { renderReact18 } from '@molstar/plugin-ui-v5/react18';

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

To render MVS files to images in Node, see [`mvs-render`](/docs/v6/tools/command-line/#mvs-render). The
[v5 MolViewSpec page](/docs/v5/extensions/mvs/) covers the format itself.
