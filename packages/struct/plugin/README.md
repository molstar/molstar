# @molstar/struct-plugin

Molecular structures without a UI: load, select, color, measure and superpose, in a page or in Node.

```js
import fs from 'node:fs';
import { createStructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';

const plugin = await createStructPlugin(DefaultStructPluginSpec());
const { ok, message } = await plugin.commands.run('data.load-files', {
  files: [{ name: '1cbs.bcif', bytes: fs.readFileSync('1cbs.bcif') }],
});
if (!ok) throw new Error(message);
const site = plugin.targets.resolve('byres (polymer within 4 of ligand)');
console.log(site.count); // { atoms: 122, residues: 15, chains: 1 }
await plugin.dispose();
```

Struct*'s headless plugin, built on `@molstar/engine`'s `PluginContext`: ports, models, commands and features, composed
from an explicit spec. Main entries are `@molstar/struct-plugin` (`createStructPlugin`, the minimal spec),
`@molstar/struct-plugin/default` (the default spec and optional features) and `@molstar/struct-plugin/loci`. For app
authors and for Node scripts that drive a structure plugin without a UI. In a page, start with
`@molstar/struct-viewer/canvas`, which makes the plugin and its canvas in one call.

## You need this, use that

| You need                                                    | Use                                                                                                                                                                               |
| ----------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| what a selection's text selects                             | `plugin.targets.resolve('chain A and resi 45-60')`                                                                                                                                |
| the same in ChimeraX's words, or VMD's                      | `plugin.targets.resolve('chimerax: /A:45-60')`, `'vmd: …'`                                                                                                                        |
| a structure's number in them (`#1`)                         | `plugin.models.scene.numberOf(ref)`                                                                                                                                               |
| a name for a selection, a value for each residue, a command | `await plugin.targets.addWords('page', [{ name, about, select }])`; `words` in an extension                                                                                       |
| what was clicked, as plain data                             | `plugin.on('click', (e) => e.place())`: the author's numbers and a MolViewSpec selector                                                                                           |
| such a place, what is around it, MolQL, or a list of those  | a command's target as it is: `{ chain: 'A', residue: 111 }`, `{ around: 'ligand', radius: 5 }`                                                                                    |
| one slider, one color input: a value of the scene by a name | `plugin.value('density', 'isovalue')`, `plugin.value('ligand', 'color')`                                                                                                          |
| the settings kept between visits, or more, or less          | a `storage` and `config.persist.keep` ([what is kept](https://molstar.org/docs/v6/viewers/struct/#what-the-browser-keeps))                                                        |
| a described scene in a page                                 | `mount` of `@molstar/struct-viewer/mount`                                                                                                                                         |
| genome rings, contact maps, alignments in the sequence band | `Sequence.with({ parts: [RingsPart] })`, or `AllLazySequenceParts`; the parts are in `features/sequence/parts/` ([Viewer size](https://molstar.org/docs/v6/viewers/viewer-size/)) |

[Adding words](https://molstar.org/docs/v6/selections/adding-words/) has each form with an example.

## Entries without a contract

These are exported for `@molstar/struct-viewer` and the extensions of this repository, and may change in any release:
`events/bindings`, `extensions/places`, `features/canvas/{backend,device,helper-place,look,look-params,model,request}`,
`features/keys/remap`, `features/look/themes`, `features/sequence`, `features/sequence/clicks`,
`features/{measurement,state-tree,superposition,tools,trajectory}`, `features/snapshots/links`,
`models/{look-config,overlay}`, `persistence/{storage,stores}`, `session/ref-id`. Build on the others.

## Install

```sh
npm install @molstar/struct-plugin@dev
```

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/struct/plugin>
- Licence: MIT
