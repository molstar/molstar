---
title: Plugin composition
description: 'How a v6 plugin gets its formats, representations, themes and presets, and how to make one with fewer.'
---

In v6 a plugin holds what its spec lists, and nothing else. A new `PluginContext` starts with empty registries: no
formats, representations, themes, presets, selection queries, markdown extensions, drag-and-drop handlers, actions or
animations. They come from the spec's `registry`, and from behaviors that register their own.

What the spec imports is what the bundle contains, so a plugin that lists only what it needs is also a small bundle.

This page is about the engine's plugin. Struct\*'s is composed of features:
[Viewer size](/docs/v6/viewers/viewer-size/).

## The default specs

For the full built-in set, as a v5 plugin had, start from a default spec:

| Spec                    | Module                               | For                     |
| ----------------------- | ------------------------------------ | ----------------------- |
| `DefaultPluginSpec()`   | `@molstar/engine/default-spec`       | a plugin without the UI |
| `DefaultPluginUISpec()` | `@molstar/plugin-ui-v5/default-spec` | the plugin with the UI  |

Both list `DefaultRegistry` and the default behaviors. Both modules also import every built-in transformer and the
PyMOL, VMD and Jmol transpilers. `@molstar/engine/spec` and `@molstar/plugin-ui-v5/spec` hold only the types
(`PluginSpec`, `PluginUISpec`) and the `PluginSpec.Behavior` and `PluginSpec.Action` helpers.

To change a default spec, spread it:

```ts
import { DefaultPluginUISpec } from '@molstar/plugin-ui-v5/default-spec';
import type { PluginUISpec } from '@molstar/plugin-ui-v5/spec';

const base = DefaultPluginUISpec();
const spec: PluginUISpec = {
  ...base,
  layout: { initial: { isExpanded: false, showControls: false } },
};
```

## Registry entries

`PluginSpec.registry` is a list of entries. An entry is a plain object of providers grouped by registry, and the plugin
registers them in order when it initializes:

| Field                                             | Providers                                                                                                                     |
| ------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------- |
| `structure`                                       | `themes` (`color`, `size`), `representations`, `presets` (`hierarchy`, `representation`), `selectionQueries`, `bondProviders` |
| `volume`, `particles`                             | `themes` (`color`, `size`), `representations`                                                                                 |
| `formats`                                         | data format providers                                                                                                         |
| `actions`, `animations`                           | state actions and transformers shown as actions; state animations                                                             |
| `lociLabels`, `markdownExtensions`, `dragAndDrop` | label providers, markdown extensions, drag-and-drop handlers                                                                  |
| `canvas3d`                                        | `effects` (post-processing effects), `passes` (optional render passes)                                                        |
| `kinds`                                           | providers of kinds that extensions define, by the kind's id                                                                   |

The full type is in `@molstar/engine/spec`. An entry holds providers only: no behaviors, no config and no code that runs
when it is registered. Entries do not depend on each other and nothing is resolved for you: each entry lists what it
needs directly. A representation's entry carries its default themes, and a preset's entry the representations it
creates.

The library exports an entry next to each provider:

| Entry                                                       | Module                                                                  |
| ----------------------------------------------------------- | ----------------------------------------------------------------------- |
| `Cartoon`, `BallAndStick`, `Spacefill`, ...                 | `@molstar/engine/registry/structure/<name>`                             |
| `Isosurface`, `DirectVolume`, `Slice`, ...                  | `@molstar/engine/registry/volume/<name>`                                |
| `Mmcif`, `Pdb`, `Sdf`, ...                                  | `@molstar/engine/state/formats/trajectory/<name>`                       |
| `DefaultHierarchyPresetEntry`, ...                          | `@molstar/engine/state/builder/structure/hierarchy-presets/<name>`      |
| `PolymerCartoonPresetEntry`, `BallAndStickPresetEntry`, ... | `@molstar/engine/state/builder/structure/representation-presets/<name>` |

`@molstar/engine/default-registry` exports `DefaultRegistry` and the entries it is made of: `DefaultThemes`,
`DefaultStructureRepresentations`, `DefaultVolumeRepresentations`, `DefaultActions`, `DefaultFormats`, `DefaultBonds`,
`DefaultPresets`, `DefaultSelectionQueries`, `DefaultMarkdownExtensions`, `DefaultDragAndDrop`, `DefaultAnimations`,
`DefaultEffects` and `DefaultPasses`. To replace one part of the defaults, filter it out and add your own:

```ts
import { DefaultAnimations, DefaultRegistry } from '@molstar/engine/default-registry';
import { AnimateModelIndex } from '@molstar/engine/state/animation/built-in/model-index';

const registry = [...DefaultRegistry.filter((e) => e !== DefaultAnimations), { animations: [AnimateModelIndex] }];
```

Registration counts providers by identity. Registering the same provider twice is fine; a different provider under a
name that is already registered is an error, and the plugin lists every conflict before it changes anything.

## A slim plugin

The `slim-plugin` example renders an SDF ligand as ball-and-stick and lists only that. Its bundle leaves out mmCIF, the
volume formats, cartoon, the other presets, the query catalog and the script transpilers:

```ts
import { FocusLoci as CameraFocusLoci } from '@molstar/engine/behavior/dynamic/camera';
import { HighlightLoci, SelectLoci } from '@molstar/engine/behavior/dynamic/representation';
import { PluginConfig } from '@molstar/engine/config';
import { PluginSpec } from '@molstar/engine/spec';
import { DefaultHierarchyPresetEntry } from '@molstar/engine/state/builder/structure/hierarchy-presets/default';
import { BallAndStickPresetEntry } from '@molstar/engine/state/builder/structure/representation-presets/ball-and-stick';
import { Sdf } from '@molstar/engine/state/formats/trajectory/sdf';
import { createPluginUI } from '@molstar/plugin-ui-v5';
import { renderReact18 } from '@molstar/plugin-ui-v5/react18';
import type { PluginUISpec } from '@molstar/plugin-ui-v5/spec';

const spec: PluginUISpec = {
  registry: [Sdf, DefaultHierarchyPresetEntry, BallAndStickPresetEntry],
  behaviors: [
    PluginSpec.Behavior(HighlightLoci),
    PluginSpec.Behavior(SelectLoci),
    PluginSpec.Behavior(CameraFocusLoci),
  ],
  config: [[PluginConfig.Structure.DefaultRepresentationPreset, 'preset-structure-representation-ball-and-stick']],
};

const plugin = await createPluginUI({ target: document.getElementById('app')!, spec, render: renderReact18 });
const data = await plugin.builders.data.download({ url: 'ligand.sdf' }, { state: { isGhost: true } });
const trajectory = await plugin.builders.structure.parseTrajectory(data, 'sdf');
await plugin.builders.structure.hierarchy.applyPreset(trajectory, 'preset-trajectory-default');
```

For a slim plugin with the default UI parts, take them from `@molstar/plugin-ui-v5/default-ui`
(`DefaultPluginUIComponents()`, `DefaultPluginUICustomParamEditors()`): importing `@molstar/plugin-ui-v5/default-spec`
would bring the whole default registry with it.

## Presets and config

Presets are applied by id (`'preset-trajectory-default'`) or by their alias: the built-in presets keep v5's short names
as aliases (`'default'`, `'auto'`, `'all-models'`, `'ball-and-stick'`). A name that resolves to no registered preset
throws. Choices such as the representation preset a format applies after loading are config
(`PluginConfig.Structure.DefaultRepresentationPreset`), not entries.

## Names that are not registered

- **Representations and themes**: a state that names one the plugin does not have (a snapshot, or a direct `apply`) gets
  the registry's default instead, and the plugin logs a warning naming the missing provider.
- **Formats**: `parseTrajectory(data, 'mmcif')` in a plugin without the mmCIF format throws.
- **Transformers** are not entries: they register when their module is imported. Restoring a snapshot checks all of its
  transformer ids first and throws, listing the missing ones, before it changes anything. A custom spec that restores
  snapshots imports the modules it needs, or `@molstar/engine/state/transforms/catalog` for all of them.
- **Script languages**: MolScript is always there; PyMOL, VMD and Jmol work after an import of
  `@molstar/struct-query-language/transpilers/pymol` (or `vmd`, `jmol`, `all`). Using one that was not imported throws.

## Registering at run time

`plugin.register(entry)` registers one entry, or a list, after the plugin is initialized, and returns a function that
removes exactly what it registered:

```ts
import { Pdb } from '@molstar/engine/state/formats/trajectory/pdb';

const unregister = plugin.register(Pdb);
// ...
unregister();
```

A behavior can use it in its `register()` and call the returned function when it is unregistered. Custom properties,
MolScript symbols and transformers are not entries and stay as they were in v5.

## Custom formats

A data format provider needs a `name` in v6. Wrap one in the `DataFormatProvider` helper and list it in an entry:

```ts
import { DataFormatProvider } from '@molstar/engine/state/formats/provider';

export const MyFormatProvider = DataFormatProvider({
  name: 'my-format',
  label: 'My Format',
  description: 'My format',
  stringExtensions: ['myf'],
  // what `parse` and `visuals` apply of your own
  transformers: [ParseMyFormat, ShapeFromMyFormat],
  // parse, visuals, ...
});

const spec = { ...DefaultPluginUISpec(), registry: [...DefaultRegistry, { formats: [MyFormatProvider] }] };
```

`transformers` puts the format's cells into Struct\*'s sessions: without it, a saved one opens as a placeholder, and the
save says so. `lazyDataFormat(declaration, load)` lists a format from the start and loads its reader at the first use.

The Viewer's `customFormats` option keeps its v5 shape (`[name, provider][]`) and is turned into such an entry.
