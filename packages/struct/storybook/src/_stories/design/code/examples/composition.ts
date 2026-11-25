/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The the composition design's code: two specs, ports shared by two plugins, a test's composition, a custom UI over the
// headless plugin, the default viewer with one part replaced, and the app as the composition root. `../api/index.js`
// stands for `@molstar/struct-plugin` (and its `/testing` entry) and `@molstar/struct-viewer`.

import { DefaultAssetManager } from '@molstar/core/util/assets';
import type { ReadonlyState } from '@molstar/core/reactive';
import { domView } from '@molstar/ui/dom';
import {
  type AssetManagerProvider,
  BallAndStickPreset,
  BcifFormat,
  browserStorage,
  Camera,
  CartoonPreset,
  Core,
  Security,
  Settings,
  Component,
  createStructPlugin,
  createStructViewer,
  Data,
  DefaultStructPluginConfig,
  DefaultStructPluginSpec,
  DefaultStructViewerExtensions,
  DefaultStructViewerSpec,
  domCanvasHost,
  domPorts,
  fixtureAssets,
  type LazyStructExtension,
  type Ref,
  lazy,
  MinimalStructPluginSpec,
  MmcifFormat,
  Representation,
  Scene,
  Structure,
  type StructExtension,
  type StructPluginConfigPatch,
  type StructPluginSpec,
} from '../api/index.js';

declare const myCanvasElement: HTMLElement;
declare const el: HTMLElement;
declare function NotesView(): HTMLElement;

export async function exampleTwoSpecs() {
  // @molstar/struct-plugin (headless)
  const plugin = await createStructPlugin(DefaultStructPluginSpec(), {});
  // @molstar/struct-viewer (the default UI)
  const viewer = await createStructViewer(plugin, el, DefaultStructViewerSpec());
  return viewer;
}

export async function examplePorts() {
  // Two viewers on one page sharing one byte cache; the host owns the manager.
  const assets = new DefaultAssetManager();
  const shared: AssetManagerProvider = () => ({ manager: assets, disposeWithPlugin: false });
  const a = await createStructPlugin(DefaultStructPluginSpec(), { assets: shared, persistKey: 'left' });
  const b = await createStructPlugin(DefaultStructPluginSpec(), { assets: shared, persistKey: 'right' });

  // A test: fixtures only, headless.
  const plugin = await createStructPlugin(MinimalStructPluginSpec(), { assets: fixtureAssets('1cbs.bcif') });
  return { a, b, plugin };
}

// Loads mmCIF and BinaryCIF, two presets, no extension, no sequence view, no snapshots, no measurements.
export function MyMinimalSpec(): StructPluginSpec {
  return {
    features: [
      Core, // the target reader with MolScript
      Security, // the read policy: always, right after Core
      Settings, // the settings model: always
      Data.with({ formats: [MmcifFormat, BcifFormat], sources: ['url', 'data'] }),
      Scene,
      Structure.with({ presets: [CartoonPreset, BallAndStickPreset] }),
      Component,
      Representation.with({ types: ['cartoon', 'ball-and-stick'] }),
      Camera,
    ],
  };
}

export async function exampleCustomUi() {
  const plugin = await createStructPlugin(MinimalStructPluginSpec(), domPorts());
  await plugin.attachCanvas(domCanvasHost(myCanvasElement)); // a StructView ('main'), before the first load

  // The host's own list of structures with eyes, no @molstar/struct-viewer.
  const list = document.getElementById('structures');
  plugin.models.scene.roots.subscribe((roots) => {
    const structures = roots.filter((n) => n.kind === 'structure');
    list?.replaceChildren(
      ...structures.map((s) => {
        const row = document.createElement('label');
        const eye = Object.assign(document.createElement('input'), { type: 'checkbox', checked: s.visible });
        eye.onchange = () => plugin.commands.run('scene.set-visibility', { node: s.id, visible: eye.checked });
        row.append(eye, s.label);
        return row;
      }),
    );
  });
  await plugin.api.data.loadEntry({ source: 'pdb', ids: ['1cbs'] });

  // Or keep the default viewer: two parts removed, a host tab added to the one list and shown after Scene.
  const defaults = DefaultStructViewerSpec();
  await createStructViewer(plugin, el, {
    ...defaults,
    overrides: { 'core.tab.snapshots': null, 'core.toolbar.xr': null },
    places: [
      ...defaults.places,
      { place: 'rail-tab', id: 'host.tab.notes', label: 'Notes', icon: 'pencil', view: domView(NotesView) },
    ],
    tabs: ['core.tab.home', 'core.tab.scene', 'host.tab.notes', '...'], // which show, in what order; '...' the rest
  });
}

// --- apps/struct-viewer/src/index.ts (the spec, options and viewer spec come from compose.ts, tested headless) ---

declare function readUrlOptions(search: string): {
  config: StructPluginConfigPatch;
  ui: { embedded: boolean; restore: boolean };
};
declare function runUrlLoads(plugin: Awaited<ReturnType<typeof createStructPlugin>>, search: string): Promise<boolean>;
declare const AnvilStructExtension: StructExtension;
declare const AssemblySymmetryStructExtension: StructExtension;
declare const InteractionsStructExtension: StructExtension;
declare const WwpdbStructExtension: StructExtension;
declare const PdbeStructExtension: StructExtension;
declare const RcsbStructExtension: StructExtension;
declare const BondOrdersStructExtension: StructExtension;
declare const GeoExportStructExtension: StructExtension;
declare const ModelExportStructExtension: StructExtension;
declare const ZenodoStructExtension: StructExtension;
declare const SbNcbrStructExtension: StructExtension;
declare const G3dStructExtension: StructExtension;
declare const CommandLanguageStructExtensionStub: LazyStructExtension;
declare const ModelArchiveStructExtensionStub: LazyStructExtension;
declare const VolsegStructExtensionStub: LazyStructExtension;
declare const KinemageStructExtensionStub: LazyStructExtension;
declare const VideoExportStructExtensionStub: LazyStructExtension;

export async function exampleApp() {
  const urlOptions = readUrlOptions(location.search); // F-URL-2, F-URL-3: invalid values ignored, logged once
  const plugin = await createStructPlugin(
    {
      ...DefaultStructPluginSpec(),
      extensions: [
        AnvilStructExtension,
        AssemblySymmetryStructExtension,
        InteractionsStructExtension,
        WwpdbStructExtension,
        PdbeStructExtension,
        RcsbStructExtension,
        BondOrdersStructExtension,
        GeoExportStructExtension,
        ModelExportStructExtension,
        ZenodoStructExtension,
        SbNcbrStructExtension,
        G3dStructExtension,
        // the five lazy ones (large bundles; the extensions design), measured in the extension host's slice:
        lazy(CommandLanguageStructExtensionStub),
        lazy(ModelArchiveStructExtensionStub),
        lazy(VolsegStructExtensionStub),
        lazy(KinemageStructExtensionStub),
        lazy(VideoExportStructExtensionStub),
      ],
      config: { ...DefaultStructPluginConfig(), ...urlOptions.config },
    },
    {
      ...domPorts(), // the DOM clock, download, canvas host and key scoping
      storage: browserStorage(), // the app keeps settings, keymap, layout; the library does not
      persistKey: 'struct-viewer',
    },
  );
  const app = document.getElementById('app');
  if (!app) return;
  const viewer = await createStructViewer(plugin, app, {
    ...DefaultStructViewerSpec(),
    extensions: DefaultStructViewerExtensions(), // the viewer parts of the same extensions, lazy
    layout: { mode: urlOptions.ui.embedded ? 'embedded' : 'auto' },
  });
  const loadedFromUrl = await runUrlLoads(plugin, location.search); // F-URL-1: after ready, in a fixed order, origin 'url'
  if (!loadedFromUrl && urlOptions.ui.restore) await plugin.commands.run('session.restore-light');
  (window as unknown as { molstar: object }).molstar = { plugin, viewer };
}

// --- Extending the typed surfaces per area ---------------------------------------------------------------------------
// `StructCommandTable` and `StructModels` are extended where each area defines its part, with `declare module`, so a
// package adds its rows without a central list.

declare module '../api/commands.js' {
  interface StructCommandTable {
    'volume.example-slice': { args: { structure: Ref; axis: 'x' | 'y' | 'z' }; result: void };
  }
}
declare module '../api/models.js' {
  interface StructModels {
    readonly exampleSlices: ReadonlyState<readonly Ref[]>;
  }
}
