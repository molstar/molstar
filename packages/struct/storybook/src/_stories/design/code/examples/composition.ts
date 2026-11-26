/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The the composition design's code: two specs, ports shared by two plugins, a test's composition, a custom UI over the
// headless plugin, the default viewer with one part replaced, the app as the composition root, and behaviors (a host's
// added, one replaced by id, one switched off at run time). Imports are the package's; `../api/index.js` holds only what it lacks (the viewer, `loci`, stock formats).

import { DefaultAssetManager } from '@molstar/core/util/assets';
import type { ReadonlyState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { domView } from '@molstar/ui/dom';
import {
  Core,
  createStructPlugin,
  DefaultStructPluginConfig,
  type LazyStructExtension,
  lazy,
  MinimalStructPluginSpec,
  type StructCommand,
  type StructExtension,
  type StructFeature,
  type StructPluginConfigPatch,
  type StructPluginSpec,
} from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { Security, Settings } from '@molstar/struct-plugin/spec-default';
import { Session } from '@molstar/struct-plugin/session/index';
import { fixtureAssets } from '@molstar/struct-plugin/testing';
import { type AssetManagerProvider } from '@molstar/struct-plugin/engine/ports';
import { type BehaviorParams, type Bindings, type StructBehavior } from '@molstar/struct-plugin/behaviors/types';
import { Camera } from '@molstar/struct-plugin/features/camera/index';
import { Component } from '@molstar/struct-plugin/features/component/index';
import { Data } from '@molstar/struct-plugin/features/data/index';
import { type Ref } from '@molstar/struct-plugin/models/scene-types';
import { Look } from '@molstar/struct-plugin/features/look/index';
import { Representation } from '@molstar/struct-plugin/features/representation/index';
import { Scene } from '@molstar/struct-plugin/features/scene/index';
import { Structure } from '@molstar/struct-plugin/features/structure/index';
import {
  BallAndStickPreset,
  BallAndStickRepr,
  BcifFormat,
  browserStorage,
  CartoonPreset,
  CartoonRepr,
  createStructViewer,
  DefaultStructViewerExtensions,
  DefaultStructViewerSpec,
  domCanvasHost,
  domPorts,
  MmcifFormat,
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
      Session, // save, open, clear: the minimal plugin saves a session
      Data.with({ formats: [MmcifFormat, BcifFormat] }),
      Scene,
      Structure,
      Look.with({ presets: [CartoonPreset, BallAndStickPreset] }),
      Component,
      Representation.with({ types: [CartoonRepr, BallAndStickRepr] }),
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

declare module '@molstar/struct-plugin/commands/table' {
  interface StructCommandTable {
    'volume.example-slice': { args: { structure: Ref; axis: 'x' | 'y' | 'z' }; result: void };
  }
}
declare module '@molstar/struct-plugin/commands/types' {
  interface StructModels {
    readonly exampleSlices: ReadonlyState<readonly Ref[]>;
  }
}

// --- Behaviors: a host adding one, replacing one by id, switching one off at run time ------------------------------

declare module '@molstar/struct-plugin/behaviors/types' {
  interface StructBehaviorTable {
    'host.behavior.focus-on-load': { target: string };
  }
}

/** A host's behavior: after a load, focus a target (the ligand by default). Its effect is a command. */
export const FocusOnLoad: StructBehavior<{ target: string }> = {
  id: 'host.behavior.focus-on-load',
  label: 'Focus the ligand after a load',
  params: { target: PD.Text('ligand') },
  triggers: [{ event: 'loaded' }],
  register(ctx, params) {
    let target = params.target;
    ctx.event('loaded', (e) => {
      if (e.made.length) void ctx.run('focus.set', { target });
    });
    return {
      update: (p) => {
        target = p.target;
      },
      unregister: () => {},
    };
  },
};

/** The click bindings replaced by id: a canvas click inspects, nothing else (same id, same params' type). */
export const InspectOnClick: StructBehavior<BehaviorParams<'core.behavior.pointer-bindings'>> = {
  id: 'core.behavior.pointer-bindings',
  label: 'A click inspects',
  params: { table: PD.Value<Bindings>({}) },
  triggers: [{ gesture: 'canvas.click' }],
  explain: () => [{ trigger: 'canvas.click', label: 'Inspect' }], // what Help lists for a click
  register(ctx) {
    ctx.gesture('canvas.click', (g) => {
      if (g.gesture !== 'click' || !g.target) return undefined;
      void ctx.run('my-ext.inspect', { target: g.target });
      return 'my-ext.inspect';
    });
    return { update: () => {}, unregister: () => {} };
  },
};

export async function exampleBehaviors() {
  const plugin = await createStructPlugin({
    ...DefaultStructPluginSpec(),
    overrides: {
      'camera.behavior.frame-on-load': { params: { when: 'every-load' } }, // merged into its defaults
      'focus.behavior.on-switch': null, // removed: never registered, not listed
      'core.behavior.pointer-bindings': InspectOnClick, // replaced in its place
      // @ts-expect-error an unknown id does not compile: overrides are typed by the ids the composition can have.
      'camera.behavior.frame-on-laod': null,
    },
  });

  // A host adds one at run time (owner `host`, listed in Settings › Behaviors), then tunes it.
  await plugin.behaviors.register(FocusOnLoad);
  await plugin.behaviors.update('host.behavior.focus-on-load', { target: 'resn HEM' });

  // Switched off at run time: still listed, its params kept; the person's choice is kept as a preference.
  if (plugin.behaviors.enabled('camera.behavior.frame-on-load'))
    await plugin.behaviors.setEnabled('camera.behavior.frame-on-load', false);

  // A key remap is an update of the keys behavior's table, merged by entry (origin `host`: held for the run only).
  // A person's remap from Help is the same update with origin `person`, kept as a preference.
  await plugin.behaviors.update('core.behavior.keys', { table: { 'camera.reset': 'home' } });

  // @ts-expect-error a behavior's params are typed: `when` is 'first-load' or 'every-load'.
  await plugin.behaviors.update('camera.behavior.frame-on-load', { when: 'never' });

  // What failed, as a host's own list reads it.
  return plugin.models.behaviors.subscribe((list) => console.log(list.filter((b) => b.state === 'failed')));
}

// The look feature narrowed: no engine presets wrapped (the pure catalog only), one preset of the host's beside it.
export function MyLookSpec(): StructPluginSpec {
  const minimal = MinimalStructPluginSpec();
  return {
    ...minimal,
    features: minimal.features.map((f) =>
      'id' in f && f.id === 'look' ? Look.with({ wrapped: false, presets: [CartoonPreset] }) : f,
    ),
  };
}

declare const rederive: (signal: AbortSignal) => Promise<void>;
declare const openAsItsFile: StructCommand;

// A built-in feature's context: work inside every lane run, and a read judged in a narrower scope.
export const Derived: StructFeature = {
  id: 'derived',
  title: 'Derived cells',
  commands: (ctx) => {
    // The commands the plugin runs; a `group` composes others in one history step.
    void ctx.commands.group('Both', async (scope) => scope.run('look.reset'));
    return [openAsItsFile];
  },
  init: (ctx) => {
    // Kept derived in the same transaction and step as the run that moved what it follows; undone with it.
    const off = ctx.runs.finish(rederive);
    // A read judged as the file's, never wider than the run's: an open reads as its file.
    void ctx.runs.narrow({ origin: 'file' }, async () => undefined);
    return off;
  },
};

export function compileProbes() {
  // @ts-expect-error `wrapped` is a boolean: the engine's presets are on or off.
  Look.with({ wrapped: 'no' });
  // @ts-expect-error a step's `label` is text: "Preset: <title>".
  const wrongLabel: ReturnType<StructCommand['run']> = Promise.resolve({ label: 3 });
  // @ts-expect-error `replacesData` is a flag, not a reason.
  const wrongFlag: Pick<StructCommand, 'replacesData'> = { replacesData: 'a step' };
  return { wrongLabel, wrongFlag };
}
