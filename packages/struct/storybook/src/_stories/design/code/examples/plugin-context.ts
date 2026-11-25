/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The the plugin-context design's code mocks: a plugin in Node, then with a canvas; an extension that needs the engine.
// `../api/index.js` stands for `@molstar/struct-plugin` and `@molstar/struct-viewer`.

import {
  createStructPlugin,
  DefaultStructPluginSpec,
  domCanvasHost,
  MinimalStructPluginSpec,
  type MvsLoadingExtension,
  type PluginRegistryEntry,
  type StructCommand,
  type StructExtension,
} from '../api/index.js';

declare const canvasElement: HTMLElement;
declare const MyTransform: PluginRegistryEntry;
declare const MyProperty: PluginRegistryEntry;
declare const MyMvsExtension: MvsLoadingExtension;

export async function examplePluginInNode() {
  // A full plugin in Node: no canvas, everything through commands; the defaults are Node-safe.
  const plugin = await createStructPlugin(DefaultStructPluginSpec());
  await plugin.commands.run('data.load-entry', { ids: ['1cbs'], source: 'pdb' });
  await plugin.settle();
  plugin.models.scene.roots.value.filter((n) => n.kind === 'structure').length; // 1

  // `run` is typed by the command table: a missing required arg is a compile error, the result the command's own.
  // @ts-expect-error `data.load-entry` needs its args.
  await plugin.commands.run('data.load-entry');
  const loaded = await plugin.commands.run('data.load-entry', { ids: ['1ema'] });
  if (loaded.ok) loaded.value?.structures; // a `LoadResult`, not `unknown`

  // The same through the typed API.
  await plugin.api.data.loadEntry({ ids: ['1cbs'] });
  await plugin.api.selection.set({ target: 'ligand' });

  // Read state as values; subscribe through reactive states (a state replays its current value first).
  const stop = plugin.models.selection.summary.subscribe((s) => console.log(s.label));

  // Attach a canvas (browser; `domCanvasHost` is @molstar/struct-viewer's), or an offscreen renderer (Node, for images):
  // a view, 'main'. Before the first load until the engine's attach-after-load lands (Lifetime).
  const view = await plugin.attachCanvas(domCanvasHost(canvasElement));
  await plugin.commands.run('camera.reset', { view: view.id }); // `view` optional: the only one in v6
  const png = await view.image({ size: { width: 1920, height: 1080 } });

  // A minimal plugin: loads mmCIF, draws two presets, nothing else.
  const tiny = await createStructPlugin(MinimalStructPluginSpec());

  stop.unsubscribe();
  plugin.dispose();
  return { png, tiny };
}

// An extension that needs the engine: registers a transformer and a custom property; its user actions are commands.
export const MyExtension: StructExtension = {
  id: 'my-ext',
  title: 'My extension',
  engine: { registry: [MyTransform, MyProperty] }, // registered and unregistered by the plugin
  engineHook: ({ registrar }) => {
    // only for what has no declarative form
    registrar.mvsExtension(MyMvsExtension);
  },
  commands: (_ctx) =>
    [
      /* StructCommand[] */
    ] satisfies StructCommand[],
};
