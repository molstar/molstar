/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The the plugin-context design's code mocks: a plugin in Node, then with a canvas; an extension that needs the engine.
// Imports are the package's; `../api/index.js` holds only what it lacks (the viewer, `loci`, stock formats).

import {
  createStructPlugin,
  MinimalStructPluginSpec,
  type StructCommand,
  type StructExtension,
} from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { domCanvasHost } from '../api/index.js';

type PluginRegistryEntry = NonNullable<NonNullable<StructExtension['engine']>['registry']>[number];

declare const canvasElement: HTMLElement;
declare const MyTransform: PluginRegistryEntry;
declare const MyProperty: PluginRegistryEntry;
declare const MyMvsExtension: PluginRegistryEntry;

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
  if (loaded.ok && loaded.result.changed === false) console.log('already loaded: no step');

  // Several runs as one undo step: the group's own `run` passes its lane with its signal and origin; one fails, all
  // are undone.
  const both = await plugin.commands.group(
    'Load and color',
    async ({ run }) => {
      await run('data.load-entry', { ids: ['4hhb'] });
      return run('representation.color', { target: 'ligand', color: 'orange' });
    },
    undefined,
    { origin: 'host' },
  );
  if (!both.ok) console.error(both.code, both.message); // the failing run's outcome; the checkpoint restored

  // The same through the typed API.
  await plugin.api.data.loadEntry({ ids: ['1cbs'] });
  await plugin.api.selection.set({ target: 'ligand' });

  // Read state as values; subscribe through reactive states (a state replays its current value first).
  const stop = plugin.models.selection.summary.subscribe((s) => console.log(s.label));

  // Attach a canvas (browser; `domCanvasHost` is @molstar/struct-viewer's), or an offscreen renderer (Node, for images;
  // `headlessCanvasHost`, imported from `@molstar/struct-plugin/engine/canvas-host`, not the root entry):
  // a view, 'main'. Before the first load until the engine's attach-after-load lands (Lifetime).
  const view = await plugin.attachCanvas(domCanvasHost(canvasElement));
  await plugin.commands.run('camera.reset', { view: view.id }); // `view` optional: the only one in v6
  const png = await view.image({ size: { width: 1920, height: 1080 } });

  // A minimal plugin: loads mmCIF, draws two presets, nothing else.
  const tiny = await createStructPlugin(MinimalStructPluginSpec());

  stop.unsubscribe();
  await plugin.dispose(); // in-flight work stops, then each feature's disposal is awaited
  return { png, tiny };
}

// An extension that needs the engine: registers a transformer and a custom property; its user actions are commands.
export const MyExtension: StructExtension = {
  id: 'my-ext',
  title: 'My extension',
  engine: { registry: [MyTransform, MyProperty] }, // registered and unregistered by the plugin
  engineHook: ({ registrar }) => {
    // only for what has no declarative form
    registrar.registryEntry(MyMvsExtension);
  },
  commands: (_ctx) =>
    [
      /* StructCommand[] */
    ] satisfies StructCommand[],
};
