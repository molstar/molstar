/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The scene's tests over `testStructPlugin()`: the minimal spec (the scene's features), the engine
// reached through the plugin's internals, a run whose failure throws its code (to assert with `rejects`).

import { readFileSync } from 'node:fs';
import type { CommandResult } from '@molstar/ui/commands/types';
import type { PluginContext } from '@molstar/engine/context';
import { definitionOf } from '../../commands/adapter.js';
import type { StructCommand, StructModels } from '../../commands/types.js';
import type { StructPluginConfigPatch } from '../../config.js';
import { cif1cbs } from '../../engine/_test/fixture.js';
import type { StructPluginInternals } from '../../plugin.js';
import type { StructFeature } from '../../spec.js';
import { Canvas } from '../../features/canvas/index.js';
import { AllCanvasParts } from '../../features/canvas/parts/all.js';
import { MinimalStructPluginSpec } from '../../spec-minimal.js';
import { type ManualClock, testStructPlugin } from '../../testing.js';
import type { AssetManagerProvider } from '../../engine/ports.js';

/** The features these tests compose: the minimal spec's (the scene's). */
export function sceneFeatures(): StructFeature[] {
  // the canvas with every part: what these tests' looks and images draw with
  const canvas = Canvas.with({ parts: AllCanvasParts });
  return (MinimalStructPluginSpec().features as StructFeature[]).map((f) => (f.id === 'canvas' ? canvas : f));
}

export interface SceneTestPlugin {
  readonly plugin: StructPluginInternals;
  readonly engine: PluginContext;
  readonly models: StructModels;
  /** A command's Struct* definition by id. */
  command(id: string): StructCommand | undefined;
  /** A run: its result with `data` its value; a failure throws an error with the specific code (or the run's). */
  run<R = unknown>(id: string, args?: object): Promise<CommandResult & { data?: R }>;
  settle(): Promise<void>;
  dispose(): Promise<void>;
}

export async function sceneTestPlugin(
  options: {
    features?: readonly StructFeature[];
    config?: StructPluginConfigPatch;
    clock?: ManualClock;
    /** The assets port; default the fixtures'. */
    assets?: AssetManagerProvider;
  } = {},
): Promise<SceneTestPlugin> {
  const plugin = (await testStructPlugin({
    features: [...(options.features ?? sceneFeatures())],
    replace: true,
    ...(options.config ? { config: options.config } : {}),
    ...(options.clock ? { clock: options.clock } : {}),
    ...(options.assets ? { assets: options.assets } : {}),
  })) as StructPluginInternals;
  return {
    plugin,
    engine: plugin.host.engine,
    models: plugin.models,
    command(id) {
      const def = plugin.commands.commands.value.find((c) => c.id === id);
      return def && definitionOf(def);
    },
    async run<R>(id: string, args: object = {}) {
      const r = await plugin.commands.run(id, args);
      await plugin.settle({ frames: false });
      if (!r.ok) {
        throw Object.assign(new Error(r.message), {
          code: r.detail?.code ?? r.code,
          run: r.code,
          data: r.detail?.data,
          field: r.field,
        });
      }
      return { ...r.result, data: r.value as R };
    },
    async settle() {
      await plugin.settle({ frames: false });
    },
    dispose: () => plugin.dispose(),
  };
}

const cifs = new Map<string, string>();
/** An mmCIF of the repository's examples (`data/examples`). */
export function exampleCif(name: string) {
  let cif = cifs.get(name);
  if (!cif) {
    cif = readFileSync(new URL(`../../../../../../data/examples/${name}`, import.meta.url), 'utf8');
    cifs.set(name, cif);
  }
  return cif;
}

/** An mmCIF loaded as the engine's builders load it (1CBS by default): its structure, polymer component, cartoon. */
export async function load1cbs(engine: PluginContext, label = '1cbs', cif = cif1cbs()) {
  const data = await engine.builders.data.rawData({ data: cif, label });
  const trajectory = await engine.builders.structure.parseTrajectory(data, 'mmcif');
  const model = await engine.builders.structure.createModel(trajectory);
  const structure = await engine.builders.structure.createStructure(model);
  const polymer = await engine.builders.structure.tryCreateComponentStatic(structure, 'polymer');
  if (!polymer) throw new Error('no polymer component');
  const cartoon = await engine.builders.structure.representation.addRepresentation(polymer, { type: 'cartoon' });
  return { data: data.ref, model: model.ref, structure: structure.ref, polymer: polymer.ref, cartoon: cartoon.ref };
}

/** Everything loaded removed: each test of a file starts from an empty scene (the files run shuffled too). */
export async function clearScene(engine: PluginContext) {
  const state = engine.state.data;
  const b = engine.build();
  for (const ref of state.tree.children.get(state.tree.root.ref)?.values() ?? []) b.delete(ref);
  await b.commit();
}
