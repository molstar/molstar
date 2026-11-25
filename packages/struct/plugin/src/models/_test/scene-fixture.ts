/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The scene features composed over the engine host, for these tests until the plugin's test composition takes them:
// the models made, the commands by id, each run with its own signal; settle waits for the scene's lazy work too.

import { readFileSync } from 'node:fs';
import type { PluginContext } from '@molstar/plugin/context';
import { createEngineHost, type EngineHost } from '../../engine/host.js';
import { cif1cbs } from '../../engine/_test/fixture.js';
import { CameraFeature } from '../../features/camera/index.js';
import { Component } from '../../features/component/index.js';
import { Data } from '../../features/data/index.js';
import { Representation } from '../../features/representation/index.js';
import { Scene } from '../../features/scene/index.js';
import { Structure } from '../../features/structure/index.js';
import { DefaultSceneConfig, type SceneConfig } from '../scene-config.js';
import type {
  SceneCommand,
  SceneCommandResult,
  SceneFeature,
  SceneFeatureContext,
  SceneModels,
} from '../scene-feature.js';
import type { SceneIssue } from '../scene-types.js';

export const SceneFeatures: readonly SceneFeature[] = [
  Data,
  Scene,
  Structure,
  Component,
  Representation,
  CameraFeature,
];

export interface SceneTestPlugin {
  readonly host: EngineHost;
  readonly engine: PluginContext;
  readonly models: SceneModels;
  readonly commands: ReadonlyMap<string, SceneCommand>;
  readonly ctx: SceneFeatureContext;
  readonly issues: SceneIssue[];
  run<R = unknown>(id: string, args?: object): Promise<SceneCommandResult<R>>;
  settle(): Promise<void>;
  dispose(): void;
}

export async function sceneTestPlugin(
  options: { features?: readonly SceneFeature[]; config?: SceneConfig } = {},
): Promise<SceneTestPlugin> {
  const features = options.features ?? SceneFeatures;
  const host = await createEngineHost({ parts: features });
  const issues: SceneIssue[] = [];
  const models = {} as SceneModels;
  const ctx: SceneFeatureContext = {
    engine: host.engine,
    data: host.bridge.data,
    config: options.config ?? DefaultSceneConfig(),
    models,
    report: (issue) => issues.push(issue),
  };
  for (const f of features) Object.assign(models, f.models?.(ctx));
  const commands = new Map<string, SceneCommand>();
  for (const f of features) {
    for (const c of f.commands?.(ctx) ?? []) {
      if (commands.has(c.id)) throw new Error(`Duplicate command '${c.id}'`);
      commands.set(c.id, c);
    }
  }
  const disposers = features.map((f) => f.init?.(ctx)).filter((d) => d !== undefined);
  const extra = () => [models.scene.settleSource, models.properties.settleSource];

  return {
    host,
    engine: host.engine,
    models,
    commands,
    ctx,
    issues,
    async run<R>(id: string, args: object = {}) {
      const command = commands.get(id);
      if (!command) throw new Error(`No command '${id}'`);
      const ok = command.when?.(ctx) ?? true;
      if (ok !== true) throw new Error(`blocked: ${ok}`);
      const result = await command.run(args, ctx, new AbortController().signal, {});
      await host.settle({ frames: false }, extra());
      return result as SceneCommandResult<R>;
    },
    async settle() {
      await host.settle({ frames: false }, extra());
    },
    dispose() {
      for (const d of disposers.reverse()) d();
      host.dispose();
    },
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
