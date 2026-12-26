/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Trajectory } from '@molstar/model/model/structure';
import { TrajectoryFormatCategory } from '@molstar/engine/state/formats/trajectory/category';
import { TrajectoryFormatProvider } from '@molstar/engine/state/formats/trajectory/provider';
import { PluginStateObject as SO, PluginStateTransform } from '@molstar/engine/state/objects';
import { PluginBehavior } from '@molstar/engine/behavior/behavior';
import { PluginContext } from '@molstar/engine/context';
import type { PluginRegistryEntry } from '@molstar/engine/spec';
import { DefaultQueryRuntimeTable } from '@molstar/model/script/runtime/query/base';
import { StateAction, StateObjectRef } from '@molstar/core/state';
import { Task } from '@molstar/core/task';
import { ParamDefinition } from '@molstar/core/util/param-definition';
import { type G3dHeader, getG3dDataBlock, getG3dHeader } from '@molstar/g3d-extension/data';
import {
  g3dHaplotypeQuery,
  G3dLabelProvider,
  trajectoryFromG3D,
  G3dSymbols,
  G3dInfoDataProperty,
} from '@molstar/g3d-extension/model';
import { StructureSelectionFromExpression } from '@molstar/engine/state/transforms/structure/selection';
import { StructureRepresentation3D } from '@molstar/engine/state/transforms/structure/representation';
import { createStructureRepresentationParams } from '@molstar/engine/state/helpers/structure-representation-params';
import { stringToWords } from '@molstar/core/util/string';
import { objectForEach } from '@molstar/core/util/object';

export const G3dProvider = TrajectoryFormatProvider({
  name: 'g3d',
  label: 'G3D',
  description: 'G3D',
  category: TrajectoryFormatCategory,
  binaryExtensions: ['g3d'],
  // (declared below)
  get transformers() {
    return [G3DHeaderFromFile, G3DTrajectory];
  },
  parse: async (plugin, data) => {
    const trajectory = await plugin.state.data
      .build()
      .to(data)
      .apply(G3DHeaderFromFile, {}, { state: { isGhost: true } })
      .apply(G3DTrajectory)
      .commit();

    return { trajectory };
  },
  visuals: defaultStructure,
});

async function defaultStructure(plugin: PluginContext, data: { trajectory: StateObjectRef<SO.Molecule.Trajectory> }) {
  const builder = plugin.builders.structure;
  const model = await builder.createModel(data.trajectory);

  if (!model) return;
  const structure = await builder.createStructure(model);

  const info = G3dInfoDataProperty.get(model.data!);
  if (!info) return;

  const components = plugin.build().to(structure);

  const repr = createStructureRepresentationParams(plugin, void 0, {
    type: 'cartoon',
    color: 'polymer-index',
    size: 'uniform',
    sizeParams: { value: 0.25 },
  });

  for (const h of info.haplotypes) {
    components
      .apply(StructureSelectionFromExpression, {
        expression: g3dHaplotypeQuery(h),
        label: stringToWords(h),
      })
      .apply(StructureRepresentation3D, repr);
  }

  await components.commit();
}

export class G3dHeaderObject extends SO.Create<{
  header: G3dHeader;
  urlOrData: Uint8Array | string;
  cache: { [resolution: number]: Trajectory | undefined };
}>({ name: 'G3D Header', typeClass: 'Data' }) {}

export type G3DHeaderFromFile = typeof G3DHeaderFromFile;
export const G3DHeaderFromFile = PluginStateTransform.BuiltIn({
  name: 'g3d-header-from-file',
  display: { name: 'G3D Header', description: 'Parse G3D Header' },
  from: [SO.Data.Binary, SO.Data.Response],
  to: G3dHeaderObject,
})({
  apply({ a }, plugin: PluginContext) {
    return Task.create('Parse G3D', async () => {
      // a response's bytes, shared: the header object keeps them and reads resolutions from them, never writing
      const data = SO.Data.readBytes(a);
      const header = await getG3dHeader(plugin, data);
      return new G3dHeaderObject(
        { header, urlOrData: data, cache: {} },
        { label: header.name, description: header.genome },
      );
    });
  },
});

export type G3DHeaderFromUrl = typeof G3DHeaderFromUrl;
export const G3DHeaderFromUrl = PluginStateTransform.BuiltIn({
  name: 'g3d-header-from-url',
  display: { name: 'G3D Header', description: 'Parse G3D Header' },
  params: { url: ParamDefinition.Text('') },
  from: SO.Root,
  to: G3dHeaderObject,
})({
  apply({ params }, plugin: PluginContext) {
    return Task.create('Parse G3D', async () => {
      const header = await getG3dHeader(plugin, params.url);
      return new G3dHeaderObject(
        { header, urlOrData: params.url, cache: {} },
        { label: header.name, description: header.genome },
      );
    });
  },
});

export type G3DTrajectory = typeof G3DHeaderFromUrl;
export const G3DTrajectory = PluginStateTransform.BuiltIn({
  name: 'g3d-trajecotry',
  display: { name: 'G3D Trajectory', description: 'Create G3D Trajectory' },
  params: (a) => {
    if (!a) return { resolution: ParamDefinition.Numeric(200000) };
    const rs = a.data.header.resolutions;
    return {
      resolution: ParamDefinition.Select(
        rs[rs.length - 1],
        rs.map((r) => [r, '' + r] as const),
      ),
    };
  },
  from: G3dHeaderObject,
  to: SO.Molecule.Trajectory,
})({
  apply({ a, params }, plugin: PluginContext) {
    return Task.create('G3D Trajectory', async (ctx) => {
      if (a.data.cache[params.resolution]) {
        return new SO.Molecule.Trajectory(a.data.cache[params.resolution]!, {
          label: a.label,
          description: a.description,
        });
      }
      const data = await getG3dDataBlock(plugin, a.data.header, a.data.urlOrData, params.resolution);
      const traj = await trajectoryFromG3D(data).runInContext(ctx);
      a.data.cache[params.resolution] = traj;
      return new SO.Molecule.Trajectory(traj, { label: a.label, description: a.description });
    });
  },
});

export const LoadG3D = StateAction.build({
  display: { name: 'Load Genome 3D (G3D)', description: 'Load G3D file from the specified URL.' },
  from: SO.Root,
  params: { url: ParamDefinition.Text('') },
})(({ params, state }, ctx: PluginContext) =>
  Task.create('Genome3D', (taskCtx) => {
    return state
      .transaction(async () => {
        if (params.url.trim().length === 0) {
          throw new Error('Specify URL');
        }

        ctx.behaviors.layout.leftPanelTabName.next('data');

        const trajectory = await state
          .build()
          .toRoot()
          .apply(G3DHeaderFromUrl, { url: params.url })
          .apply(G3DTrajectory)
          .commit();

        await defaultStructure(ctx, { trajectory });
      })
      .runInContext(taskCtx);
  }),
);

export const G3DFormat = PluginBehavior.create<{ autoAttach: boolean; showTooltip: boolean }>({
  name: 'g3d',
  category: 'misc',
  display: {
    name: 'G3D',
    description: 'G3D Format Support',
  },
  ctor: class extends PluginBehavior.Handler<{ autoAttach: boolean; showTooltip: boolean }> {
    private unregisterEntry: (() => void) | undefined;

    register() {
      const entry: PluginRegistryEntry = {
        lociLabels: [G3dLabelProvider],
        actions: [LoadG3D],
      };
      this.unregisterEntry = this.ctx.register(entry);
      objectForEach(G3dSymbols, (s) => DefaultQueryRuntimeTable.addSymbol(s));
    }
    unregister() {
      this.unregisterEntry?.();
      this.unregisterEntry = undefined;
      objectForEach(G3dSymbols, (s) => DefaultQueryRuntimeTable.removeSymbol(s));
    }
  },
});
