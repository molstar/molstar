/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Dušan Veľký <dvelky@mail.muni.cz>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { PluginBehavior } from '@molstar/engine/behavior/behavior';
import { DownloadTunnels } from './actions.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { StructureRepresentationPresetProvider } from '@molstar/engine/state/builder/structure/representation-presets/types';
import { AutoPreset } from '@molstar/engine/state/builder/structure/representation-presets/auto';
import { Model, Structure } from '@molstar/model/model/structure';
import { PluginContext } from '@molstar/engine/context';
import type { PluginRegistryEntry } from '@molstar/engine/spec';
import { StateObjectRef } from '@molstar/core/state';
import { shortPdbId } from '@molstar/core/util/pdb-id';
import { getTunnelsConfig, TunnelsDataParams } from './props.js';
import { ShapeRepresentation3D } from '@molstar/engine/state/transforms/shape/representation';
import type { Tunnel, ChannelsDBdata, TunnelDB } from './data-model.js';
import { TunnelShapeProvider, TunnelFromRawData } from './representation.js';
import { ColorGenerator } from '@molstar/meshes-extension/mesh-utils';

export const SbNcbrTunnels = PluginBehavior.create<{ autoAttach: boolean }>({
  name: 'sb-ncbr-tunnels',
  category: 'misc',
  display: {
    name: 'SB NCBR Tunnels',
  },
  ctor: class extends PluginBehavior.Handler<{ autoAttach: boolean }> {
    private unregisterEntry: (() => void) | undefined;

    register(): void {
      const entry: PluginRegistryEntry = {
        structure: { presets: { representation: [TunnelsPreset] } },
        actions: [DownloadTunnels],
      };
      this.unregisterEntry = this.ctx.register(entry);
    }
    unregister() {
      this.unregisterEntry?.();
      this.unregisterEntry = undefined;
    }
  },
  params: () => ({
    autoAttach: PD.Boolean(true),
  }),
});

export function isApplicable(structure?: Structure): boolean {
  return !!structure && structure.models.length === 1 && Model.hasPdbId(structure.models[0]);
}

export const TunnelsPreset = StructureRepresentationPresetProvider({
  id: 'sb-ncbr-preset-structure-tunnels',
  display: {
    name: 'Tunnels',
    group: 'Annotation',
    description: 'Shows Tunnels from ChannelsDB contained in the structure.',
  },
  isApplicable(a) {
    return isApplicable(a.data);
  },
  params: (a, plugin) => {
    return {
      ...StructureRepresentationPresetProvider.CommonParams,
      ...getConfiguredDefaultParams(plugin),
    };
  },
  async apply(ref, params, plugin) {
    const structureCell = StateObjectRef.resolveAndCheck(plugin.state.data, ref);
    const structure = structureCell?.obj?.data;
    if (!structureCell || !structure) return {};

    const update = plugin.build();
    const response = await (
      await fetch(
        `${params.serverUrl}/channels/${params.serverType}/${shortPdbId(structure.model.entryId).toLowerCase()}`,
      )
    ).json();
    const tunnels: Tunnel[] = [];

    Object.entries(response.Channels as ChannelsDBdata).forEach(([key, values]) => {
      if (values.length > 0) {
        values.forEach((item: TunnelDB) => {
          tunnels.push({ data: item.Profile, props: { id: item.Id, type: item.Type } });
        });
      }
    });

    await tunnels.forEach(async (tunnel) => {
      await update
        .toRoot()
        .apply(TunnelFromRawData, { data: tunnel })
        .apply(TunnelShapeProvider, {
          colorTheme: ColorGenerator.next().value,
        })
        .apply(ShapeRepresentation3D);
      await update.commit();
    });

    const preset = await AutoPreset.apply(ref, { ...params }, plugin);

    return { components: preset.components, representations: { ...preset.representations } };
  },
});

function getConfiguredDefaultParams(plugin: PluginContext) {
  const config = getTunnelsConfig(plugin);
  const params = PD.clone(TunnelsDataParams);
  PD.setDefaultValues(params, { serverType: config.DefaultServerType, serverUrl: config.DefaultServerUrl });
  return params;
}
