/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Adam Midlik <midlik@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { PluginStateObject as SO } from '@molstar/engine/state/objects';
import { PluginBehavior } from '@molstar/engine/behavior/behavior';
import { PluginConfigItem } from '@molstar/engine/config';
import { PluginContext } from '@molstar/engine/context';
import type { PluginRegistryEntry } from '@molstar/engine/spec';
import { StateAction } from '@molstar/core/state';
import { Task } from '@molstar/core/task';
import { DEFAULT_VOLSEG_SERVER, VolumeApiV2 } from '@molstar/volumes-and-segmentations-extension/volseg-api/api';

import {
  VolsegEntryData,
  VolsegEntryParamValues,
  createLoadVolsegParams,
} from '@molstar/volumes-and-segmentations-extension/entry-root';
import { VolsegGlobalState } from '@molstar/volumes-and-segmentations-extension/global-state';
import { createEntryId } from '@molstar/volumes-and-segmentations-extension/helpers';
import {
  VolsegEntryFromRoot,
  VolsegGlobalStateFromRoot,
  VolsegStateFromEntry,
} from '@molstar/volumes-and-segmentations-extension/transformers';
import { VolsegUI } from '@molstar/volumes-and-segmentations-extension/ui';

const DEBUGGING = typeof window !== 'undefined' ? window?.location?.hostname === 'localhost' : false;

export const VolsegVolumeServerConfig = {
  // DefaultServer: new PluginConfigItem('volseg-volume-server', DEFAULT_VOLUME_SERVER_V2),
  DefaultServer: new PluginConfigItem(
    'volseg-volume-server',
    DEBUGGING ? 'http://localhost:9000/v2' : DEFAULT_VOLSEG_SERVER,
  ),
};

export const Volseg = PluginBehavior.create<{ autoAttach: boolean; showTooltip: boolean }>({
  name: 'volseg',
  category: 'misc',
  display: {
    name: 'Volseg',
    description: 'Volseg',
  },
  ctor: class extends PluginBehavior.Handler<{ autoAttach: boolean; showTooltip: boolean }> {
    private unregisterEntry: (() => void) | undefined;

    register() {
      const entry: PluginRegistryEntry = { actions: [LoadVolseg] };
      this.unregisterEntry = this.ctx.register(entry);
      this.ctx.customStructureControls.set('volseg', VolsegUI as any);
      this.initializeEntryLists(); // do not await

      const entries = new Map<string, VolsegEntryData>();
      this.subscribeObservable(this.ctx.state.data.events.cell.created, (o) => {
        if (o.cell.obj instanceof VolsegEntryData) entries.set(o.ref, o.cell.obj);
      });

      this.subscribeObservable(this.ctx.state.data.events.cell.removed, (o) => {
        if (entries.has(o.ref)) {
          entries.get(o.ref)!.dispose();
          entries.delete(o.ref);
        }
      });
    }
    unregister() {
      this.unregisterEntry?.();
      this.unregisterEntry = undefined;
      this.ctx.customStructureControls.delete('volseg');
    }
    private async initializeEntryLists() {
      const apiUrl = this.ctx.config.get(VolsegVolumeServerConfig.DefaultServer) ?? DEFAULT_VOLSEG_SERVER;
      const api = new VolumeApiV2(apiUrl);
      const entryLists = await api.getEntryList(10 ** 6);
      Object.values(entryLists).forEach((l) => l.sort());
      (this.ctx.customState as any).volsegAvailableEntries = entryLists;
    }
  },
});

export const LoadVolseg = StateAction.build({
  display: { name: 'Load Volume & Segmentation' },
  from: SO.Root,
  params: (a, plugin: PluginContext) => {
    const res = createLoadVolsegParams(plugin, (plugin.customState as any).volsegAvailableEntries);
    return res;
  },
})(({ params, state }, ctx: PluginContext) =>
  Task.create('Loading Volume & Segmentation', (taskCtx) => {
    return state
      .transaction(async () => {
        const entryParams = VolsegEntryParamValues.fromLoadVolsegParamValues(params);
        if (entryParams.entryId.trim().length === 0) {
          alert('Must specify Entry Id!');
          throw new Error('Specify Entry Id');
        }
        if (!entryParams.entryId.includes('-')) {
          // add source prefix if the user omitted it (e.g. 1832 -> emd-1832)
          entryParams.entryId = createEntryId(entryParams.source, entryParams.entryId);
        }
        ctx.behaviors.layout.leftPanelTabName.next('data');

        const globalStateNode = ctx.state.data.selectQ((q) => q.ofType(VolsegGlobalState))[0];
        if (!globalStateNode) {
          await state
            .build()
            .toRoot()
            .apply(VolsegGlobalStateFromRoot, {}, { state: { isGhost: !DEBUGGING } })
            .commit();
        }

        const entryNode = await state.build().toRoot().apply(VolsegEntryFromRoot, entryParams).commit();
        await state
          .build()
          .to(entryNode)
          .apply(VolsegStateFromEntry, {}, { state: { isGhost: !DEBUGGING } })
          .commit();
        if (entryNode.data) {
          await entryNode.data.loadVolume();
          await entryNode.data.loadSegmentations();
        }
      })
      .runInContext(taskCtx);
  }),
);
