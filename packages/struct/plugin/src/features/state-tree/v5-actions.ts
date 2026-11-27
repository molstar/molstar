/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// v5's state actions (plugin › Tools › State tree, Actions): the ones v5's default registry offered in its state tree's
// "Apply Action" menu, registered on the engine's data state the first time the state tree asks what applies. A chunk
// of its own: the plugin's start carries none of it. v5's registered transformers are not here: every transformer is
// offered by `state.applicable` already.

import {
  BoxifyVolumeStreaming,
  InitVolumeStreaming,
} from '@molstar/plugin/behavior/dynamic/volume-streaming/transformers';
import type { PluginContext } from '@molstar/plugin/context';
import { DownloadFile, OpenFiles } from '@molstar/plugin/state/actions/file';
import {
  DownloadStructure,
  EnableModelCustomProps,
  EnableStructureCustomProps,
  LoadTrajectory,
} from '@molstar/plugin/state/actions/structure';
import { AssignColorVolume, DownloadDensity } from '@molstar/plugin/state/actions/volume';

/** v5's default actions, in its registry's order. */
export const V5Actions = [
  DownloadStructure,
  DownloadDensity,
  DownloadFile,
  OpenFiles,
  LoadTrajectory,
  EnableModelCustomProps,
  EnableStructureCustomProps,
  InitVolumeStreaming,
  BoxifyVolumeStreaming,
  AssignColorVolume,
] as const;

const added = new WeakSet<PluginContext>();

/** Registers v5's actions on the engine's data state, once an engine. */
export function addV5Actions(engine: PluginContext): void {
  if (added.has(engine)) return;
  added.add(engine);
  const actions = engine.state.data.actions;
  for (const a of V5Actions) actions.add(a);
}
