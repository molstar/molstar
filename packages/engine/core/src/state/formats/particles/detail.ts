/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { StateAction, StateObjectRef, StateTree } from '@molstar/core/state';
import { Task } from '@molstar/core/task';
import type { PluginContext } from '@molstar/engine/context';
import { PluginStateObject as SO } from '@molstar/engine/state/objects';
import { ParticleDetailParams, showParticleDetail } from '@molstar/engine/state/helpers/particle-detail';
import {
  getParticleLayerCells,
  getParticleRepresentationCells,
  type ParticleLayer,
} from '@molstar/engine/state/helpers/particle-layers';
import { SpacefillParticlesRepresentationProvider } from '@molstar/graphics/repr/particles/representation/spacefill';
import { hasTargetAtoms } from '@molstar/graphics/repr/particles/representation/target/target-parts';
import { ParticleTargetRepresentationProvider } from '@molstar/graphics/repr/particles/representation/target/representation';
import type { ParticleList } from '@molstar/model/model/particles/particle-list';
import { ParticleNesting } from '@molstar/model/model/particles/particle-nesting';
import { addUntargetedVisuals, complexVisuals, getComplexVisualsPlan, type ParticleFormatData } from './provider.js';

/**
 * Whether `list` is shown in more detail the nearer (`showParticleDetail`): where some target has atoms. Not a list with
 * templates: a page store draws its billions of atoms as spheres from the templates alone, a surface or a cartoon only
 * of it flattened
 */
export function hasParticleDetail(list: ParticleList) {
  if (ParticleNesting.hasTemplates(list)) return false;
  for (const target of list.targetMapping?.values() ?? []) {
    if ((target.kind === 'sites' || target.kind === 'structure') && hasTargetAtoms(target)) return true;
  }
  return false;
}

/**
 * The visuals of a list of molecules: in more detail the nearer they are (`showParticleDetail`), with what
 * `complexVisuals` draws beside them; `complexVisuals` where they have none (`hasParticleDetail`)
 */
export async function detailVisuals(plugin: PluginContext, data: ParticleFormatData) {
  const cell = StateObjectRef.resolveAndCheck(plugin.state.data, data.list);
  const list = cell?.obj?.data;
  if (!cell || !list || !hasParticleDetail(list)) return complexVisuals(plugin, data);
  const plan = getComplexVisualsPlan(list);
  // the layers first: the camera is set by what is shown first
  await showParticleDetail(plugin, cell.transform.ref, { name: plan.colorTheme, params: {} });
  const builder = plugin.state.data.build();
  addUntargetedVisuals(builder, data, plan);
  return builder.commit();
}

/** The list's molecules in more detail the nearer they are, in place of what draws them */
export const ShowParticleDetail = StateAction.build({
  display: {
    name: 'Automatic Detail',
    description:
      'Shows the molecules of the list in more detail the nearer they are: a surface, then a cartoon, and ball & stick up close.',
  },
  from: SO.Particle.List,
  params: () => ParticleDetailParams,
  // a tile view's targets come with its tiles
  isApplicable: ({ data }) => hasParticleDetail(data) || (!!data.pages && !ParticleNesting.hasTemplates(data)),
})(({ a, ref, params }, plugin: PluginContext) =>
  Task.create('Automatic Detail', async () => {
    const { data } = plugin.state;
    const cells = getParticleRepresentationCells(plugin, ref);
    // as the list's decorators have it (itself where one failed)
    const root = data.cells.get(StateTree.getDecoratorRoot(data.tree, ref));
    const list = ((root?.obj ?? a) as SO.Particle.List).data;
    const plan = getComplexVisualsPlan(list);
    // the look the list has kept: its first representation's color
    const { colorTheme } = (cells[0]?.transform.params ?? {}) as { colorTheme?: ParticleLayer['colorTheme'] };
    const layers = new Set(getParticleLayerCells(plugin, ref).map((c) => c.transform.ref));
    await showParticleDetail(plugin, ref, colorTheme ?? { name: plan.colorTheme, params: {} }, params);
    // the others of the molecules removed once the layers show: a scene emptied resets the camera
    const update = data.build();
    for (const c of cells) {
      if (layers.has(c.transform.ref)) continue;
      const { type } = c.transform.params as { type: { name: string; params: { excludeTargets?: boolean } } };
      if (type.name === ParticleTargetRepresentationProvider.name) update.delete(c.transform.ref);
      if (type.name !== SpacefillParticlesRepresentationProvider.name || type.params.excludeTargets) continue;
      if (!plan.hasUntargeted) update.delete(c.transform.ref);
      else
        update.to(c).update((old: any) => {
          old.type.params.excludeTargets = true;
        });
    }
    await update.commit();
  }),
);
