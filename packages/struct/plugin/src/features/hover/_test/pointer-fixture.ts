/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The pointer's tests over a loaded 1CBS: the engine's interaction behaviors fed as its canvas feeds them (a hover, a
// click of an atom), the atoms made before a walk starts, so a step's work is the plugin's.

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { ModifiersKeys } from '@molstar/core/util/input/input-observer';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { UnitIndex } from '@molstar/model/model/structure/structure/element/util';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { PluginContext } from '@molstar/plugin/context';
import type { InteractivityManager } from '@molstar/plugin/state/manager/interactivity';
import { load1cbs, type SceneTestPlugin, sceneFeatures, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import type { StructPluginConfigPatch } from '../../../config.js';
import { type ManualClock, manualClock } from '../../../engine/ports.js';
import { Focus } from '../../focus/index.js';
import { Selection } from '../../selection/index.js';
import { QueryLanguages } from '../../../selection/languages.js';
import type { StructFeature } from '../../../spec.js';
import { Hover } from '../index.js';

export interface PointerTestPlugin extends SceneTestPlugin {
  readonly structureRef: string;
  readonly structure: Structure;
}

/** The scene's features with the selection, the focus and the hover, and 1CBS loaded; a manual clock on frame time. */
export async function pointerTestPlugin(
  options: { features?: readonly StructFeature[]; config?: StructPluginConfigPatch; clock?: ManualClock } = {},
): Promise<PointerTestPlugin> {
  const p = await sceneTestPlugin({
    features: [...sceneFeatures(), QueryLanguages, Selection, Focus, Hover, ...(options.features ?? [])],
    ...(options.config ? { config: options.config } : {}),
    // the label budget is timed on the clock port: by default its frame time, so a loaded machine drops no line (a
    // provider past its 2 ms in real time was skipped, its line missing)
    clock: options.clock ?? manualClock({ now: 'frame' }),
  });
  const loaded = await load1cbs(p.engine);
  await p.settle();
  const structure = p.engine.state.data.cells.get(loaded.structure)!.obj!.data as Structure;
  return Object.assign(p, { structureRef: loaded.structure, structure });
}

/** One atom of the structure's first unit, as the engine's pick. */
export function atomLoci(structure: Structure, index: number, unit = 0): StructureElement.Loci {
  const u = structure.units[unit];
  return StructureElement.Loci(structure, [{ unit: u, indices: OrderedSet.ofSingleton(index as UnitIndex) }]);
}

/** The engine's hover events over `n` atoms, made before a walk (each a residue apart when `stride` is a residue). */
export function hoverEvents(structure: Structure, n: number, stride = 9): InteractivityManager.HoverEvent[] {
  const size = structure.units[0].elements.length;
  return Array.from({ length: n }, (_, i) => ({
    current: { loci: atomLoci(structure, (i * stride) % size) },
    buttons: 0,
    button: 0,
    modifiers: ModifiersKeys.None,
  }));
}

/** Nothing under the pointer. */
export const Leave: InteractivityManager.HoverEvent = {
  current: { loci: { kind: 'empty-loci' } },
  buttons: 0,
  button: 0,
  modifiers: ModifiersKeys.None,
};

export function hover(engine: PluginContext, e: InteractivityManager.HoverEvent) {
  engine.behaviors.interaction.hover.next(e);
}

export function click(
  engine: PluginContext,
  loci: StructureElement.Loci | undefined,
  modifiers: Partial<ModifiersKeys> = {},
) {
  engine.behaviors.interaction.click.next({
    current: { loci: loci ?? { kind: 'empty-loci' } },
    buttons: 1,
    button: 1,
    modifiers: { ...ModifiersKeys.None, ...modifiers },
  });
}
