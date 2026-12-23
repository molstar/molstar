/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { OrderedSet } from '@molstar/core/data/int';
import type { MergedWants } from '@molstar/graphics/gl/renderable/merged-wants';
import type { GraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import type { ParticleList, ParticleTarget } from '@molstar/model/model/particles/particle-list';
import type { ParticleNesting } from '@molstar/model/model/particles/particle-nesting';
import type { MergeableEntry } from '../../../merged.js';
import type { Representation } from '../../../representation.js';
import type { ParticleTargetProps, TargetVisual } from './common.js';
import { TargetLayerKeys, type TargetLayers } from './layers.js';
import type { TemplateCopies } from './expanded.js';

// what the parts of the target representation share of its closure (`representation.ts`)

export type TargetEntry = MergeableEntry<TargetVisual> & { id: number; level: number };

/** a target in levels, by id: what a level's visual is made of */
export type LeveledTarget = {
  target: ParticleTarget;
  indices: OrderedSet<number>;
  props: ParticleTargetProps[];
  finest: number;
};

/** a coarsest level's merged object's members told by a view, by the object's group */
export type LevelWants = { -readonly [K in keyof MergedWants]: MergedWants[K] } & { ids: number[]; used: boolean };

/** a template's leaf target's visual of a list with templates drawn by its copies' poses (`expanded.ts`) */
export type ExpandedVisual = {
  template: ParticleList;
  copies: TemplateCopies;
  level?: ParticleNesting.TemplateLevel;
  /** an instance's template particle by its instance id */
  toLocal: (instance: number) => number;
  /** its target (its leaf list's id, `getLeafList`) */
  target: number;
};

/** updates one after another, see `Representation.createUpdateQueue` */
export type TargetUpdateQueue = ReturnType<typeof Representation.createUpdateQueue>;

export function applyState(renderObject: GraphicsRenderObject, state: Partial<Representation.State>) {
  if (state.visible !== undefined) renderObject.state.visible = state.visible;
  if (state.pickable !== undefined) renderObject.state.pickable = state.pickable;
}

/** the layers `state` gives, none where it gives none (an empty layer one: what clears) */
export function getStateLayers(state: Partial<Representation.State>): TargetLayers | undefined {
  let layers: TargetLayers | undefined;
  for (const k of TargetLayerKeys) {
    if (state[k] === undefined) continue;
    layers ??= {};
    (layers as any)[k] = state[k];
  }
  return layers;
}
