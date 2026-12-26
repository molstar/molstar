/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The parts' colors over what a target's representations draw (plugin › Themes › Layers, Colors over a theme): what a
// new coloring does not show under, for whoever says so with the way out (`representation.clear-layers`, `kind: 'color'`).

import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { StyleLayer } from '../../models/looks.js';
import type { Ref } from '../../models/scene-types.js';
import type { StructFeatureContext } from '../../spec.js';
import { compileTarget, drawnTarget } from '../component/index.js';
import { lociOf, type TargetInput } from '../component/target.js';
import { layersOver } from './layers.js';
import { representationsOf } from './targets.js';

/** How many color layers show over the target's representations now; one cleared there does not count. */
export function colorsOver(
  ctx: StructFeatureContext,
  target: TargetInput,
  layersOf: (structure: Ref) => readonly StyleLayer[],
): number {
  const shown = new Set<Ref>();
  for (const [structure, reprs] of representationsOf(ctx, target)) {
    const layers = layersOf(structure).filter((l) => l.kind === 'color');
    if (layers.length) for (const ref of reprs) for (const l of over(ctx, structure, ref, layers)) shown.add(l.ref);
  }
  return shown.size;
}

/** The layers that color some of what one representation draws: read from the last, each taking its atoms. */
function over(ctx: StructFeatureContext, structure: Ref, ref: Ref, layers: readonly StyleLayer[]): StyleLayer[] {
  const { engine, models } = ctx;
  const data = models.scene.structureData(structure);
  if (!data) return [];
  const parent = models.scene.get(ref)?.parent;
  const component = parent && models.scene.get(parent)?.kind === 'component' ? parent : undefined;
  const target = (component && drawnTarget(ctx, component)) || { select: { all: true as const } };
  const type = (engine.state.data.cells.get(ref)?.transform.params as { type?: { name: string } } | undefined)?.type;
  const near = layersOver(
    engine,
    data,
    { kind: 'color', target, ...(component ? { scope: component } : {}), ...(type ? { types: [type.name] } : {}) },
    layers,
  ) as StyleLayer[];
  if (!near.length) return near;
  let left = lociOf(compileTarget(engine, target.select), data);
  return near.reverse().filter((l) => {
    const atoms = lociOf(compileTarget(engine, l.target.select), data);
    if (!StructureElement.Loci.areIntersecting(left, atoms)) return false;
    left = StructureElement.Loci.subtract(left, atoms);
    return l.value !== 'clear';
  });
}
