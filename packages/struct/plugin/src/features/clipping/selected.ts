/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A cut placed from a target (plugin › Tools › Clipping, place): its atoms by their bounding sphere through their
// structures' representations, and with the live selection its parts of other kinds (a volume's cells, a shape's
// groups, a list's particles) by theirs, through their nodes' representations (plugin › Selection › A selection of
// any kind); a map loaded alone too.

import { Sphere3D } from '@molstar/core/math/geometry';
import type { StateObjectCell } from '@molstar/core/state';
import { Loci } from '@molstar/model/model/loci';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { placedLoci } from '../../engine/decorators.js';
import type { Ref } from '../../models/scene-types.js';
import { isCodedError } from '../../reporting/errors.js';
import type { TargetInput } from '../../selection/types.js';
import type { StructFeatureContext } from '../../spec.js';
import { isEmptyResolution, notFound } from '../selection/index.js';

/** The clippable representations under structures and under a node (the clipping feature's). */
export interface ClipUnder {
  structures(refs: ReadonlySet<Ref>): StateObjectCell[];
  node(ref: Ref): StateObjectCell[];
}

/** The live selection's parts of other kinds by node when `input` is the live selection; none else. */
function liveNodes(ctx: StructFeatureContext, input: TargetInput): [Ref, Loci][] {
  const a = ctx.targets.readInput(input).select;
  if (!('selection' in a || ('live' in a && a.live === 'selection'))) return [];
  const nodes = (ctx.models as { selection?: { nodes: { value: ReadonlyMap<Ref, { loci: Loci }> } } }).selection?.nodes
    .value;
  return nodes ? [...nodes].map(([ref, n]) => [ref, n.loci]) : [];
}

/** The target's atoms; none when no structure is loaded and the selection holds other parts. */
function atomsOf(ctx: StructFeatureContext, input: TargetInput, others: boolean) {
  try {
    return ctx.targets.resolveLoci(input);
  } catch (e) {
    if (others && isCodedError(e) && e.code === 'struct.target.no-structure') return undefined;
    throw e;
  }
}

const grow = (around: Sphere3D | undefined, s: Sphere3D) =>
  around ? Sphere3D.expandBySphere(Sphere3D(), around, s) : s;

/** Where a cut from `input` goes: the representations it cuts, the sphere it is placed around, the atoms kept whole. */
export function placeFrom(
  ctx: StructFeatureContext,
  input: TargetInput,
  under: ClipUnder,
): { reprs: StateObjectCell[]; around?: Sphere3D; loci?: ReadonlyMap<Ref, StructureElement.Loci> } {
  const nodes = liveNodes(ctx, input);
  const r = atomsOf(ctx, input, nodes.length > 0);
  const atoms = !!r && !isEmptyResolution(r);
  if (!atoms && !nodes.length) notFound(ctx.targets, r!);
  let reprs: StateObjectCell[] = [];
  let around: Sphere3D | undefined;
  if (r && atoms) {
    reprs = under.structures(new Set(r.loci.keys()));
    for (const l of r.loci.values()) {
      if (!StructureElement.Loci.isEmpty(l)) around = grow(around, Loci.getBoundingSphere(placedLoci(ctx.engine, l))!);
    }
  }
  for (const [ref, part] of nodes) {
    reprs.push(...under.node(ref));
    const s = Loci.getBoundingSphere(part);
    if (s) around = grow(around, s);
  }
  // a node under a selected structure (a streamed density) once
  return { reprs: [...new Set(reprs)], ...(around ? { around } : {}), ...(r && atoms ? { loci: r.loci } : {}) };
}

/** The representations a cut from `input` can be on: its structures', and the selection's nodes'. */
export function representationsFrom(ctx: StructFeatureContext, input: TargetInput, under: ClipUnder) {
  const nodes = liveNodes(ctx, input);
  const r = atomsOf(ctx, input, nodes.length > 0);
  const cells = !r || isEmptyResolution(r) ? [] : under.structures(new Set(r.loci.keys()));
  for (const [ref] of nodes) cells.push(...under.node(ref));
  return cells;
}
