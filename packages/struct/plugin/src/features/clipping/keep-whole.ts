/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The kept-whole part of clipping (plugin › Tools › Clipping, `.keep-whole`): atoms kept whole against a cut, written
// into each structure representation's clipping layer with the cut's bit; how many a cut keeps (`clipping.list`).

import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { RepresentationClip } from '@molstar/plugin/state/helpers/representation-clip';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructCommand } from '../../commands/types.js';
import { Changed, optional, Unchanged } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { TargetInput } from '../../selection/types.js';
import type { StructFeatureContext } from '../../spec.js';
import { isEmptyResolution, notFound, targetRefusal } from '../selection/index.js';
import { type ClipContext, somethingLoaded } from './context.js';
import type { Cut } from './cuts.js';
import { keptLoci, layerOf, MaxKeptIndex, structureOf, withBit, withoutKept, writeLayer } from './kept.js';

/** Keep atoms whole against a cut (`keep`), how many it keeps (`keptCount`), and the two commands. */
export function keepWholeCommands(ctx: StructFeatureContext, c: ClipContext) {
  const { engine, targets } = ctx;
  const { state, cell, cutOf } = c;

  const keptCount = (cut: Cut) => {
    let n = 0;
    for (const r of cut.targets) {
      const repr = cell(r);
      const index = RepresentationClip.get(repr.transform.params)!.objects.findIndex((o) =>
        RepresentationClip.sameCut(o, cut.object),
      );
      const loci =
        index >= 0 && index <= MaxKeptIndex && structureOf(repr)
          ? keptLoci(layerOf(state(), repr), 1 << index)
          : undefined;
      if (loci) n = Math.max(n, StructureElement.Loci.size(loci));
    }
    return n;
  };

  const sameLayer = (a: ReturnType<typeof layerOf>, b: ReturnType<typeof layerOf>) =>
    a.layers.length === b.layers.length &&
    a.layers.every(
      (l, i) =>
        l.groups === b.layers[i].groups &&
        StructureElement.Loci.areEqual(l.loci as StructureElement.Loci, b.layers[i].loci as StructureElement.Loci),
    );

  /** Keep atoms whole (or not) against a cut, on each of its structure representations. */
  const keep = async (cut: Cut, loci: ReadonlyMap<Ref, StructureElement.Loci> | undefined, on: boolean) => {
    const s = state();
    const b = engine.build();
    let any = false;
    for (const r of cut.targets) {
      const repr = cell(r);
      const structure = structureOf(repr);
      if (!structure) continue;
      const index = RepresentationClip.get(repr.transform.params)!.objects.findIndex((o) =>
        RepresentationClip.sameCut(o, cut.object),
      );
      if (index > MaxKeptIndex) {
        throw codedError(
          'struct.clipping.cannot-keep',
          `The cut is the ${index + 1}th on its representation: only the first ${MaxKeptIndex + 1} can keep atoms whole`,
        );
      }
      const bit = 1 << index;
      let layer = layerOf(s, repr);
      const before = layer;
      if (!loci) layer = withoutKept(layer, bit);
      else {
        for (const l of loci.values()) {
          if (StructureElement.Loci.isEmpty(l)) continue;
          layer = withBit(layer, StructureElement.Loci.remap(l, structure.root), bit, on);
        }
      }
      if (sameLayer(layer, before)) continue;
      any = true;
      writeLayer(s, b, repr, layer);
    }
    if (any) await b.commit();
    return any;
  };

  const keepWhole: StructCommand<{ ref: Ref; on: boolean; target?: TargetInput }> = {
    id: 'clipping.keep-whole',
    when: somethingLoaded,
    title: 'Keep atoms whole',
    category: 'Clipping',
    effect: 'commit',
    params: () => ({ ref: PD.Text(''), on: PD.Boolean(true), target: optional(PD.Value<TargetInput>('selection')) }),
    check: (args) => targetRefusal(targets, args.target as TargetInput | undefined),
    async run(args) {
      const cut = cutOf(args.ref);
      const r = targets.resolveLoci(args.target ?? 'selection');
      if (isEmptyResolution(r)) notFound(targets, r);
      if (!(await keep(cut, r.loci, args.on))) {
        return Unchanged(args.on ? 'Those atoms are already kept whole' : 'Those atoms are not kept whole');
      }
      return Changed(args.on ? 'Kept the atoms whole against the cut' : 'Let the atoms be cut');
    },
  };

  const release: StructCommand<{ ref: Ref }> = {
    id: 'clipping.release',
    when: somethingLoaded,
    title: 'Release kept atoms',
    category: 'Clipping',
    effect: 'commit',
    params: () => ({ ref: PD.Text('') }),
    async run(args) {
      if (!(await keep(cutOf(args.ref), undefined, false))) return Unchanged('The cut keeps nothing whole');
      return Changed('Released the atoms the cut kept whole');
    },
  };

  return { keep, keptCount, keepWhole, release };
}

export type KeepWhole = ReturnType<typeof keepWholeCommands>['keep'];
