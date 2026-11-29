/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Clipping's placement command (plugin › Tools › Clipping, `clipping.add`): a cut placed from a target, a node or
// everything, seen from the camera; `place` a cut that keeps a part (a slab, around a target).

import { Sphere3D } from '@molstar/core/math/geometry';
import type { StateObjectCell } from '@molstar/core/state';
import { Clip } from '@molstar/core/util/clip';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructureElement } from '@molstar/model/model/structure/structure/element';
import { RepresentationClip } from '@molstar/plugin/state/helpers/representation-clip';
import type { StructCommand } from '../../commands/types.js';
import { Changed, optional, Unchanged } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { TargetInput } from '../../selection/types.js';
import type { StructFeatureContext } from '../../spec.js';
import { targetRefusal } from '../selection/index.js';
import {
  changed,
  clippable,
  cutOf,
  cuts,
  placement,
  selected,
  somethingLoaded,
  state,
  toward,
  typeOf,
  under,
  underNode,
  write,
} from './context.js';
import { type CutPlace, CutPlaces, clippableCells, nearlyEqual, PlaceShapes, placeCut, placeKept } from './cuts.js';
import type { KeepWhole } from './keep-whole.js';
import { structureOf } from './kept.js';
import { checkParams, type CutParams, drawnSphere, newTag, ShapeLabels } from './params.js';

/** `clipping.add`: placed from the target's atoms (or a node's, or everything) toward the viewer. */
export function addCommand(ctx: StructFeatureContext, keep: KeepWhole) {
  const { targets, config } = ctx;

  type AddArgs = {
    target?: TargetInput;
    node?: Ref;
    everything?: boolean;
    types?: readonly string[];
    keepWhole?: boolean;
    place?: CutPlace;
    params?: CutParams;
  };
  const add: StructCommand<AddArgs, { ref: Ref }> = {
    id: 'clipping.add',
    when: somethingLoaded,
    title: 'Add a cut',
    category: 'Clipping',
    effect: 'commit',
    params: () => ({
      target: optional(PD.Value<TargetInput>('selection')),
      node: optional(PD.Text('')),
      everything: optional(PD.Boolean(false)),
      types: optional(PD.Value<readonly string[]>([])),
      keepWhole: optional(PD.Boolean(false)),
      place: optional(PD.Select<CutPlace>('slab', PD.arrayToOptions<CutPlace>([...CutPlaces]))),
      params: optional(PD.Value<CutParams>({})),
    }),
    // around keeps what is around a target: around everything would keep everything (plugin › Tools › Clipping, place)
    check: (args) =>
      args.place === 'around' &&
      (args.everything ||
        (args.target === undefined &&
          args.node === undefined &&
          !(args.params as CutParams | undefined)?.representations))
        ? 'Around keeps what is around a target: name a target or a node, not everything'
        : targetRefusal(targets, args.target as TargetInput | undefined),
    async run(args) {
      const p = args.params ?? {};
      // an unknown place is refused by its params' check (`invalid`)
      const place = args.place;
      if (place && p.shape && p.shape !== PlaceShapes[place]) {
        throw codedError(
          'struct.clipping.bad-params',
          `A ${place} cut is a ${ShapeLabels[PlaceShapes[place]].toLowerCase()}`,
          undefined,
          undefined,
          { field: 'params.shape' },
        );
      }
      let around: Sphere3D | undefined;
      let reprs: StateObjectCell[];
      let loci: ReadonlyMap<Ref, StructureElement.Loci> | undefined;
      if (p.representations) reprs = clippable(ctx, p.representations);
      else if (args.node !== undefined) reprs = underNode(ctx, args.node);
      else if (args.target !== undefined && !args.everything) {
        // any part of the live selection places it (`selected.ts`)
        ({ reprs, around, loci } = (await selected()).placeFrom(ctx, args.target, under(ctx)));
      } else reprs = clippableCells(state(ctx));
      if (args.types?.length) reprs = reprs.filter((c) => args.types!.includes(typeOf(c)));
      if (!reprs.length) throw codedError('struct.clipping.no-representation', 'There is nothing to cut');
      const full = reprs.find((c) => RepresentationClip.get(c.transform.params)!.objects.length >= Clip.MaxObjectCount);
      if (full) {
        throw codedError(
          'struct.clipping.full',
          `'${full.transform.ref}' has ${Clip.MaxObjectCount} cuts already: remove one first`,
        );
      }
      // what is drawn; before a first frame, the structures' bounds
      let drawn = drawnSphere(reprs);
      if (!drawn) {
        for (const r of reprs) {
          const s = structureOf(r)?.boundary.sphere;
          if (s) drawn = drawn ? Sphere3D.expandBySphere(Sphere3D(), drawn, s) : Sphere3D.clone(s);
        }
      }
      around ??= drawn;
      if (!around || !drawn) throw codedError('struct.clipping.no-representation', 'There is nothing to cut');
      const shape = place ? PlaceShapes[place] : (p.shape ?? 'plane');
      checkParams(p);
      const object = changed(
        ctx,
        place
          ? placeKept(place, around, toward(ctx), drawn, placement(ctx))
          : placeCut(shape, around, toward(ctx), drawn, placement(ctx)),
        { ...p, shape: undefined },
        () => 0,
      );
      // the same cut again returns the existing
      const same = cuts(ctx).find((c) => nearlyEqual(c.object, object, config.clipping.sameWithin));
      if (same)
        return {
          ...Unchanged(`The ${ShapeLabels[shape].toLowerCase()} cut is already there`),
          data: { ref: same.ref },
        };
      const tagged = { ...object, tag: newTag() };
      await write(
        ctx,
        reprs.map((repr) => ({ repr, next: tagged })),
      );
      let kept = '';
      if (args.keepWhole) {
        const cut = cutOf(ctx, tagged.tag);
        if (loci && (await keep(cut, loci, true))) kept = ', the target kept whole';
        else kept = ' (nothing kept whole: a node or everything has no atoms to keep)';
      }
      const what =
        place === 'slab'
          ? 'a slab (a box keeping its inside)'
          : place === 'around'
            ? 'a sphere keeping what is around the target'
            : `a ${ShapeLabels[shape].toLowerCase()} cut`;
      return {
        ...Changed(`Added ${what} through ${reprs.length} representation${reprs.length === 1 ? '' : 's'}${kept}`),
        data: { ref: tagged.tag },
      };
    },
  };
  return add;
}
