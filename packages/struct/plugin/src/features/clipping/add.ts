/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Clipping's placement command (plugin › Tools › Clipping, `clipping.add`): a cut placed from a target, a node or
// everything, seen from the camera; `place` a cut that keeps a part (a slab, around a target: a sphere, or the closed
// shape `params.shape` names); `drawn` a cut drawn on the view (a press and a release: `draw.ts`), one step.

import { Sphere3D } from '@molstar/core/math/geometry';
import type { StateObjectCell } from '@molstar/core/state';
import { Clip } from '@molstar/core/util/clip';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructureElement } from '@molstar/model/model/structure/structure/element';
import { RepresentationClip } from '@molstar/engine/state/helpers/representation-clip';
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
import {
  type CutPlace,
  CutPlaces,
  clippableCells,
  nearlyEqual,
  PlaceShapes,
  placeCut,
  placeKept,
  reshape,
} from './cuts.js';
import type { KeepWhole } from './keep-whole.js';
import { structureOf } from './kept.js';
import { drawFrame, drawnCut } from './draw.js';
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
    /** Drawn on the view: the press and the release (CSS px from its top-left); its shape `params.shape`. */
    drawn?: { readonly from: readonly [number, number]; readonly to: readonly [number, number] };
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
      drawn: optional(PD.Value<{ from: [number, number]; to: [number, number] } | undefined>(undefined)),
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
    usesCanvas: (args) => !!args.drawn,
    async run(args) {
      const p = args.params ?? {};
      // an unknown place is refused by its params' check (`invalid`)
      const place = args.place;
      // around keeps the inside of any closed shape; a plane has none
      if (place === 'around' && p.shape === 'plane') {
        throw codedError(
          'struct.clipping.bad-params',
          'A plane has no inside: around needs a closed shape',
          undefined,
          undefined,
          {
            field: 'params.shape',
          },
        );
      }
      if (place === 'slab' && p.shape && p.shape !== PlaceShapes[place]) {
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
      const shape = place === 'slab' ? 'cube' : (p.shape ?? (place ? PlaceShapes[place] : 'plane'));
      checkParams(p);
      let given: CutParams = { ...p, shape: undefined };
      if (args.drawn && shape === 'infiniteCone') {
        throw codedError(
          'struct.clipping.bad-params',
          'A cone is placed, not drawn: draw another shape',
          undefined,
          undefined,
          {
            field: 'params.shape',
          },
        );
      }
      if (args.drawn) {
        // the engine's depth pick under the press, else the plane through what is drawn (`draw.ts`)
        const canvas = ctx.engine.canvas3d;
        if (!canvas) throw codedError('struct.view.none', 'No view is attached: a drawn cut needs one');
        const frame = await drawFrame(canvas, args.drawn.from, drawn.center);
        given = { ...drawnCut(shape, frame, args.drawn.to, drawn, placement(ctx)), ...given, shape: undefined };
      }
      const kept = place ? placeKept(place, around, toward(ctx), drawn, placement(ctx)) : undefined;
      const object = changed(
        ctx,
        kept
          ? reshape(kept, shape, kept.scale[0], placement(ctx))
          : placeCut(shape, around, toward(ctx), drawn, placement(ctx)),
        given,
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
      let whole = '';
      if (args.keepWhole) {
        const cut = cutOf(ctx, tagged.tag);
        if (loci && (await keep(cut, loci, true))) whole = ', the target kept whole';
        else whole = ' (nothing kept whole: a node or everything has no atoms to keep)';
      }
      const what =
        place === 'slab'
          ? 'a slab (a box keeping its inside)'
          : place === 'around'
            ? `a ${ShapeLabels[shape].toLowerCase()} keeping what is around the target`
            : `a ${ShapeLabels[shape].toLowerCase()} cut${args.drawn ? ' drawn on the view' : ''}`;
      return {
        ...Changed(`Added ${what} through ${reprs.length} representation${reprs.length === 1 ? '' : 's'}${whole}`),
        data: { ref: tagged.tag },
      };
    },
  };
  return add;
}
