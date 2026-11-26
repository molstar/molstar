/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `scene.pick` (plugin › Interaction, Pick): what is under a point of a view, or along a ray, as a target at a level
// and its label: a view's own pick (the measure tool's, a plot's, a host's), headless through the attached canvas
// (its pick pass, every backend: `asyncIdentify`). A read: nothing changes. The scene feature's lazy chunk (its stub
// in `index.ts`); the label is the hover's registry's when composed.

import { Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
import { Ray3D } from '@molstar/core/math/geometry/primitives/ray3d';
import type { Transparency } from '@molstar/graphics/theme/transparency';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { CommandRuns } from '../../commands/lazy.js';
import type { StructCommand } from '../../commands/types.js';
import type { HoverModel } from '../../models/hover.js';
import { Unchanged } from '../../models/scene-edit.js';
import { codedError } from '../../reporting/errors.js';
import { pickingLevel, pickTarget } from '../../selection/pick.js';
import type { Granularity, Target } from '../../selection/types.js';
import type { StructFeatureContext } from '../../spec.js';

type V3 = readonly [number, number, number];

/** Exactly one of a point (CSS px from the view's top-left, as the canvas's pointer gives them) and a ray. */
export interface ScenePickArgs {
  readonly view?: string;
  readonly point?: readonly [x: number, y: number];
  readonly ray?: { readonly origin: V3; readonly direction: V3 };
  /** The level the atoms are made a target at (default `config.interaction.granularity.hover`). */
  readonly granularity?: Granularity;
}

/** What is there: exact atoms at the level, its label as text, where the pick hit. */
export interface ScenePick {
  readonly target: Target;
  readonly label: string;
  readonly position: V3;
}

export function pickRuns(ctx: StructFeatureContext): CommandRuns {
  const { engine, config } = ctx;
  const nothing = { ...Unchanged('Nothing there'), data: null };

  const pick: StructCommand<ScenePickArgs, ScenePick | null>['run'] = async (args) => {
    if ((args.view ?? config.views.defaultId) !== config.views.defaultId)
      throw codedError('struct.view.not-found', `No view '${args.view}'`);
    const canvas = engine.canvas3d;
    if (!canvas) throw codedError('struct.view.none', 'No view is attached');
    const at = args.ray
      ? Ray3D.create(Vec3.create(...args.ray.origin), Vec3.create(...args.ray.direction))
      : Vec2.create(args.point![0], args.point![1]);
    const hit = await canvas.asyncIdentify(at)?.wait();
    if (!hit) return nothing;
    const { loci, repr } = canvas.getLoci(hit.id);
    // a pick buffer older than a hide: what is not drawn is not there
    if (repr && !repr.state.visible) return nothing;
    if (!StructureElement.Loci.is(loci) || StructureElement.Loci.isEmpty(loci)) return nothing;
    // hidden by a transparency (`representation.hide`): the last layer over it says
    if (repr && transparencyAt(repr.state.transparency, loci) >= 1) return nothing;
    const target = pickTarget(
      engine,
      loci,
      args.granularity ?? pickingLevel(ctx.models, config.interaction.granularity.hover),
    );
    if (!target) return nothing;
    const hover = (ctx.models as unknown as { hover?: HoverModel }).hover;
    const label = hover?.labelOf(target, 'canvas') ?? '';
    const p = hit.position;
    return { changed: false, message: label || 'Picked', data: { target, label, position: [p[0], p[1], p[2]] } };
  };
  return { 'scene.pick': pick as unknown as CommandRuns['scene.pick'] };
}

/** The transparency the representation's layers give the picked atoms: the last layer over them wins. */
function transparencyAt(t: Transparency | undefined, loci: StructureElement.Loci): number {
  let value = 0;
  for (const layer of t?.layers ?? [])
    if (StructureElement.Loci.is(layer.loci) && StructureElement.Loci.areIntersecting(layer.loci, loci))
      value = layer.value;
  return value;
}
