/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Scene } from '@molstar/graphics/gl/scene';
import type { PostprocessingProps } from '../passes/postprocessing.js';
import { isScreenEffect, type CanvasEffect } from './effect-list.js';

/** What an effect's reach depends on besides its value: the frame, and the camera's scale at the nearest depth */
export interface ReachView {
  /**
   * Pixels per world unit at the nearest depth drawn (`ImageTiles.pixelsPerUnit`): what a reach in world units covers
   * on screen at its widest; 0 where unknown (a reach in world units counts nothing)
   */
  readonly ppu: number;
  /** The device's pixels per CSS pixel: effects sized in CSS pixels (occlusion's resolution) scale by it */
  readonly pixelRatio: number;
  readonly frameWidth: number;
  readonly frameHeight: number;
  /**
   * The canvas's height in its drawing buffer's pixels, as laid out (`ImageTiles.laidOutHeight`): what effects sized in
   * CSS pixels of the canvas count an image's pixels by (multi-scale occlusion's levels: `SsaoPass.screenScale`, the
   * frame's height over it); the frame's where absent
   */
  readonly canvasHeight?: number;
  /** The camera's vertical field of view (radians) under a perspective; 0 or absent: orthographic */
  readonly fov?: number;
  /**
   * What of its reach an effect reading the context may keep in the tile (`contextReach`): `chainReach`'s budget, less
   * the output chain's reach for a compose producer; unbounded where unknown
   */
  readonly budget?: number;
}

/**
 * Illumination's reach, a pass before the chain: its paths (`paths`: a bounce starts where the last hit, the rays'
 * distance projected at the nearest depth a bounce, a texel's read) and its denoise (`denoise`: ±15 texels, the sum of
 * `DenoiseSteps`, read in the tile); the paths past a budget read the frame's context, past the frame its guard band
 */
export function illuminationReach(
  props: { readonly rayDistance: number; readonly bounces: number; readonly denoise: boolean },
  ppu: number,
) {
  return { paths: texelReach(props.rayDistance * ppu * props.bounces) + 1, denoise: props.denoise ? 15 : 0 };
}

/** A reach of a level texel `texel` frame pixels wide reading `texels` of them: whole pixels, rounded up */
export function texelReach(texels: number, texel = 1) {
  return Math.ceil(texels * texel - 1e-9);
}

/**
 * How far the effects on in `values` (the post-processing props: `enabled`, each effect's value by its id) read past a
 * pixel, in frame pixels (each descriptor's `reach`; none: it reads only its own pixel), and the overlap a tile needs
 * for all of them: the compose producers run side by side on the scene, the largest of theirs and of `base` (the
 * passes before the output chain: marking, the clip ghost, volumes) counts; the output chain's effects run one after
 * another on the composed image, theirs add up. Infinite where one reaches the whole frame. With `scene`, only the
 * effects that draw in it count (bloom's emissive mode where nothing is emissive does not). An effect reaching past
 * `budget` that can read the frame's context (`contextReach`, `FrameContext`) counts what stays in the tile and is
 * listed in `context`; one whose context is gathered from the tiles (`contextGathers`: bloom's, a render of every tile)
 * reads it only past `gatherBudget`, then keeping what `budget` does in the tile; a compose producer's budget is what the output chain (`chain`) leaves of it.
 * `guard`: how far past the frame the effects read the context's depths (`guardReach`)
 */
export function chainReach(
  effects: readonly CanvasEffect[],
  values: { readonly enabled: boolean; readonly [id: string]: any },
  view: ReachView,
  base = 0,
  scene?: Scene,
  budget = Number.POSITIVE_INFINITY,
  gatherBudget = budget,
) {
  const reaches: Record<string, number> = {};
  const context: string[] = [];
  let passes = base;
  let chain = 0;
  let guard = 0;
  if (values.enabled) {
    // the output chain's first: what is left of the budget is the compose producers'
    const reach = (e: CanvasEffect, less: number) => {
      const v = values[e.id];
      if (!e.reach || v === undefined || v?.name === 'off') return 0;
      if (scene && !drawsIn(e, v, values as PostprocessingProps, scene)) return 0;
      let r = Math.max(0, e.reach(v, view));
      const contextReach = 'contextReach' in e ? e.contextReach : undefined;
      // a context gathered from the tiles (a render of each) only past `gatherBudget`; read, it takes what the budget does
      const past = ('contextGathers' in e && e.contextGathers ? gatherBudget : budget) - less;
      if (r > past && contextReach) {
        r = Math.max(0, contextReach(v, { ...view, budget: budget - less }));
        context.push(e.id);
      }
      reaches[e.id] = r;
      const guardReach = 'guardReach' in e ? e.guardReach : undefined;
      if (guardReach) guard = Math.max(guard, guardReach(v, view));
      return r;
    };
    for (const e of effects) if (isScreenEffect(e)) chain += reach(e, 0);
    for (const e of effects) if (!isScreenEffect(e)) passes = Math.max(passes, reach(e, chain));
  }
  return { reaches, overlap: passes + chain, context, chain, guard };
}

/** Whether `effect` of value `value` draws in `scene` (the draw path's) */
function drawsIn(effect: CanvasEffect, value: unknown, props: PostprocessingProps, scene: Scene) {
  return isScreenEffect(effect)
    ? effect.isEnabled(value, scene)
    : effect.isActive(props, { scene, path: 'draw', ignoreOutline: false });
}
