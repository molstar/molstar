/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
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
  /** The device's pixels per CSS pixel: effects sized in CSS pixels (an outline's scale) scale by it */
  readonly pixelRatio: number;
  readonly frameWidth: number;
  readonly frameHeight: number;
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
 * listed in `context`
 */
export function chainReach(
  effects: readonly CanvasEffect[],
  values: { readonly enabled: boolean; readonly [id: string]: any },
  view: ReachView,
  base = 0,
  scene?: Scene,
  budget = Number.POSITIVE_INFINITY,
) {
  const reaches: Record<string, number> = {};
  const context: string[] = [];
  let passes = base;
  let chain = 0;
  if (values.enabled) {
    for (const e of effects) {
      const v = values[e.id];
      if (!e.reach || v === undefined || v?.name === 'off') continue;
      if (scene && !drawsIn(e, v, values as PostprocessingProps, scene)) continue;
      let r = Math.max(0, e.reach(v, view));
      const contextReach = 'contextReach' in e ? e.contextReach : undefined;
      if (r > budget && contextReach) {
        r = Math.max(0, contextReach(v, view));
        context.push(e.id);
      }
      reaches[e.id] = r;
      if (isScreenEffect(e)) chain += r;
      else passes = Math.max(passes, r);
    }
  }
  return { reaches, overlap: passes + chain, context };
}

/** Whether `effect` of value `value` draws in `scene` (the draw path's) */
function drawsIn(effect: CanvasEffect, value: unknown, props: PostprocessingProps, scene: Scene) {
  return isScreenEffect(effect)
    ? effect.isEnabled(value, scene)
    : effect.isActive(props, { scene, path: 'draw', ignoreOutline: false });
}
