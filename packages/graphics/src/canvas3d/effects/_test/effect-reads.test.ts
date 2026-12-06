/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Scene } from '@molstar/graphics/gl/scene';
import { PostprocessingParams, PostprocessingPass } from '../../passes/postprocessing.js';
import type { FrameProductKey } from '../../passes/products.js';
import { DofEffect } from '../dof.js';
import { readsProduct, type ScreenEffect } from '../effect.js';

/** an effect not built in, on where its value is true, reading `reads` */
function effect(id: string, reads: FrameProductKey[]): ScreenEffect {
  return {
    id,
    param: PD.Boolean(false),
    stage: 'look',
    order: 0,
    reads,
    programs: [],
    isEnabled: (on: boolean) => on,
    create: () => ({ plan() {}, setSize() {}, getByteCount: () => 0, dispose() {} }),
  };
}

const scene = { opacityAverage: 1 } as unknown as Scene;

describe('the products effects read', () => {
  it('are drawn where an effect reading them draws: not where off, not read, unlisted or post-processing off', () => {
    const fog = effect('fog', ['transparentDepth']);
    const tint = effect('tint', []);
    const props = { enabled: true, fog: true, tint: true };
    expect(readsProduct([fog, tint], 'transparentDepth', props, scene)).toBe(true);
    expect(readsProduct([fog, tint], 'transparentDepth', { ...props, fog: false }, scene)).toBe(false);
    expect(readsProduct([tint], 'transparentDepth', props, scene)).toBe(false);
    expect(readsProduct([fog], 'transparentDepth', { ...props, enabled: false }, scene)).toBe(false);
    // no value: not drawn
    expect(readsProduct([fog], 'transparentDepth', { enabled: true }, scene)).toBe(false);
  });

  it('decide whether a frame draws the transparent depth: an outside effect, DOF only where listed', () => {
    const defaults = PD.getDefaultValues(PostprocessingParams);
    const fog = effect('fog', ['transparentDepth']);
    const withFog = { ...defaults, fog: true } as typeof defaults;
    expect(PostprocessingPass.isTransparentDepthRequired(scene, withFog, [fog])).toBe(true);
    expect(PostprocessingPass.isTransparentDepthRequired(scene, withFog, [])).toBe(false);
    const dof = { ...defaults, dof: { name: 'on', params: PD.getDefaultValues(DofEffect.param.map('on')) } };
    expect(PostprocessingPass.isTransparentDepthRequired(scene, dof as typeof defaults, [DofEffect])).toBe(true);
    expect(PostprocessingPass.isTransparentDepthRequired(scene, dof as typeof defaults, [])).toBe(false);
  });
});
