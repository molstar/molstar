/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { Scene } from '@molstar/graphics/gl/scene';
import { describe, expect, it } from 'vitest';
import { getHdrColorType, isHdrRequired } from '../hdr.js';
import { PostprocessingParams, type PostprocessingProps } from '../postprocessing.js';

const defaults = PD.getDefaultValues(PostprocessingParams);
const scene = (emissiveAverage: number) => ({ emissiveAverage, opacityAverage: 1 }) as unknown as Scene;
const props = (p: Partial<PostprocessingProps> = {}) => ({ ...defaults, ...p }) as PostprocessingProps;
const on = (param: PD.Mapped<any>) => ({ name: 'on', params: param.map('on').defaultValue }) as never;
const bloomOff = { bloom: { name: 'off', params: {} } } as Partial<PostprocessingProps>;

describe('the HDR colour chain', () => {
  it('draws into half-float colour targets where the context renders into and filters them, else 8-bit', () => {
    const graphics = (halfFloatRenderTarget: boolean, halfFloatTextureLinear: boolean) =>
      ({ capabilities: { halfFloatRenderTarget, halfFloatTextureLinear } }) as unknown as GraphicsContext;
    expect(getHdrColorType(graphics(true, true))).toBe('fp16');
    expect(getHdrColorType(graphics(true, false))).toBe('uint8');
    expect(getHdrColorType(graphics(false, true))).toBe('uint8');
  });

  it('is required at the defaults only where something is emissive (bloom on, emissive mode)', () => {
    expect(isHdrRequired(props(), scene(0))).toBe(false);
    expect(isHdrRequired(props(), scene(0.5))).toBe(true);
    expect(isHdrRequired(props(bloomOff), scene(0.5))).toBe(false);
  });

  it('is required while bloom or the glow light draws, not where they draw nothing', () => {
    const bloom = props({ bloom: on(PostprocessingParams.bloom) });
    expect(isHdrRequired(bloom, scene(0))).toBe(false);
    expect(isHdrRequired(bloom, scene(0.1))).toBe(true);
    const glow = props({ ...bloomOff, glowLight: on(PostprocessingParams.glowLight) });
    expect(isHdrRequired(glow, scene(0))).toBe(false);
    expect(isHdrRequired(glow, scene(0.1))).toBe(true);
    // post-processing off: nothing draws
    expect(isHdrRequired({ ...glow, enabled: false }, scene(0.1))).toBe(false);
  });
});
