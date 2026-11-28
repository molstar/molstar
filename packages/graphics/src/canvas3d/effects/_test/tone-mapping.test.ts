/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Scene } from '@molstar/graphics/gl/scene';
import { hasGlslProgram } from '@molstar/graphics/gl/extend/webgl';
import { hasWgslProgram } from '@molstar/graphics/gl/extend/webgpu';
import { isHdrRequired } from '../../passes/hdr.js';
import { PostprocessingParams, type PostprocessingProps } from '../../passes/postprocessing.js';
import { DefaultEffects } from '../default.js';
import { ToneMappingParams } from '../params.js';
import { ToneMappingEffect } from '../tone-mapping.js';

describe('tone mapping, the output step', () => {
  it('is built in, off by default: the images as without it', () => {
    expect(DefaultEffects).toContain(ToneMappingEffect);
    expect(PD.getDefaultValues(PostprocessingParams).toneMapping.name).toBe('off');
    expect(hasGlslProgram('tone-mapping')).toBe(true);
    expect(hasWgslProgram('tone-mapping')).toBe(true);
  });

  it('draws when on, at any setting (no identity)', () => {
    const scene = undefined as never;
    expect(ToneMappingEffect.isEnabled({ name: 'off', params: {} }, scene)).toBe(false);
    const params = PD.getDefaultValues(ToneMappingParams);
    expect(params).toEqual({ operator: 'neutral', exposure: 0, white: 1 });
    expect(ToneMappingEffect.isEnabled({ name: 'on', params }, scene)).toBe(true);
  });

  it('is first in the colour group (before the depth tint and grading), per sample', () => {
    expect(ToneMappingEffect.stage).toBe('color');
    expect(ToneMappingEffect.classes).toEqual(['tone']);
    expect(ToneMappingEffect.before).toEqual(['tint', 'grade']);
    expect(ToneMappingEffect.phase ?? 'sample').toBe('sample');
  });

  it('keeps the light above 1 while on (the chain half-float)', () => {
    const defaults = PD.getDefaultValues(PostprocessingParams);
    const scene = { emissiveAverage: 0, opacityAverage: 1 } as unknown as Scene;
    const props = (p: Partial<PostprocessingProps>) => ({ ...defaults, ...p }) as PostprocessingProps;
    expect(isHdrRequired(props({}), scene)).toBe(false);
    const on = { name: 'on', params: PD.getDefaultValues(ToneMappingParams) } as const;
    expect(isHdrRequired(props({ toneMapping: on }), scene)).toBe(true);
    expect(isHdrRequired(props({ toneMapping: on, enabled: false }), scene)).toBe(false);
  });
});
