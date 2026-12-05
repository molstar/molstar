/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { ShaderCode } from '@molstar/graphics/gl/shader-code';
import type { ScreenEffect } from '../../effects/effect.js';
import { PassRegistry, type PassSet } from '../pass-set.js';
import { getUnsupportedReasons } from '../supported-props.js';

const code = (name: string) => ({ name }) as unknown as ShaderCode;

/** a context drawing the programs of `supported` only */
function context(supported: string[]) {
  return {
    capabilities: { backend: 'webgl' },
    isProgramSupported: (c: ShaderCode) => supported.includes((c as unknown as { name: string }).name),
  } as unknown as GraphicsContext;
}

function effect(id: string, programs: ShaderCode[], programsFor?: ScreenEffect['programsFor']): ScreenEffect {
  return {
    id,
    param: PD.Boolean(false),
    stage: 'look',
    order: 0,
    reads: [],
    programs,
    programsFor,
    isEnabled: () => true,
    create: () => ({ plan() {}, setSize() {}, getByteCount: () => 0, dispose() {} }),
  };
}

describe('getUnsupportedReasons', () => {
  it("tells the effects and passes the device can't draw, whatever the props; an absent pass not", () => {
    const effects = [
      effect('glow', [code('glow')]),
      effect('fringe', [code('fringe')]),
      // two modes, one drawn: not reported
      effect('aa', [code('fxaa'), code('smaa')], () => []),
      // no mode drawn: reported
      effect('sharp', [code('cas-a'), code('cas-b')], () => []),
    ];
    const passes = new PassRegistry({
      multiSample: { programs: [code('compose')] } as unknown as PassSet['multiSample'],
      illumination: {
        getUnsupportedReason: () => 'missing floatRenderTarget',
      } as unknown as PassSet['illumination'],
    });
    const reasons = getUnsupportedReasons(context(['fringe', 'fxaa']), effects, passes);
    expect(Object.keys(reasons).sort()).toEqual(['glow', 'illumination', 'multiSample', 'sharp']);
    expect(reasons.glow).toBe('not supported by the graphics backend (webgl)');
    expect(reasons.illumination).toBe('not supported by this device (missing floatRenderTarget)');

    // the passes absent from the context's set: not drawn, not reported
    expect(getUnsupportedReasons(context(['fringe', 'fxaa']), [], new PassRegistry())).toEqual({});
    // everything drawn
    const all = ['glow', 'fringe', 'fxaa', 'smaa', 'cas-a', 'cas-b', 'compose'];
    const drawn = new PassRegistry({
      multiSample: { programs: [code('compose')] } as unknown as PassSet['multiSample'],
    });
    expect(getUnsupportedReasons(context(all), effects, drawn)).toEqual({});
  });
});
