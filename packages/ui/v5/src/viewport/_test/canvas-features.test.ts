/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Canvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import { DofEffect } from '@molstar/graphics/canvas3d/effects/dof';
import { EffectList } from '@molstar/graphics/canvas3d/effects/effect-list';
import { PassRegistry, type PassSet } from '@molstar/graphics/canvas3d/passes/pass-set';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginContext } from '@molstar/engine/context';
import { getParamDisabledReason } from '../../controls/parameters.js';
import { canvasSettingsKey, limitCanvasSettings } from '../canvas-features.js';

/** a plugin with `passes` composed, DOF listed, on a WebGL context drawing every program, short of what tracing needs */
function plugin(passes: PassSet, supported = true) {
  return {
    canvas3dPasses: new PassRegistry(passes),
    canvas3dEffects: new EffectList([DofEffect]),
    canvas3d: {
      graphics: { capabilities: { backend: 'webgl' }, isProgramSupported: () => supported },
    },
  } as unknown as PluginContext;
}

const Illumination = { getUnsupportedReason: () => 'missing floatRenderTarget' } as unknown as PassSet['illumination'];
const MultiSample = { programs: [] } as unknown as PassSet['multiSample'];

describe('the classic canvas settings, as the canvas draws them', () => {
  it("hide the passes the context does not compose, disable what the device can't draw", () => {
    const params = { ...Canvas3DParams } as unknown as Record<string, PD.Any>;
    const postprocessing = { ...Canvas3DParams.postprocessing.params } as Record<string, PD.Any>;
    limitCanvasSettings(plugin({ illumination: Illumination }), [params, postprocessing]);
    // multi-sampling and volumes not composed: hidden
    expect(params.multiSample.isHidden).toBe(true);
    expect(params.volumeResolutionScale.isHidden).toBe(true);
    // illumination composed, the device without what it needs: disabled with the reason
    expect(params.illumination.isHidden).toBeFalsy();
    expect(getParamDisabledReason(params.illumination)).toBe(
      'Not supported by this device (missing floatRenderTarget).',
    );
    // a copy marked, not the shared param
    expect(getParamDisabledReason(Canvas3DParams.illumination as PD.Any)).toBeUndefined();
    expect(getParamDisabledReason(postprocessing.dof)).toBeUndefined();

    // the device drawing no program: the listed effect disabled too
    const pp = { ...Canvas3DParams.postprocessing.params } as Record<string, PD.Any>;
    limitCanvasSettings(plugin({ multiSample: MultiSample }, false), [pp]);
    expect(getParamDisabledReason(pp.dof)).toBe('Not supported by the graphics backend (webgl).');
  });

  it('key what they read besides the effects: the passes composed, the backend', () => {
    expect(canvasSettingsKey(plugin({ illumination: Illumination }))).toBe('illumination|webgl');
    expect(canvasSettingsKey(plugin({ multiSample: MultiSample }))).toBe('multiSample|webgl');
  });
});
