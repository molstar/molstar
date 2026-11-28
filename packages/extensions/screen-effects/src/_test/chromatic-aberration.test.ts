/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  Canvas3DParams,
  type Canvas3DProps,
  effectProps,
  getCanvas3DParams,
  getEffectValue,
} from '@molstar/graphics/canvas3d/canvas3d';
import { DefaultCanvasEffects } from '@molstar/graphics/canvas3d/effects/default';
import { EffectList } from '@molstar/graphics/canvas3d/effects/effect-list';
import { hasGlslProgram } from '@molstar/graphics/gl/extend/webgl';
import { hasWgslProgram } from '@molstar/graphics/gl/extend/webgpu';
import {
  ChromaticAberration,
  ChromaticAberrationEffect,
  ChromaticAberrationParams,
  ColorGrading,
  ColorGradingEffect,
  ColorVision,
  ColorVisionEffect,
  DepthTint,
  DepthTintEffect,
  Dither,
  DitherEffect,
  MotionBlur,
  MotionBlurEffect,
  Pixelate,
  PixelateEffect,
  ScreenEffects,
  Vignette,
  VignetteEffect,
} from '../index.js';

describe('the screen effects', () => {
  it('register their programs on both backends where imported', () => {
    expect(hasGlslProgram('chromatic-aberration')).toBe(true);
    expect(hasWgslProgram('chromatic-aberration')).toBe(true);
    expect(hasGlslProgram('motion-blur')).toBe(true);
    expect(hasWgslProgram('motion-blur')).toBe(true);
    expect(hasGlslProgram('color-grading')).toBe(true);
    expect(hasWgslProgram('color-grading')).toBe(true);
    expect(hasGlslProgram('vignette')).toBe(true);
    expect(hasWgslProgram('vignette')).toBe(true);
    expect(hasGlslProgram('color-vision')).toBe(true);
    expect(hasWgslProgram('color-vision')).toBe(true);
    expect(hasGlslProgram('depth-tint')).toBe(true);
    expect(hasWgslProgram('depth-tint')).toBe(true);
    expect(hasGlslProgram('dither')).toBe(true);
    expect(hasWgslProgram('dither')).toBe(true);
    expect(hasGlslProgram('pixelate')).toBe(true);
    expect(hasWgslProgram('pixelate')).toBe(true);
  });

  it('are listed by their registry entries', () => {
    expect(ChromaticAberration.canvas3d?.effects).toEqual([ChromaticAberrationEffect]);
    expect(ScreenEffects.canvas3d?.effects).toEqual([
      MotionBlurEffect,
      DepthTintEffect,
      ColorGradingEffect,
      ChromaticAberrationEffect,
      VignetteEffect,
      PixelateEffect,
      DitherEffect,
      ColorVisionEffect,
    ]);
    expect(Dither.canvas3d?.effects).toEqual([DitherEffect]);
    expect(Pixelate.canvas3d?.effects).toEqual([PixelateEffect]);
    expect(DepthTint.canvas3d?.effects).toEqual([DepthTintEffect]);
    expect(ColorGrading.canvas3d?.effects).toEqual([ColorGradingEffect]);
    expect(ColorVision.canvas3d?.effects).toEqual([ColorVisionEffect]);
    expect(Vignette.canvas3d?.effects).toEqual([VignetteEffect]);
    expect(MotionBlur.canvas3d?.effects).toEqual([MotionBlurEffect]);
  });

  it('run on the composed image after DOF, before antialiasing; their settings where listed', () => {
    const effects = new EffectList([
      ...DefaultCanvasEffects,
      ColorVisionEffect,
      VignetteEffect,
      ChromaticAberrationEffect,
      ColorGradingEffect,
      MotionBlurEffect,
      DepthTintEffect,
      DitherEffect,
      PixelateEffect,
    ]);
    // the groups: optics (DOF, motion blur), color (the built-in tone mapping, the depth tint, then grading), look (chromatic
    // aberration, then the vignette after its fringe), antialias, final (sharpening, pixelate and the dither after it,
    // then the colour vision simulation: last of all)
    expect(effects.screen.map((e) => e.id)).toEqual([
      'dof',
      'motionBlur',
      'toneMapping',
      'depthTint',
      'colorGrading',
      'chromaticAberration',
      'vignette',
      'antialiasing',
      'sharpening',
      'pixelate',
      'dither',
      'colorVision',
    ]);
    const params = getCanvas3DParams(effects).postprocessing.params as PD.Params;
    expect(params.chromaticAberration).toBe(ChromaticAberrationEffect.param);
    const without = getCanvas3DParams(new EffectList(DefaultCanvasEffects)).postprocessing.params as PD.Params;
    expect(without.chromaticAberration).toBeUndefined();
  });

  it('sets and reads its value, typed, off until set', () => {
    const props = PD.getDefaultValues(Canvas3DParams) as Canvas3DProps;
    expect(getEffectValue(props, ChromaticAberrationEffect)).toBeUndefined();
    const on = { name: 'on' as const, params: { ...PD.getDefaultValues(ChromaticAberrationParams), strength: 2 } };
    const change = effectProps(ChromaticAberrationEffect, on);
    Object.assign(props.postprocessing, change.postprocessing);
    expect(getEffectValue(props, ChromaticAberrationEffect)).toEqual(on);
    expect(ChromaticAberrationEffect.isEnabled(on, undefined as never)).toBe(true);
    expect(ChromaticAberrationEffect.isEnabled({ ...on, params: { strength: 0 } }, undefined as never)).toBe(false);
    expect(ChromaticAberrationEffect.isEnabled({ name: 'off', params: {} }, undefined as never)).toBe(false);
  });
});
