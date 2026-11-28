/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Screen effects of the canvas written outside graphics, on its public effect API (`ScreenEffect`,
// `@molstar/graphics/canvas3d/effects/effect`; programs through `@molstar/graphics/gl/extend/*`): each a descriptor the
// canvas lists (`Canvas3D.effects`, `Canvas3DOptions.effects`) and a plugin registry entry listing it

import type { PluginRegistryEntry } from '@molstar/plugin/spec';
import { ChromaticAberrationEffect } from './chromatic-aberration/effect.js';
import { ColorGradingEffect } from './color-grading/effect.js';
import { ColorVisionEffect } from './color-vision/effect.js';
import { DepthTintEffect } from './depth-tint/effect.js';
import { DitherEffect } from './dither/effect.js';
import { MotionBlurEffect } from './motion-blur/effect.js';
import { PixelateEffect } from './pixelate/effect.js';
import { VignetteEffect } from './vignette/effect.js';

export {
  ChromaticAberrationEffect,
  ChromaticAberrationParam,
  ChromaticAberrationParams,
  type ChromaticAberrationProps,
} from './chromatic-aberration/effect.js';
export {
  ColorGradingEffect,
  ColorGradingParam,
  ColorGradingParams,
  type ColorGradingProps,
} from './color-grading/effect.js';
export {
  type ColorVisionDeficiency,
  ColorVisionEffect,
  ColorVisionParam,
  ColorVisionParams,
  ColorVisionPresets,
  type ColorVisionProps,
  getColorVisionMatrix,
} from './color-vision/effect.js';
export { DepthTintEffect, DepthTintParam, DepthTintParams, type DepthTintProps } from './depth-tint/effect.js';
export { DitherEffect, DitherParam, DitherParams, type DitherProps } from './dither/effect.js';
export { type MachadoDeficiency, MachadoMatrices } from './color-vision/machado.js';
export { MotionBlurEffect, MotionBlurParam, MotionBlurParams, type MotionBlurProps } from './motion-blur/effect.js';
export { PixelateEffect, PixelateParam, PixelateParams, type PixelateProps } from './pixelate/effect.js';
export { VignetteEffect, VignetteParam, VignetteParams, type VignetteProps } from './vignette/effect.js';

/** Chromatic aberration listed by the plugin's canvas (`PluginContext.canvas3dEffects`), off until turned on */
export const ChromaticAberration: PluginRegistryEntry = { canvas3d: { effects: [ChromaticAberrationEffect] } };

/** Camera motion blur listed by the plugin's canvas (`PluginContext.canvas3dEffects`), off until turned on */
export const MotionBlur: PluginRegistryEntry = { canvas3d: { effects: [MotionBlurEffect] } };

/** Colour grading (exposure, contrast, saturation, gamma) listed by the plugin's canvas, off until turned on */
export const ColorGrading: PluginRegistryEntry = { canvas3d: { effects: [ColorGradingEffect] } };

/** A vignette (the edges darkened toward a color) listed by the plugin's canvas, off until turned on */
export const Vignette: PluginRegistryEntry = { canvas3d: { effects: [VignetteEffect] } };

/** Colour vision simulation (protanopia, deuteranopia, tritanopia, achromatopsia) listed, off until turned on */
export const ColorVision: PluginRegistryEntry = { canvas3d: { effects: [ColorVisionEffect] } };

/** A depth tint (the scene toward a colour with distance) listed by the plugin's canvas, off until turned on */
export const DepthTint: PluginRegistryEntry = { canvas3d: { effects: [DepthTintEffect] } };

/** Dither and grain (debanded gradients, film grain) listed by the plugin's canvas, off until turned on */
export const Dither: PluginRegistryEntry = { canvas3d: { effects: [DitherEffect] } };

/** Pixelate (the image in blocks, optionally few colour levels) listed by the plugin's canvas, off until turned on */
export const Pixelate: PluginRegistryEntry = { canvas3d: { effects: [PixelateEffect] } };

/** Every effect of the extension, listed by the plugin's canvas, each off until turned on */
export const ScreenEffects: PluginRegistryEntry = {
  canvas3d: {
    effects: [
      MotionBlurEffect,
      DepthTintEffect,
      ColorGradingEffect,
      ChromaticAberrationEffect,
      VignetteEffect,
      PixelateEffect,
      DitherEffect,
      ColorVisionEffect,
    ],
  },
};
