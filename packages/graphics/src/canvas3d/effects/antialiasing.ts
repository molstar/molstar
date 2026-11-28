/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { createAntialiasingEffect } from './antialiasing-effect.js';
import { FxaaMode } from './fxaa-mode.js';
import { SmaaMode } from './smaa-mode.js';

export {
  type AntialiasingMode,
  type AnyAntialiasingMode,
  AntialiasingParam,
  type AntialiasingProps,
  createAntialiasingEffect,
} from './antialiasing-effect.js';
export { FxaaMode } from './fxaa-mode.js';
export { SmaaMode } from './smaa-mode.js';

/**
 * FXAA or SMAA, per sample (smoothed before the samples average: without, the average has feathery edges); a bundle
 * drawing one of them lists `createAntialiasingEffect([FxaaMode])` (or `SmaaMode`) instead
 */
export const AntialiasingEffect = createAntialiasingEffect([FxaaMode, SmaaMode]);
