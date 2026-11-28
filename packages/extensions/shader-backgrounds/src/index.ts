/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Backgrounds drawn by a fragment shader of the user's, on the canvas's effect API: an underlay effect
// (`ScreenEffect.underlay`) whose program is written at runtime (`@molstar/graphics/gl/runtime-program`)

import type { PluginRegistryEntry } from '@molstar/plugin/spec';
import { ShaderBackgroundEffect } from './effect.js';

export {
  createShaderBackgroundEffect,
  getShaderBackgroundState,
  ShaderBackgroundEffect,
  ShaderBackgroundId,
  type ShaderBackgroundParams,
  type ShaderBackgroundProps,
  type ShaderBackgroundState,
  type ShaderBackgroundValues,
} from './effect.js';
export {
  AuroraPreset,
  CloudsPreset,
  DefaultShaderBackgroundPresets,
  type ShaderBackgroundPreset,
  SkyPreset,
  SpotlightPreset,
  StarsPreset,
  WavesPreset,
} from './presets.js';
export { parseSourceFile, type ResolvedSource, resolveSource, type ShaderBackgroundSource } from './sources.js';
export {
  type BackgroundLanguage,
  type BackgroundSources,
  getSourceReads,
  MaxSourceLength,
  type SourceReads,
  wrapSource,
} from './wrapper.js';

/** The shader background listed by the plugin's canvas (`PluginContext.canvas3dEffects`), off until turned on */
export const ShaderBackground: PluginRegistryEntry = { canvas3d: { effects: [ShaderBackgroundEffect] } };
