/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Backgrounds drawn by a fragment shader, a choice of presets (an app adds its own), on the canvas's effect API: an
// underlay effect (`ScreenEffect.underlay`) whose program is written at runtime (`@molstar/graphics/gl/runtime-program`)

import type { PluginRegistryEntry } from '@molstar/engine/spec';
import { DefaultShaderBackgroundPresets } from './presets.js';
import { ShaderBackgroundPresets } from './registry.js';

export {
  createShaderBackgroundEffect,
  getShaderBackgroundState,
  ShaderBackgroundEffect,
  ShaderBackgroundId,
  type ShaderBackgroundParams,
  type ShaderBackgroundPresetValue,
  type ShaderBackgroundProps,
  type ShaderBackgroundState,
  type ShaderBackgroundValues,
} from './effect.js';
export { BiologyShaderBackgroundPresets, BloodPreset, CellPreset, TissuePreset } from './biology-presets.js';
export {
  CloudsPreset,
  DefaultShaderBackgroundPresets,
  type ShaderBackgroundPreset,
  SkyPreset,
  SpotlightPreset,
  StarsPreset,
  WavesPreset,
} from './presets.js';
export {
  type BackgroundParam,
  type BackgroundParams,
  checkBackgroundParams,
} from './params.js';
export { ShaderBackgroundPresetKind, ShaderBackgroundPresets } from './registry.js';
export {
  type BackgroundLanguage,
  type BackgroundSources,
  getSourceReads,
  type SourceReads,
  wrapSource,
} from './wrapper.js';

/**
 * The shader background with the default presets, listed by the plugin's canvas (`PluginContext.canvas3dEffects`), off
 * until turned on; an app adds its own presets with `ShaderBackgroundPresets`
 */
export const ShaderBackground: PluginRegistryEntry = ShaderBackgroundPresets(DefaultShaderBackgroundPresets);
