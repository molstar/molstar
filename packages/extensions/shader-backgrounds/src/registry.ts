/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The presets a plugin's shader background offers, from its registry entries (`ShaderBackgroundPresets`): an extension
// kind (`definePluginExtensionKind`) whose providers plugin core counts per plugin, the effect derived of them (an
// entry listing it) registered in place of the last one, so that several entries add theirs

import { definePluginExtensionKind } from '@molstar/engine/extension-kinds';
import type { PluginRegistryEntry } from '@molstar/engine/spec';
import { createShaderBackgroundEffect } from './effect.js';
import { checkBackgroundParams } from './params.js';
import type { ShaderBackgroundPreset } from './presets.js';

/**
 * The shader backgrounds' presets as an extension kind: a preset without code or of params a shader cannot read refused, a different
 * preset of a listed id a conflict (plugin core's); the effect (`ShaderBackgroundId`) of the plugin's presets, in the
 * order registered (the first the default), listed while there is one
 */
export const ShaderBackgroundPresetKind = definePluginExtensionKind<ShaderBackgroundPreset>({
  id: 'shader-background-preset',
  label: 'Shader background preset',
  validate: (preset) =>
    preset.glsl === undefined && preset.wgsl === undefined
      ? `the preset '${preset.id}' has no code (GLSL, WGSL or both)`
      : checkBackgroundParams(preset.params),
  derive: (presets) => ({ canvas3d: { effects: [createShaderBackgroundEffect(presets)] } }),
});

/**
 * The registry entry adding `presets` to the plugin's shader background (the first registered the default): several
 * entries add theirs to one effect, an undo removes them, the effect going with the last
 */
export function ShaderBackgroundPresets(presets: readonly ShaderBackgroundPreset[]): PluginRegistryEntry {
  return { kinds: { [ShaderBackgroundPresetKind.id]: presets } };
}
