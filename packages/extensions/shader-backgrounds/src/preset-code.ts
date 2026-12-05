/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The built-in presets' code, per language, registered by their program modules (`*.glsl-programs.ts`,
// `*.wgsl-programs.ts`): a build of one backend stubs the other's modules, so that its presets carry only the code it
// draws (`ShaderBackgroundPreset.glsl`, `.wgsl` undefined for the other)

import type { BackgroundLanguage } from './wrapper.js';

const Code = new Map<string, string>();

/** Registers the code of the built-in preset `id` in `language` (by its program module, when imported) */
export function registerPresetCode(id: string, language: BackgroundLanguage, code: string) {
  Code.set(`${language}:${id}`, code);
}

/** The code of the built-in preset `id` in `language`: undefined where the build left that language out */
export function getPresetCode(id: string, language: BackgroundLanguage): string | undefined {
  return Code.get(`${language}:${id}`);
}
