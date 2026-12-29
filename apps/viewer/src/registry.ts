/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { DefaultFormats, DefaultRegistry } from '@molstar/engine/default-registry';
import { ParticlesRegistry } from '@molstar/engine/particles-registry';
import type { PluginRegistryEntry } from '@molstar/engine/spec';
import { DataFormatProvider } from '@molstar/engine/state/formats/provider';
import { ScreenEffects } from '@molstar/screen-effects-extension';
import { ShaderBackground } from '@molstar/shader-backgrounds-extension';
import { ViewerParticlePackProvider } from './particle-packs.js';

/**
 * `DefaultRegistry`, `ParticlesRegistry` (the Viewer has read particle lists since 5.12: v6 keeps them) and the
 * screen-effects extension's effects (`ScreenEffects`: chromatic aberration, camera motion blur; each off until turned
 * on in the canvas settings) and the shader background (`ShaderBackground`, off until turned on), followed by the entry of the user's `customFormats`, which is last so the built-in format
 * order is unchanged. As in 5.x, a custom name that equals a built-in format name overrides it: `DefaultFormats` is
 * replaced by a copy without that provider, so `dataFormats.get(name)` returns the custom one and no name is registered
 * twice.
 */
export function createViewerRegistry(
  customFormats: [name: string, provider: DataFormatProvider.Unnamed][] | undefined,
): readonly PluginRegistryEntry[] {
  const formats = (customFormats ?? []).map(([name, provider]) => DataFormatProvider.withName(provider, name));
  const customNames = new Set(formats.map((f) => f.name));
  const overridesDefault = DefaultFormats.formats!.some((f) => customNames.has(f.name));

  const registry = overridesDefault
    ? DefaultRegistry.map((e) =>
        e === DefaultFormats ? { ...e, formats: e.formats!.filter((f) => !customNames.has(f.name)) } : e,
      )
    : DefaultRegistry;
  // a particle pack opened with the canvas set for it
  const particles = ParticlesRegistry.map((e) =>
    e.formats
      ? { ...e, formats: e.formats.map((f) => (f.name === 'particle_pack' ? ViewerParticlePackProvider : f)) }
      : e,
  );
  return [...registry, ...particles, ScreenEffects, ShaderBackground, { formats }];
}
