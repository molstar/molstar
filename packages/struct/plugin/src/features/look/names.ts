/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The names a document uses, registered on demand (plugin › Themes › On demand): the look's lazy representations and
// color themes first, else the engine's other themes (`engine-themes.ts`). Each name on its own: one whose chunk fails
// is missing, the others still register (a failed load falls back to the default). A chunk of its own,
// loaded by the first loader that hands names.

import type { PluginContext } from '@molstar/engine/context';
import { EngineColorThemes, EngineSizeThemes, EngineVolumeColorThemes, ExternalColorThemes } from './engine-themes.js';
import type { LookNames, LookRegistry } from './lazy.js';

/** Registers what it can of `names` through `registry`; returns the names still missing, in order. */
export async function resolveNames(registry: LookRegistry, engine: PluginContext, names: LookNames): Promise<string[]> {
  const s = engine.representation.structure;
  const v = engine.representation.volume;
  const kinds: [readonly string[] | undefined, (name: string) => Promise<boolean>][] = [
    [names.representations, (type) => registry.representation(type)],
    [
      names.colorThemes,
      async (name) => {
        if (await registry.theme(name)) return true;
        const load = EngineColorThemes[name] ?? ExternalColorThemes[name];
        if (load) await registry.ensure(`theme:${name}`, load);
        return s.themes.colorThemeRegistry.has(name);
      },
    ],
    [
      names.sizeThemes,
      async (name) => {
        const load = !s.themes.sizeThemeRegistry.has(name) && EngineSizeThemes[name];
        if (load) await registry.ensure(`size:${name}`, load);
        return s.themes.sizeThemeRegistry.has(name);
      },
    ],
    [
      names.volumeColorThemes,
      async (name) => {
        const load = !v.themes.colorThemeRegistry.has(name) && EngineVolumeColorThemes[name];
        if (load) await registry.ensure(`volume-theme:${name}`, load);
        return v.themes.colorThemeRegistry.has(name);
      },
    ],
  ];
  const all = kinds.flatMap(([list, resolve]) =>
    [...new Set(list ?? [])].map(async (name) => ({ name, ok: await resolve(name).catch(() => false) })),
  );
  return (await Promise.all(all)).filter((r) => !r.ok).map((r) => r.name);
}
