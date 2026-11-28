/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { ShaderBackgroundPreset } from './presets.js';
import { type BackgroundSources, MaxSourceLength } from './wrapper.js';

/** Where the code of a background comes from (`ShaderBackgroundParams.source`) */
export type ShaderBackgroundSource =
  | { readonly name: 'preset'; readonly params: { readonly id: string } }
  | { readonly name: 'custom'; readonly params: { readonly glsl: string; readonly wgsl: string } }
  | { readonly name: 'url'; readonly params: { readonly url: string } };

/** A source resolved to code (`resolveSource`) */
export type ResolvedSource =
  | { readonly state: 'ready'; readonly sources: BackgroundSources }
  | { readonly state: 'loading' }
  | { readonly state: 'error'; readonly message: string };

const Loading: ResolvedSource = { state: 'loading' };

/** the code of a language, undefined where empty */
function code(text: string | undefined) {
  return text !== undefined && text.trim().length > 0 ? text : undefined;
}

/** `sources` where within the size cap (`MaxSourceLength`) and not empty, else why not */
export function checkSources(sources: BackgroundSources): ResolvedSource {
  const glsl = code(sources.glsl);
  const wgsl = code(sources.wgsl);
  if (glsl === undefined && wgsl === undefined) return { state: 'error', message: 'no code (GLSL or WGSL)' };
  for (const [language, text] of [
    ['GLSL', glsl],
    ['WGSL', wgsl],
  ] as const) {
    if (text !== undefined && text.length > MaxSourceLength) {
      return { state: 'error', message: `the ${language} code is longer than ${MaxSourceLength} characters` };
    }
  }
  return { state: 'ready', sources: { glsl, wgsl } };
}

/**
 * The code of a file's text: by its extension `.glsl`, `.wgsl` (or `.frag`, GLSL), `.json` (`{ glsl, wgsl }`);
 * without one, JSON where it parses, else WGSL where it declares a `fn background`, GLSL otherwise
 */
export function parseSourceFile(url: string, text: string): ResolvedSource {
  const path = url.split(/[?#]/)[0].toLowerCase();
  if (path.endsWith('.glsl') || path.endsWith('.frag')) return checkSources({ glsl: text });
  if (path.endsWith('.wgsl')) return checkSources({ wgsl: text });
  const json = path.endsWith('.json') || /^\s*\{/.test(text);
  if (json) {
    try {
      const parsed = JSON.parse(text) as { glsl?: unknown; wgsl?: unknown };
      const glsl = typeof parsed.glsl === 'string' ? parsed.glsl : undefined;
      const wgsl = typeof parsed.wgsl === 'string' ? parsed.wgsl : undefined;
      return checkSources({ glsl, wgsl });
    } catch (e) {
      if (path.endsWith('.json')) return { state: 'error', message: `not JSON: ${(e as Error).message}` };
    }
  }
  return /\bfn\s+background\b/.test(text) ? checkSources({ wgsl: text }) : checkSources({ glsl: text });
}

/** The loads by URL, shared by the canvases (a load error kept, as a failed image's) */
interface Load {
  result: ResolvedSource;
  promise?: Promise<void>;
  /** the trackers given the load once each (a context's pending work counts what it is given) */
  readonly trackedBy: Set<(promise: Promise<void>) => void>;
}
const Loads = new Map<string, Load>();

/** Forgets the loads (a test's); the next resolve loads again */
export function clearSourceLoads() {
  Loads.clear();
}

function load(url: string, track: (promise: Promise<void>) => void): ResolvedSource {
  let entry = Loads.get(url);
  if (!entry) {
    const created: Load = { result: Loading, trackedBy: new Set() };
    entry = created;
    Loads.set(url, created);
    created.promise = fetch(url)
      .then(async (response) => {
        if (!response.ok) throw new Error(`${response.status} ${response.statusText}`.trim());
        created.result = parseSourceFile(url, await response.text());
      })
      .catch((e) => {
        created.result = { state: 'error', message: `could not load '${url}': ${(e as Error).message ?? e}` };
      })
      .finally(() => {
        created.promise = undefined;
      });
  }
  // the canvas draws again once loaded, an image waits for it (the context's pending work)
  if (entry.promise && !entry.trackedBy.has(track)) {
    entry.trackedBy.add(track);
    track(entry.promise);
  }
  return entry.result;
}

/**
 * The code of `source`: a preset's of `presets` by id, the custom code, or a file's (`url`, loaded once and shared;
 * `track` is given the load while it runs)
 */
export function resolveSource(
  source: ShaderBackgroundSource,
  presets: readonly ShaderBackgroundPreset[],
  track: (promise: Promise<void>) => void,
): ResolvedSource {
  switch (source.name) {
    case 'preset': {
      const preset = presets.find((p) => p.id === source.params.id);
      if (!preset) return { state: 'error', message: `no preset '${source.params.id}' (its extension not bundled?)` };
      return { state: 'ready', sources: { glsl: preset.glsl, wgsl: preset.wgsl } };
    }
    case 'custom':
      return checkSources(source.params);
    case 'url': {
      const url = source.params.url.trim();
      if (!url) return { state: 'error', message: 'no URL' };
      return load(url, track);
    }
  }
}
