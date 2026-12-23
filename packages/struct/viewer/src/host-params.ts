/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// v5's viewer URL parameters by name (viewer › Hosts › Parameters; F-URL-1…3, EC-244): read into the hosts' options
// and loads. The app reads its query string with it, the custom element its attributes: one name does the same in
// both. A name it does not know, and a value it cannot read, are said (`unknown`, `problems`), never dropped silently.

import { MapProviders, type StructHostLoad, type StructHostOptions } from './host.js';
import { type ThemeName, ThemeNames } from '@molstar/ui/styles/theme';

/** What the parameters say: the options, the loads in F-URL-1's order, and what was not read. */
export interface HostParams {
  readonly options: StructHostOptions;
  readonly loads: readonly StructHostLoad[];
  /** Names no host reads (each once). */
  readonly unknown: readonly string[];
  /** Values not read, and why ("pixel-scale: 'x' is not a number"). */
  readonly problems: readonly string[];
}

/** Every name read, v5's and the app's own (`embedded`, `theme`, `assembly`, `all-models`, `stats`). */
export const HostParamNames = [
  'snapshot-id',
  'snapshot-url',
  'snapshot-url-type',
  'structure-url',
  'structure-url-format',
  'structure-url-is-binary',
  'mvs-url',
  'mvs-data',
  'mvs-format',
  'pdb',
  'pdb-ihm',
  'pdb-dev',
  'emdb',
  'afdb',
  'model-archive',
  'url',
  'url-format',
  'url-is-binary',
  'assembly',
  'all-models',
  'hide-controls',
  'collapse-left-panel',
  'show-toggle-fullscreen',
  'pdb-provider',
  'emdb-provider',
  'map-provider',
  'pixel-scale',
  'pick-scale',
  'pick-padding',
  'transparency',
  'graphics-backend',
  'prefer-webgl1',
  'allow-major-performance-caveat',
  'power-preference',
  'illumination',
  'resolution-mode',
  'debug-mode',
  'timing-mode',
  'stats',
  'embedded',
  'theme',
] as const;

/** v5's names this viewer reads and does nothing with, and why (said once, as a problem, when given). */
export const HostParamsNotApplied: Readonly<Record<string, string>> = {};

const Known = new Set<string>(HostParamNames);

/**
 * A query string read as v5's page reads it (`getParam`: the raw value up to `&`, `decodeURIComponent`, names in any
 * case, the first wins): a `+` stays a `+` (`URLSearchParams` makes it a space), so a v5 link reads the same. A value
 * that does not decode is taken as written.
 */
export function queryParams(search: string): ParamSource {
  const values = new Map<string, string>();
  for (const part of search.replace(/^\?/, '').split('&')) {
    if (!part) continue;
    const i = part.indexOf('=');
    const name = decode(i < 0 ? part : part.slice(0, i)).toLowerCase();
    if (!values.has(name)) values.set(name, i < 0 ? '' : decode(part.slice(i + 1)));
  }
  return { get: (name) => values.get(name) ?? null, keys: () => values.keys(), empty: 'off' };
}

function decode(s: string): string {
  try {
    return decodeURIComponent(s);
  } catch {
    return s;
  }
}

/** A source of parameters: a query string's, or an element's attributes. */
export type ParamSource =
  | URLSearchParams
  | {
      get(name: string): string | null;
      keys(): Iterable<string>;
      /**
       * What a flag given empty means: on for an attribute present (`<struct-viewer hide-controls>`), off for a URL's
       * `?x=` (v5's: only a value turns one on).
       */
      readonly empty?: 'on' | 'off';
    };

const on = (v: string, empty: boolean) => {
  const t = v.trim().toLowerCase();
  return t === '' ? empty : ['1', 'true', 'on', 'yes'].includes(t);
};

/** Reads `source` (v5's names; the first of a name given twice wins: `URLSearchParams.get`). */
export function readHostParams(source: ParamSource): HostParams {
  const problems: string[] = [];
  const emptyOn = !('empty' in source) || source.empty !== 'off';
  const get = (name: string) => {
    const v = source.get(name);
    return v === null ? undefined : v.trim();
  };
  const flag = (name: string) => {
    const v = get(name);
    return v === undefined ? undefined : on(v, emptyOn);
  };
  const choice = <T extends string>(name: string, allowed: readonly T[]): T | undefined => {
    const v = get(name)?.toLowerCase();
    if (!v) return undefined;
    if ((allowed as readonly string[]).includes(v)) return v as T;
    problems.push(`${name}: '${v}' is not one of ${allowed.join(', ')}`);
    return undefined;
  };
  const number = (name: string, min: number, max: number) => {
    const v = get(name);
    if (!v) return undefined;
    const n = Number(v);
    if (Number.isFinite(n) && n >= min && n <= max) return n;
    problems.push(`${name}: '${v}' is not a number from ${min} to ${max}`);
    return undefined;
  };
  const ids = (name: string) =>
    (get(name) ?? '')
      .split(/[\s,]+/)
      .map((s) => s.trim())
      .filter((s) => s.length > 0);

  // the options (F-URL-2, F-URL-3)
  const options: { -readonly [K in keyof StructHostOptions]: StructHostOptions[K] } = {};
  if (flag('embedded')) options.embedded = true;
  if (flag('hide-controls')) options.panel = 'hidden';
  else if (flag('collapse-left-panel')) options.panel = 'collapsed';
  const theme = choice<ThemeName>('theme', ThemeNames);
  if (theme) options.theme = theme;
  const pdbProvider = choice('pdb-provider', ['pdbe', 'rcsb', 'pdbj']);
  if (pdbProvider) options.pdbProvider = pdbProvider;
  const emdbProvider = choice('emdb-provider', ['pdbe', 'rcsb']);
  if (emdbProvider) options.emdbProvider = emdbProvider;
  const mapProvider = choice('map-provider', Object.keys(MapProviders));
  if (mapProvider) options.volumeStreamingServer = MapProviders[mapProvider];
  const pixelScale = number('pixel-scale', 0.1, 2);
  if (pixelScale !== undefined) options.pixelScale = pixelScale;
  const pickScale = number('pick-scale', 0.1, 1);
  if (pickScale !== undefined) options.pickScale = pickScale;
  // whole pixels, as the engine's param steps
  const pickPadding = number('pick-padding', 0, 10);
  if (pickPadding !== undefined) options.pickPadding = Math.round(pickPadding);
  const transparency = choice('transparency', ['blended', 'wboit', 'dpoit'] as const);
  if (transparency) options.transparency = transparency;
  // `graphics-backend` is the v6 viewers' (Struct*'s, Mol*'s v6 Viewer); 5.x's `prefer-webgl1` is its `webgl1`
  const backend = choice('graphics-backend', ['auto', 'webgpu', 'webgl', 'webgl2', 'webgl1'] as const);
  if (backend) options.graphicsBackend = backend;
  else if (flag('prefer-webgl1')) options.graphicsBackend = 'webgl1';
  if (flag('allow-major-performance-caveat') !== undefined)
    options.allowMajorPerformanceCaveat = flag('allow-major-performance-caveat')!;
  const power = choice('power-preference', ['default', 'high-performance', 'low-power'] as const);
  if (power) options.powerPreference = power;
  if (flag('illumination')) options.illumination = true;
  const resolution = choice('resolution-mode', ['auto', 'scaled', 'native'] as const);
  if (resolution) options.resolutionMode = resolution;
  if (flag('debug-mode')) options.debug = true;
  if (flag('timing-mode')) options.timing = true;
  if (flag('stats')) options.stats = true;

  // the loads, in F-URL-1's order: snapshot, structure URL, MolViewSpec, database ids, any URL
  const loads: StructHostLoad[] = [];
  const snapshotId = get('snapshot-id');
  if (snapshotId) loads.push({ kind: 'snapshot-id', id: snapshotId });
  const snapshotUrl = get('snapshot-url');
  if (snapshotUrl) loads.push({ kind: 'snapshot', url: snapshotUrl });
  // v5's `snapshot-url-type` (molj, molx, …) is read from the bytes here: accepted, not needed
  choice('snapshot-url-type', ['molj', 'molx', 'zip', 'json', 'molsj', 'molsx']);
  const structureUrl = get('structure-url');
  if (structureUrl)
    loads.push({
      kind: 'url',
      url: structureUrl,
      // v5's default format for a structure URL
      format: get('structure-url-format')?.toLowerCase() || 'mmcif',
      ...(flag('structure-url-is-binary') ? { binary: true } : {}),
    });
  const mvsUrl = get('mvs-url');
  const mvsData = get('mvs-data');
  const mvsFormat = choice('mvs-format', ['mvsj', 'mvsx'] as const);
  if (mvsUrl && mvsData) problems.push('mvs-url and mvs-data: give one; neither is loaded');
  else if (mvsUrl) loads.push({ kind: 'mvs', url: mvsUrl, ...(mvsFormat ? { format: mvsFormat } : {}) });
  else if (mvsData) loads.push({ kind: 'mvs-data', data: mvsData, ...(mvsFormat ? { format: mvsFormat } : {}) });
  const entry = (name: string, source: string) => {
    const list = ids(name);
    if (list.length) loads.push({ kind: 'entry', source, ids: list });
  };
  entry('pdb', 'pdb');
  entry('pdb-ihm', 'pdb-ihm');
  // v5's deprecated name of PDB-IHM
  entry('pdb-dev', 'pdb-ihm');
  for (const id of ids('emdb')) loads.push({ kind: 'emdb', id });
  entry('afdb', 'afdb');
  entry('model-archive', 'model-archive');
  const url = get('url');
  if (url) {
    const format = get('url-format');
    loads.push({
      kind: 'url',
      url,
      ...(format ? { format: format.toLowerCase() } : {}),
      ...(flag('url-is-binary') ? { binary: true } : {}),
    });
  }
  // `assembly` and `all-models` modify the structure loads; alone they load nothing (EC-244)
  const assembly = get('assembly');
  const allModels = flag('all-models');
  const structural = loads.filter((l) => l.kind === 'entry' || l.kind === 'url');
  if ((assembly || allModels) && !structural.length) problems.push('assembly and all-models modify a load; none given');
  const modified = loads.map((l) =>
    (l.kind === 'entry' || l.kind === 'url') && (assembly || allModels)
      ? { ...l, ...(assembly ? { assembly } : {}), ...(allModels ? { hierarchy: 'all-models' } : {}) }
      : l,
  );

  for (const [name, why] of Object.entries(HostParamsNotApplied))
    if (get(name) !== undefined) problems.push(`${name}: not applied (${why})`);
  const unknown = [...new Set([...source.keys()].filter((k) => !Known.has(k)))];
  return { options, loads: modified as StructHostLoad[], unknown, problems };
}
