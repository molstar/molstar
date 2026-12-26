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
import { isBackground } from './page-background.js';
import { OptionShapes } from './host-shapes.js';
import { meant, oneOf, problemOf, type Shape } from './shape.js';

/** `; did you mean 'panel-width'?` for a parameter there is none of, or nothing. */
export const meantParam = (name: string) => meant(name, HostParamNames);

/** What the parameters say: the options, the loads in F-URL-1's order, and what was not read. */
export interface HostParams {
  readonly options: StructHostOptions;
  readonly loads: readonly StructHostLoad[];
  /** Names no host reads (each once). */
  readonly unknown: readonly string[];
  /** Values not read, and why ("pixel-scale: 'x' is not a number"). */
  readonly problems: readonly string[];
}

/** Every name read, v5's and the app's own (`embedded`, `view`, `panel-width`, `theme`, `background`, `assembly`, `all-models`, `stats`). */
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
  'view',
  'panel-width',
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
  'background',
  'background-dark',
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
      /** The element they are of: what a color of the page's own (`var(--…)`) is read on. */
      readonly element?: Element;
    };

const On = ['1', 'true', 'on', 'yes'];
const Off = ['0', 'false', 'off', 'no'];

/** Reads `source` (v5's names; the first of a name given twice wins: `URLSearchParams.get`). */
export function readHostParams(source: ParamSource): HostParams {
  const problems: string[] = [];
  const emptyOn = !('empty' in source) || source.empty !== 'off';
  const get = (name: string) => {
    const v = source.get(name);
    return v === null ? undefined : v.trim();
  };
  const flag = (name: string) => {
    const v = get(name)?.toLowerCase();
    if (!v) return v === undefined ? undefined : emptyOn;
    if (!On.includes(v) && !Off.includes(v))
      problems.push(`${name}: '${v}' is neither on (1, true) nor off (0, false)`);
    return On.includes(v);
  };
  /** `v` when it is of the shape (its option's: one name takes the same words and numbers everywhere), else said. */
  const of = <T>(name: string, shape: Shape<T>, v: unknown, given = v): T | undefined => {
    const p = problemOf(shape, v);
    if (!p) return v as T;
    problems.push(`${name}: ${v === given ? p.why : p.why.replace(`'${v}'`, `'${given}'`)}`);
    return undefined;
  };
  const choice = <T extends string>(name: string, shape: Shape<T>): T | undefined => {
    const v = get(name)?.toLowerCase();
    return v ? of(name, shape, v) : undefined;
  };
  const number = (name: string, shape: Shape<number>) => {
    const v = get(name);
    return v ? of(name, shape, Number(v), v) : undefined;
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
  const tab = get('view');
  if (tab) options.view = tab;
  const panelWidth = number('panel-width', OptionShapes.panelWidth);
  if (panelWidth !== undefined) options.panelWidth = panelWidth;
  const theme = choice('theme', OptionShapes.theme);
  if (theme) options.theme = theme;
  const color = (name: string) => {
    const v = get(name);
    if (!v || isBackground(v, 'element' in source ? source.element : undefined)) return v || undefined;
    problems.push(`${name}: '${v}' is not an opaque color`);
    return undefined;
  };
  const [light, dark] = [color('background'), color('background-dark')];
  if (dark) options.background = { light: light ?? '#ffffff', dark };
  else if (light) options.background = light;
  const pdbProvider = choice('pdb-provider', OptionShapes.pdbProvider);
  if (pdbProvider) options.pdbProvider = pdbProvider;
  const emdbProvider = choice('emdb-provider', OptionShapes.emdbProvider);
  if (emdbProvider) options.emdbProvider = emdbProvider;
  const mapProvider = choice('map-provider', oneOf(Object.keys(MapProviders)));
  if (mapProvider) options.volumeStreamingServer = MapProviders[mapProvider];
  const pixelScale = number('pixel-scale', OptionShapes.pixelScale);
  if (pixelScale !== undefined) options.pixelScale = pixelScale;
  const pickScale = number('pick-scale', OptionShapes.pickScale);
  if (pickScale !== undefined) options.pickScale = pickScale;
  // whole pixels, as the engine's param steps
  const pickPadding = number('pick-padding', OptionShapes.pickPadding);
  if (pickPadding !== undefined) options.pickPadding = Math.round(pickPadding);
  const transparency = choice('transparency', OptionShapes.transparency);
  if (transparency) options.transparency = transparency;
  // `graphics-backend` is the v6 viewers' (Struct*'s, Mol*'s v6 Viewer); 5.x's `prefer-webgl1` is its `webgl1`
  const backend = choice('graphics-backend', OptionShapes.graphicsBackend);
  if (backend) options.graphicsBackend = backend;
  else if (flag('prefer-webgl1')) options.graphicsBackend = 'webgl1';
  if (flag('allow-major-performance-caveat') !== undefined)
    options.allowMajorPerformanceCaveat = flag('allow-major-performance-caveat')!;
  const power = choice('power-preference', OptionShapes.powerPreference);
  if (power) options.powerPreference = power;
  if (flag('illumination')) options.illumination = true;
  const resolution = choice('resolution-mode', OptionShapes.resolutionMode);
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
  choice('snapshot-url-type', oneOf(['molj', 'molx', 'zip', 'json', 'molsj', 'molsx']));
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
  const mvsFormat = choice('mvs-format', oneOf(['mvsj', 'mvsx'] as const));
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
  return { options, loads: modified as StructHostLoad[], unknown, problems: [...new Set(problems)] };
}
