/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Settings mock's params: what the page's areas (preferences, `settings.set`) and the canvas card's sections (the
// look, `canvas.set`) edit. Only what the drafts name is drawn; where a draft names a group without its items, the
// mock draws the fewest and says so in the notes. Fake defaults; deleted with the mock.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';

/** One area of the page, or one section of the card: a title, its params and its numbers' units. */
export interface Area {
  readonly id: string;
  readonly title: string;
  readonly params: PD.Params;
  /** Units of numbers by param name (the form writes them after the number). */
  readonly units?: { readonly [name: string]: string };
  /** An extension's section, after the viewer's own (F-SET-1). */
  readonly extension?: boolean;
}

// --- The page: preferences (`models.settings`, kept through the `storage` port, never in a session) ---

const rendererParams = {
  pixelScale: PD.Numeric(1, { min: 0.5, max: 2, step: 0.25 }, { label: 'Pixel scale' }),
  pickScale: PD.Numeric(0.25, { min: 0.25, max: 1, step: 0.25 }, { label: 'Pick scale' }),
  antialiasing: PD.Select(
    'smaa',
    [
      ['smaa', 'SMAA'],
      ['fxaa', 'FXAA'],
      ['off', 'Off'],
    ],
    { label: 'Antialiasing' },
  ),
  frameRateCap: PD.Select(
    'off',
    [
      ['off', 'Off'],
      ['60', '60 fps'],
      ['30', '30 fps'],
    ],
    { label: 'Frame-rate cap' },
  ),
  renderHidden: PD.Boolean(false, { label: 'Render while hidden' }),
  power: PD.Select(
    'default',
    [
      ['default', 'Default'],
      ['high-performance', 'High performance'],
      ['low-power', 'Low power'],
    ],
    { label: 'Power preference' },
  ),
  backend: PD.Select(
    'auto',
    [
      ['auto', 'Auto'],
      ['webgpu', 'WebGPU'],
      ['webgl2', 'WebGL 2'],
      ['webgl1', 'WebGL 1'],
    ],
    { label: 'Graphics backend' },
  ),
  xr: PD.Select(
    'auto',
    [
      ['auto', 'Auto'],
      ['always', 'Always'],
      ['never', 'Never'],
    ],
    { label: 'XR' },
  ),
};

/** The device fields the canvas card's "This device" fold shows (canvas.md): the same state as the page's Performance. */
export const deviceCardKeys = ['pixelScale', 'backend', 'xr'] as const;

export const prefAreas: readonly Area[] = [
  {
    id: 'appearance',
    title: 'Appearance',
    params: {
      theme: PD.Select(
        'auto',
        [
          ['auto', 'Auto'],
          ['light', 'Light'],
          ['dark', 'Dark'],
          ['contrast', 'Contrast'],
        ],
        { label: 'Theme' },
      ),
    },
  },
  {
    id: 'camera',
    title: 'Camera',
    params: {
      autoFrame: PD.Select(
        'first-load',
        [
          ['first-load', 'First load'],
          ['every-load', 'Every load'],
          ['never', 'Never'],
        ],
        { label: 'Frame on load' },
      ),
      transitionMs: PD.Numeric(250, { min: 0, max: 2000, step: 50 }, { label: 'Transition' }),
      easing: PD.Select(
        'ease-in-out',
        [
          ['ease-in-out', 'Ease in and out'],
          ['linear', 'Linear'],
        ],
        { label: 'Easing' },
      ),
      framePadding: PD.Numeric(0.1, { min: 0, max: 0.5, step: 0.05 }, { label: 'Frame padding' }),
    },
    units: { transitionMs: 'ms' },
  },
  {
    id: 'controls',
    title: 'Interaction',
    params: {
      rotateSpeed: PD.Numeric(1, { min: 0.1, max: 4, step: 0.1 }, { label: 'Rotate speed' }),
      zoomSpeed: PD.Numeric(1, { min: 0.1, max: 4, step: 0.1 }, { label: 'Zoom speed' }),
      invertZoom: PD.Boolean(false, { label: 'Invert zoom' }),
    },
    units: { rotateSpeed: '×', zoomSpeed: '×' },
  },
  {
    id: 'renderer',
    title: 'Performance',
    params: rendererParams,
    units: { pixelScale: '×', pickScale: '×' },
  },
  {
    id: 'viewer',
    title: 'Viewer',
    params: {
      undoSteps: PD.Numeric(50, { min: 5, max: 200, step: 5 }, { label: 'Undo steps' }),
      hoverLabel: PD.Boolean(true, { label: 'Hover label' }),
      pauseWhenIdle: PD.Boolean(true, { label: 'Pause when idle' }),
      recents: PD.Boolean(true, { label: 'Remember recent entries' }),
    },
  },
  // Extensions' sections (extensions.md: PDBe's server URL in Settings, advanced; RCSB's report source).
  {
    id: 'pdbe',
    title: 'PDBe',
    extension: true,
    params: {
      serverUrl: PD.Text('https://www.ebi.ac.uk/pdbe/', { label: 'Server URL' }),
    },
  },
  {
    id: 'rcsb',
    title: 'RCSB',
    extension: true,
    params: {
      reportSource: PD.Select(
        'server',
        [
          ['server', 'Server'],
          ['file', 'A file'],
        ],
        { label: 'Report source' },
      ),
    },
  },
];

export type Prefs = Record<string, Record<string, any>>;

export const defaultPrefs = (): Prefs =>
  Object.fromEntries(prefAreas.map((a) => [a.id, PD.getDefaultValues(a.params)])) as Prefs;

// --- The card: the look (`scene.canvas[view]`: committed, undone, saved in the session) ---

export const lookSections: readonly Area[] = [
  {
    id: 'background',
    title: 'Background',
    params: {
      color: PD.Color(0xfcfbf9 as any, { label: 'Color' }),
      transparent: PD.Boolean(false, { label: 'Transparent' }),
    },
  },
  {
    id: 'lighting',
    title: 'Lighting and effects',
    params: {
      ambient: PD.Numeric(0.4, { min: 0, max: 1, step: 0.05 }, { label: 'Ambient' }),
      key: PD.Numeric(0.6, { min: 0, max: 1, step: 0.05 }, { label: 'Key' }),
      occlusion: PD.Boolean(false, { label: 'Occlusion' }),
      shadow: PD.Boolean(false, { label: 'Shadow' }),
      outline: PD.Boolean(false, { label: 'Outline' }),
      fog: PD.MappedStatic(
        'on',
        {
          on: PD.Group({ far: PD.Numeric(0.5, { min: 0, max: 1, step: 0.05 }, { label: 'Far' }) }),
          off: PD.EmptyGroup(),
        },
        { label: 'Fog' },
      ),
      depthOfField: PD.Boolean(false, { label: 'Depth of field' }),
      bloom: PD.Boolean(false, { label: 'Bloom' }),
      illumination: PD.MappedStatic(
        'off',
        {
          on: PD.Group({ bounces: PD.Numeric(2, { min: 1, max: 6, step: 1 }, { label: 'Bounces' }) }),
          off: PD.EmptyGroup(),
        },
        { label: 'Illumination' },
      ),
    },
  },
  {
    id: 'camera',
    title: 'Camera',
    params: {
      projection: PD.Select(
        'perspective',
        [
          ['perspective', 'Perspective'],
          ['orthographic', 'Orthographic'],
        ],
        { label: 'Projection' },
      ),
      fov: PD.Numeric(
        45,
        { min: 20, max: 120, step: 1 },
        { label: 'Field of view', hideIf: (v: any) => v.projection !== 'perspective' },
      ),
    },
    units: { fov: '°' },
  },
  {
    id: 'clipping',
    title: 'Clipping',
    params: {
      near: PD.Numeric(0, { min: 0, max: 100, step: 1 }, { label: 'Near' }),
      far: PD.Numeric(100, { min: 0, max: 100, step: 1 }, { label: 'Far' }),
      radiusFactor: PD.Numeric(1, { min: 0.5, max: 2, step: 0.1 }, { label: 'Radius factor' }),
    },
    units: { radiusFactor: '×' },
  },
];

export type Look = Record<string, Record<string, any>>;

export const defaultLook = (): Look =>
  Object.fromEntries(lookSections.map((s) => [s.id, PD.getDefaultValues(s.params)])) as Look;

// --- Differences from the defaults ---

/** The names of a section's params whose value differs from the default (by value). */
export function changedKeys(params: PD.Params, values: Record<string, any>): string[] {
  const defaults = PD.getDefaultValues(params) as Record<string, any>;
  return Object.keys(params).filter((k) => JSON.stringify(values[k]) !== JSON.stringify(defaults[k]));
}

/** Only some keys of a record. */
export const pick = <T extends Record<string, any>>(from: T, keys: readonly string[]): Record<string, any> =>
  Object.fromEntries(keys.filter((k) => k in from).map((k) => [k, from[k]]));

/** A param's label (the history's step text, the toast's). */
export function labelOf(params: PD.Params, key: string): string {
  return (params[key] as { label?: string } | undefined)?.label ?? key;
}
