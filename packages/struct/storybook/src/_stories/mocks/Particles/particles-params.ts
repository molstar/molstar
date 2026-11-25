/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A particle representation's params, its color and size themes, a format's read params (the source form), a tiled
// list's and a list's playback, as the engine declares them (graphics repr/particles: spacefill.ts, orientation.ts,
// fibers.ts, target/common.ts; theme/color particle-*; theme/size particle-size; plugin state/formats/particles,
// state/transforms/particles/tiles.ts), mirrored by hand: the storybook does not depend on @molstar/graphics or
// @molstar/plugin. Names, defaults and ranges are the engine's; the base geometry params (clip, LOD, culling, material,
// alpha: the quick section's Opacity) are left out, said in the notes.

import { Color } from '@molstar/core/util/color/color';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { IconName } from '@molstar/ui/components/icon/icon';

export type ReprType = 'spacefill' | 'orientation' | 'fibers' | 'target';

/** The engine's particle representations (particles-registry.ts), in the strip's order. */
export const reprTypes: readonly { value: ReprType; label: string; icon: IconName }[] = [
  { value: 'spacefill', label: 'Spacefill', icon: 'spacefill' },
  { value: 'orientation', label: 'Orientation', icon: 'axis-3d' },
  { value: 'fibers', label: 'Fibers', icon: 'line-squiggle' },
  { value: 'target', label: 'Target', icon: 'structure' },
];

export const reprLabel = (t: ReprType) => reprTypes.find((r) => r.value === t)?.label ?? t;
export const reprIcon = (t: ReprType): IconName => reprTypes.find((r) => r.value === t)?.icon ?? 'spacefill';

export const defaultsOf = (params: PD.Params) => PD.getDefaultValues(params) as Record<string, unknown>;

const quality = { isEssential: false };

/** Each type's own params (the base geometry params left out). */
export function typeParams(type: ReprType): PD.Params {
  switch (type) {
    case 'spacefill':
      return {
        detail: PD.Numeric(0, { min: 0, max: 3, step: 1 }, quality),
        tryUseImpostor: PD.Boolean(true),
        solidInterior: PD.Boolean(true),
        excludeFibers: PD.Boolean(true, { description: 'Leave out the particles of fibers (drawn by Fibers).' }),
        excludeTargets: PD.Boolean(false, { description: 'Leave out the particles drawn by their targets.' }),
      };
    case 'orientation':
      return {
        axisLength: PD.Numeric(10, { min: 0.1, max: 1000, step: 0.1 }, { description: 'Length of the axes.' }),
        xColor: PD.Color(ColorNames.red),
        yColor: PD.Color(ColorNames.green),
        zColor: PD.Color(ColorNames.blue),
      };
    case 'fibers':
      return {
        visuals: PD.MultiSelect(
          ['tube-mesh'],
          [
            ['tube-mesh', 'Tube mesh'],
            ['lines', 'Lines'],
          ],
        ),
        tubeSizeFactor: PD.Numeric(0.5, { min: 0, max: 10, step: 0.01 }),
        sizeFactor: PD.Numeric(0.5, { min: 0, max: 10, step: 0.1 }, { label: 'Line size factor' }),
        linearSegments: PD.Numeric(8, { min: 1, max: 48, step: 1 }),
        radialSegments: PD.Numeric(8, { min: 2, max: 56, step: 2 }),
      };
    case 'target':
      return {
        occluder: PD.Select(
          'auto',
          [
            ['auto', 'Given'],
            ['compute', 'Computed where none'],
            ['off', 'Off'],
          ],
          { label: 'Occluder grid' },
        ),
        maxParticles: PD.Numeric(0, { min: 0, max: 50_000_000, step: 100_000 }, { label: 'Max particles' }),
        structure: PD.Group(
          {
            type: PD.Select('spacefill', [
              ['spacefill', 'Spacefill'],
              ['blob-surface', 'Blob surface'],
            ]),
            sizeFactor: PD.Numeric(1, { min: 0.01, max: 10, step: 0.01 }),
            detail: PD.Numeric(0, { min: 0, max: 3, step: 1 }),
          },
          { description: 'Targets that are structures.' },
        ),
        volume: PD.Group(
          {
            type: PD.Select('isosurface', [
              ['isosurface', 'Isosurface'],
              ['dot', 'Dot'],
            ]),
            scaleByRadius: PD.Boolean(false),
          },
          { description: 'Targets that are maps.' },
        ),
        shape: PD.Group({ scaleByRadius: PD.Boolean(true) }, { description: 'Targets that are shapes.' }),
      };
  }
}

// --- Themes ---

export type ColorThemeName =
  | 'particle-index'
  | 'particle-entity'
  | 'particle-compartment'
  | 'particle-hierarchy'
  | 'particle-attribute'
  | 'uniform';

export const colorThemeList: [ColorThemeName, string][] = [
  ['particle-index', 'Particle index'],
  ['particle-entity', 'Entity'],
  ['particle-compartment', 'Compartment'],
  ['particle-hierarchy', 'Hierarchy'],
  ['particle-attribute', 'Attribute'],
  ['uniform', 'Uniform'],
];

export const colorThemeLabel = (n: string) => colorThemeList.find(([k]) => k === n)?.[1] ?? n;

/** The palette's data colors (dark-2), a scale's (red-white-blue): what the swatches and the fake canvas paint. */
export const Dark2 = [0x1b9e77, 0xd95f02, 0x7570b3, 0xe7298a, 0x66a61e, 0xe6ab02, 0xa6761d, 0x666666];
export const RedWhiteBlue = [0xb2182b, 0xf7f7f7, 0x2166ac];

/** A theme's params for a list (the attribute theme lists the list's own columns). */
export function colorThemeParams(name: string, attributes: readonly { column: string; label: string }[]): PD.Params {
  switch (name) {
    case 'particle-index':
      return {
        palette: PD.Select('dark-2', [
          ['dark-2', 'Dark 2'],
          ['set-1', 'Set 1'],
          ['many-distinct', 'Many distinct'],
        ]),
      };
    case 'particle-entity':
      return { by: PD.Select('name', PD.arrayToOptions(['name', 'function'] as const)) };
    case 'particle-hierarchy':
      return {
        by: PD.Select('name', PD.arrayToOptions(['name', 'function'] as const)),
        variability: PD.Numeric(20, { min: 1, max: 180, step: 1 }),
        shift: PD.Numeric(0, { min: 0, max: 100, step: 1 }),
      };
    case 'particle-attribute': {
      const options: [string, string][] = attributes.length
        ? attributes.map((a) => [a.column, a.label])
        : [['', 'None']];
      return {
        attribute: PD.Select(options[0][0], options),
        domain: PD.MappedStatic('auto', { auto: PD.Group({}), custom: PD.Group({ range: PD.Interval([0, 1]) }) }),
        list: PD.Select('red-white-blue', [
          ['red-white-blue', 'Red white blue'],
          ['viridis', 'Viridis'],
          ['turbo', 'Turbo'],
        ]),
      };
    }
    case 'uniform':
      return { value: PD.Color(Color(0x9e9e9e)) };
    default:
      return {};
  }
}

export const sizeThemeList: [string, string][] = [
  ['particle-size', 'Particle size'],
  ['uniform', 'Uniform'],
];

export const sizeThemeParams: Record<string, PD.Params> = {
  'particle-size': {
    scale: PD.Numeric(1, { min: 0, max: 100, step: 0.1 }),
    defaultSize: PD.Numeric(
      0,
      { min: 0, max: 1000, step: 0.1 },
      { description: 'The radius of a particle without one; 0: half the typical distance between neighbors.' },
    ),
  },
  uniform: { value: PD.Numeric(1, { min: 0, max: 20, step: 0.1 }) },
};

// --- The source form: a format's read params ---

export type FormatId = 'star' | 'mmcif' | 'simularium' | 'mspk';

export const formatLabels: Record<FormatId, string> = {
  star: 'RELION STAR',
  mmcif: 'mmCIF assembly',
  simularium: 'Simularium',
  mspk: 'Particle pack',
};

export function sourceParams(format: FormatId, choices: { tomograms?: string[]; types?: string[] }): PD.Params {
  switch (format) {
    case 'star':
      return {
        tomograms: PD.MultiSelect(
          (choices.tomograms ?? []).slice(0, 1),
          (choices.tomograms ?? []).map((t) => [t, t] as [string, string]),
          { description: 'The tomograms read; none: all.' },
        ),
        pixelSize: PD.Numeric(0, { min: 0, max: 100, step: 0.01 }, { description: '0: from the file.' }),
        particleRadius: PD.Numeric(
          0,
          { min: 0, max: 1000, step: 1 },
          { description: '0: from the file, else half the typical distance between neighbors.' },
        ),
      };
    case 'mmcif':
      return {
        assemblyId: PD.Select('1', [['1', 'Assembly 1']], { label: 'Assembly' }),
        variant: PD.Select('auto', PD.arrayToOptions(['auto', 'cellpack', 'standard', 'petworld'] as const)),
        resolveTargets: PD.Boolean(true, { label: 'Targets', description: 'Build each chain as its target.' }),
      };
    case 'simularium':
      return {
        types: PD.MultiSelect(
          [],
          (choices.types ?? []).map((t) => [t, t] as [string, string]),
          { label: 'Agent types', description: 'None: all.' },
        ),
        scale: PD.Numeric(0, { min: 0, max: 1000, step: 0.1 }, { description: '0: from the file’s units.' }),
        loadGeometries: PD.Boolean(true, { label: 'Load geometries' }),
      };
    case 'mspk':
      return { label: PD.Text('') };
  }
}

// --- A tiled list, a list's playback, its unit cell ---

export const tilesParams = {
  follow: PD.Boolean(true, { label: 'Follow the camera' }),
  budget: PD.Numeric(1_000_000, { min: 10_000, max: 10_000_000, step: 10_000 }, { label: 'Particles per step' }),
  maxParticles: PD.Numeric(
    0,
    { min: 0, max: 50_000_000, step: 100_000 },
    { label: 'Draw at most', description: '0: no cap.' },
  ),
  occlusion: PD.Boolean(true, { description: 'Skip tiles hidden behind others.' }),
};

export const playbackParams = {
  mode: PD.Select(
    'loop',
    [
      ['loop', 'Loop'],
      ['palindrome', 'Palindrome'],
      ['once', 'Once'],
    ],
    { label: 'Mode' },
  ),
  secondsPerPass: PD.Numeric(5, { min: 1, max: 120, step: 1 }, { label: 'Seconds per pass' }),
};

export const cellParams = {
  color: PD.Color(Color(0x808080)),
  opacity: PD.Numeric(100, { min: 0, max: 100, step: 1 }),
};
