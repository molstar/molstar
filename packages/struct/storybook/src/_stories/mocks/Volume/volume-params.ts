/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A volume representation's full params as the engine declares them (graphics repr/volume: isosurface.ts,
// direct-volume.ts, slice.ts, dot.ts; geo/geometry base, mesh, spheres, image, direct-volume; theme/color uniform,
// volume-value, volume-instance; theme/size uniform, volume-value), mirrored by hand: the storybook does not depend on
// @molstar/graphics. Names, defaults and ranges are the engine's; a few rarely touched base params (clip, LOD, culling,
// instance granularity) are left out, said in the notes.

import { Color } from '@molstar/core/util/color/color';
import { ColorNames } from '@molstar/core/util/color/names';
import { getPaletteParams } from '@molstar/core/util/color/palette';
import { Material } from '@molstar/core/util/material';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { ValueStats } from '@molstar/ui/components/histogram/histogram';

export type ReprType = 'isosurface' | 'direct-volume' | 'slice' | 'dot';

/** The engine's volume representations a map without segments offers (repr/volume/catalog.ts; Segment needs one). */
export const reprTypes: readonly {
  value: ReprType;
  label: string;
  icon: 'surface' | 'cloud' | 'volume-slice' | 'grip-vertical';
}[] = [
  { value: 'isosurface', label: 'Isosurface', icon: 'surface' },
  { value: 'direct-volume', label: 'Direct volume', icon: 'cloud' },
  { value: 'slice', label: 'Slice', icon: 'volume-slice' },
  { value: 'dot', label: 'Dot', icon: 'grip-vertical' },
];

export const reprLabel = (t: ReprType) => reprTypes.find((r) => r.value === t)?.label ?? t;

/** The engine's `Volume.IsoValue`: relative (σ from the mean) or absolute (map units). */
export type IsoValue = { kind: 'relative'; relativeValue: number } | { kind: 'absolute'; absoluteValue: number };

export const toAbsolute = (v: IsoValue, s: ValueStats) =>
  v.kind === 'absolute' ? v.absoluteValue : s.mean + v.relativeValue * s.sigma;
export const toRelative = (v: IsoValue, s: ValueStats) =>
  v.kind === 'relative' ? v.relativeValue : (v.absoluteValue - s.mean) / (s.sigma || 1);

const precision = (x: number, p: number) => Number(x.toPrecision(p));

/** `Volume.createIsoValueParam` for a map's statistics (model/volume/volume.ts): the kind, then its number. */
export function isoValueParam(s: ValueStats) {
  const relMin = (s.min - s.mean) / s.sigma;
  const relMax = (s.max - s.mean) / s.sigma;
  return PD.Conditioned<IsoValue, PD.Base<IsoValue>, { absolute: PD.Base<IsoValue>; relative: PD.Base<IsoValue> }>(
    { kind: 'relative', relativeValue: 2 },
    {
      absolute: PD.Converted(
        (v: IsoValue) => toAbsolute(v, s),
        (v: number): IsoValue => ({ kind: 'absolute', absoluteValue: v }),
        PD.Numeric(s.mean, { min: s.min, max: s.max, step: precision(s.sigma / 100, 2) }, { immediateUpdate: true }),
      ) as unknown as PD.Base<IsoValue>,
      relative: PD.Converted(
        (v: IsoValue) => toRelative(v, s),
        (v: number): IsoValue => ({ kind: 'relative', relativeValue: v }),
        PD.Numeric(
          Math.min(1, relMax),
          { min: relMin, max: relMax, step: precision(Math.round((s.max - s.min) / s.sigma) / 100, 2) },
          { immediateUpdate: true },
        ),
      ) as unknown as PD.Base<IsoValue>,
    },
    (v: IsoValue) => (v.kind === 'absolute' ? 'absolute' : 'relative'),
    (v: IsoValue, c: 'absolute' | 'relative'): IsoValue =>
      c === 'absolute'
        ? { kind: 'absolute', absoluteValue: toAbsolute(v, s) }
        : { kind: 'relative', relativeValue: toRelative(v, s) },
    { isEssential: true, label: 'Iso value' },
  );
}

const quality = PD.Select(
  'auto',
  PD.arrayToOptions(['custom', 'auto', 'highest', 'higher', 'high', 'medium', 'low', 'lower', 'lowest'] as const),
  { description: 'Visual/rendering quality of the representation.' },
);

/** BaseGeometry.Params, the parts a person sets (geo/geometry/base.ts). */
const base = {
  alpha: PD.Numeric(
    1,
    { min: 0, max: 1, step: 0.01 },
    { label: 'Opacity', isEssential: true, description: 'How opaque/transparent the representation is rendered.' },
  ),
  quality,
  material: Material.getParam(),
  emissive: PD.Numeric(0, { min: 0, max: 1, step: 0.01 }),
  density: PD.Numeric(
    0.2,
    { min: 0, max: 1, step: 0.01 },
    { description: 'Density value to estimate object thickness.' },
  ),
};

const xrayShaded = PD.Select<boolean | 'inverted'>(false, [
  [false, 'Off'],
  [true, 'On'],
  ['inverted', 'Inverted'],
]);

/** Mesh.Params' shading (geo/geometry/mesh/mesh.ts). */
const mesh = {
  doubleSided: PD.Boolean(false),
  flipSided: PD.Boolean(false),
  flatShaded: PD.Boolean(false),
  ignoreLight: PD.Boolean(false),
  celShaded: PD.Boolean(false),
  xrayShaded,
  transparentBackfaces: PD.Select('off', PD.arrayToOptions(['off', 'on', 'opaque'] as const)),
  solidInterior: PD.Boolean(false, {
    description: 'Render a solid cap where the camera near plane or a clip object cuts a closed surface',
  }),
};

/**
 * The type's params for a map: `isoValue` with the map's range (`getIsosurfaceParams`), the rest the engine's. Direct
 * volume's `controlPoints` (a line graph) is the transfer function editor above the form, so it is not repeated here.
 */
export function typeParams(type: ReprType, s: ValueStats): PD.Params {
  const isoValue = isoValueParam(s);
  switch (type) {
    case 'isosurface':
      return {
        isoValue,
        visuals: PD.MultiSelect(
          ['solid'],
          [
            ['solid', 'Solid'],
            ['wireframe', 'Wireframe'],
          ],
        ),
        wrap: PD.Select('auto', PD.arrayToOptions(['off', 'on', 'auto'] as const)),
        floodfill: PD.Select('off', PD.arrayToOptions(['off', 'inside', 'outside'] as const), {
          description: 'If and how to floodfill the volume. Note that this disables GPU support.',
        }),
        tryUseGpu: PD.Boolean(true, { hideIf: (p: any) => p.floodfill !== 'off' }),
        gpuDataType: PD.Select('byte', PD.arrayToOptions(['byte', 'float', 'halfFloat'] as const), {
          hideIf: (p: any) => !p.tryUseGpu || p.floodfill !== 'off',
        }),
        sizeFactor: PD.Numeric(3, { min: 0, max: 10, step: 0.1 }),
        bumpFrequency: PD.Numeric(1, { min: 0, max: 10, step: 0.1 }),
        ...mesh,
        ...base,
      };
    case 'direct-volume':
      return {
        stepsPerCell: PD.Numeric(2, { min: 1, max: 10, step: 1 }),
        preIntegration: PD.Boolean(true, {
          description: 'Opacity from the transfer function integrated between consecutive samples.',
        }),
        surfaceOpacity: PD.Numeric(
          0.3,
          { min: 0.05, max: 0.95, step: 0.05 },
          { description: 'Opacity along a ray at which the volume counts as solid.' },
        ),
        ignoreLight: PD.Boolean(false),
        celShaded: PD.Boolean(false),
        xrayShaded,
        dataType: PD.Select('byte', PD.arrayToOptions(['byte', 'float', 'halfFloat'] as const)),
        ...base,
      };
    case 'slice':
      return {
        dimension: PD.MappedStatic(
          'x',
          {
            x: PD.Numeric(0, { min: 0, max: 79, step: 1 }, { immediateUpdate: true }),
            y: PD.Numeric(0, { min: 0, max: 99, step: 1 }, { immediateUpdate: true }),
            z: PD.Numeric(0, { min: 0, max: 143, step: 1 }, { immediateUpdate: true }),
            relativeX: PD.Numeric(0, { min: 0, max: 1, step: 0.01 }, { immediateUpdate: true }),
            relativeY: PD.Numeric(0, { min: 0, max: 1, step: 0.01 }, { immediateUpdate: true }),
            relativeZ: PD.Numeric(0, { min: 0, max: 1, step: 0.01 }, { immediateUpdate: true }),
          },
          {
            isEssential: true,
            hideIf: (p: any) => p.mode !== 'grid',
            description: 'Slice position in grid coordinates.',
          },
        ),
        isoValue,
        mode: PD.Select('grid', PD.arrayToOptions(['grid', 'frame', 'plane'] as const)),
        offset: PD.Numeric(
          0,
          { min: -1, max: 1, step: 0.01 },
          { isEssential: true, hideIf: (p: any) => p.mode !== 'frame', description: 'Relative offset from center.' },
        ),
        axis: PD.Select('a', PD.arrayToOptions(['a', 'b', 'c'] as const), {
          isEssential: true,
          hideIf: (p: any) => p.mode !== 'frame',
          description: 'Axis of the frame.',
        }),
        rotation: PD.Group(
          {
            axis: PD.Vec3(Vec3.create(1, 0, 0), {}, { description: 'Axis of rotation' }),
            angle: PD.Numeric(0, { min: -180, max: 180, step: 1 }, { description: 'Axis rotation angle in Degrees' }),
          },
          { isExpanded: true, hideIf: (p: any) => p.mode !== 'frame' },
        ),
        plane: PD.Group(
          {
            point: PD.Vec3(Vec3.create(0, 0, 0), {}, { description: 'Plane point' }),
            normal: PD.Vec3(Vec3.create(1, 0, 0), {}, { description: 'Plane normal' }),
          },
          { isExpanded: true, hideIf: (p: any) => p.mode !== 'plane' },
        ),
        interpolation: PD.Select('bspline', [
          ['nearest', 'Nearest'],
          ['catmulrom', 'Catmulrom (Cubic)'],
          ['mitchell', 'Mitchell (Cubic)'],
          ['bspline', 'B-Spline (Cubic)'],
        ]),
        ...base,
      };
    case 'dot':
      return {
        isoValue,
        perturbPositions: PD.Boolean(false),
        sizeFactor: PD.Numeric(1, { min: 0, max: 10, step: 0.1 }),
        tryUseImpostor: PD.Boolean(true),
        detail: PD.Numeric(0, { min: 0, max: 3, step: 1 }),
        ignoreLight: PD.Boolean(false),
        celShaded: PD.Boolean(false),
        xrayShaded,
        solidInterior: PD.Boolean(true),
        ...base,
      };
  }
}

/** The default color theme of a type (the providers' `defaultColorTheme`). */
export const defaultColorTheme = (t: ReprType) => (t === 'direct-volume' ? 'volume-value' : 'uniform');

// --- The color themes for a volume (graphics/theme/color: uniform.ts, volume-value.ts, volume-instance.ts) ---

export const colorThemeList: [string, string][] = [
  ['uniform', 'Uniform'],
  ['volume-value', 'Volume Value'],
  ['volume-instance', 'Volume Instance'],
];

export const colorThemeParams: Record<string, PD.Params> = {
  uniform: {
    value: PD.Color(Color(0x3362b2)),
    saturation: PD.Numeric(0, { min: -6, max: 6, step: 0.1 }),
    lightness: PD.Numeric(0, { min: -6, max: 6, step: 0.1 }),
  },
  'volume-value': {
    colorList: PD.ColorList(
      {
        kind: 'interpolate',
        colors: [
          [ColorNames.white, 0],
          [ColorNames.red, 0.25],
          [ColorNames.white, 0.5],
          [ColorNames.blue, 0.75],
          [ColorNames.white, 1],
        ],
      },
      { offsets: true, isEssential: true },
    ),
    domain: PD.MappedStatic('auto', {
      custom: PD.Interval([-1, 1], { step: 0.001 }),
      auto: PD.Group({
        symmetric: PD.Boolean(false, { description: 'If true the automatic range is determined as [-|max|, |max|].' }),
      }),
    }),
    isRelative: PD.Boolean(false, {
      description: 'If true the value is treated as relative to the volume mean and sigma.',
    }),
    defaultColor: PD.Color(Color(0xcccccc)),
  },
  'volume-instance': getPaletteParams({ type: 'colors', colorList: 'many-distinct' }),
};

// --- The size themes for a volume (graphics/theme/size: uniform.ts, volume-value.ts) ---

export const sizeThemeList: [string, string][] = [
  ['uniform', 'Uniform'],
  ['volume-value', 'Volume Value'],
];

export const sizeThemeParams: Record<string, PD.Params> = {
  uniform: { value: PD.Numeric(1, { min: 0, max: 20, step: 0.1 }) },
  'volume-value': {
    scale: PD.Numeric(1, { min: 0.01, max: 10, step: 0.01 }),
    transform: PD.Select('linear', [
      ['linear', 'Linear'],
      ['quadratic', 'Quadratic'],
      ['cubic', 'Cubic'],
    ]),
    domain: PD.MappedStatic('auto', {
      custom: PD.Interval([0, 1], { step: 0.001, min: 0 }),
      auto: PD.Group({}),
    }),
  },
};

export const defaultsOf = (params: PD.Params | undefined) =>
  (params ? PD.getDefaultValues(params) : {}) as Record<string, unknown>;
