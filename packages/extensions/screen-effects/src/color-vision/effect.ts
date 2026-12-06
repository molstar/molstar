/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Mat3, Vec2, Vec4 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type ScreenEffect, updateBounds } from '@molstar/graphics/canvas3d/effects/effect';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { TextureSpec, UniformSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
// its programs, per backend (a build of one backend stubs the other's module)
import './color-vision.glsl-programs.js';
import './color-vision.wgsl-programs.js';
import { type MachadoDeficiency, MachadoMatrices } from './machado.js';

/** The colour vision simulated: an anomalous trichromacy by its cone (`MachadoDeficiency`) or none at all */
export type ColorVisionDeficiency = MachadoDeficiency | 'achromatopsia';

export const ColorVisionParams = {
  deficiency: PD.Select<ColorVisionDeficiency>(
    'deutan',
    [
      ['protan', 'Protan (red)'],
      ['deutan', 'Deutan (green)'],
      ['tritan', 'Tritan (blue)'],
      ['achromatopsia', 'Achromatopsia'],
    ],
    {
      description:
        'The color vision simulated, by the cones affected: protan red, deutan green, tritan blue; achromatopsia no color',
    },
  ),
  // the default is the most common deficiency, a moderate deuteranomaly (`ColorVisionPresets`' first)
  severity: PD.Numeric(
    0.6,
    { min: 0, max: 1, step: 0.05 },
    {
      description: 'From normal vision (0) through the anomalous trichromacies to the cones missing (1)',
      immediateUpdate: true,
    },
  ),
};

/**
 * Presets by prevalence (among men of European descent: deuteranomaly about 5%, protanomaly, protanopia and deuteranopia
 * about 1% each; tritan deficiencies and achromatopsia rare); the anomalies at a moderate severity, a choice (severity
 * varies between people, no figure is typical)
 */
export const ColorVisionPresets: [PD.Values<typeof ColorVisionParams>, string][] = [
  [{ deficiency: 'deutan', severity: 0.6 }, 'Deuteranomaly (moderate; the most common)'],
  [{ deficiency: 'protan', severity: 0.6 }, 'Protanomaly (moderate)'],
  [{ deficiency: 'deutan', severity: 1 }, 'Deuteranopia'],
  [{ deficiency: 'protan', severity: 1 }, 'Protanopia'],
  [{ deficiency: 'tritan', severity: 1 }, 'Tritanopia (rare)'],
  [{ deficiency: 'achromatopsia', severity: 1 }, 'Achromatopsia (rare)'],
];

export const ColorVisionParam = PD.MappedStatic(
  'off',
  {
    on: PD.Group(ColorVisionParams, { presets: ColorVisionPresets }),
    off: PD.Group({}),
  },
  {
    cycle: true,
    label: 'Color Vision',
    description:
      "How the image looks with a color vision deficiency, for checking a figure's colors (an image or video exported while on shows it too)",
    hideIf: (p) => p.enabled === false,
  },
);

export type ColorVisionProps = PD.Values<{ v: typeof ColorVisionParam }>['v'];

/** Achromatopsia: the luminance (Rec. 709) in every channel, row-major */
const Achromatopsia = [0.2126, 0.7152, 0.0722, 0.2126, 0.7152, 0.0722, 0.2126, 0.7152, 0.0722];
const Identity = [1, 0, 0, 0, 1, 0, 0, 0, 1];

/**
 * The matrix of `deficiency` at `severity` into `out` (column-major, as GL takes it), on linear RGB: Machado's at the
 * tabulated severities (0, 0.1, ..., 1), linear between them; achromatopsia's blended with the identity
 */
export function getColorVisionMatrix(out: Mat3, deficiency: ColorVisionDeficiency, severity: number): Mat3 {
  const s = Math.max(0, Math.min(1, severity));
  let a: readonly number[];
  let b: readonly number[];
  let t: number;
  if (deficiency === 'achromatopsia') {
    a = Identity;
    b = Achromatopsia;
    t = s;
  } else {
    const table = MachadoMatrices[deficiency];
    const i = Math.min(9, Math.floor(s * 10));
    a = table[i];
    b = table[i + 1];
    t = s * 10 - i;
  }
  for (let row = 0; row < 3; ++row) {
    for (let col = 0; col < 3; ++col) {
      const k = row * 3 + col;
      out[col * 3 + row] = a[k] + (b[k] - a[k]) * t;
    }
  }
  return out;
}

const ColorVisionSchema = {
  ...QuadSchema,
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uTexSizeInv: UniformSpec('v2'),
  // the view's rectangle in uv (`updateBounds`): its reads within it (the bounded reads of both backends)
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  uMatrix: UniformSpec('m3'),
  /** the extended range (`EffectIO.extended`): the light above white kept, not clamped */
  uExtended: UniformSpec('b'),
};

/** The program, by name: its GLSL and WGSL registered by the program modules */
export const ColorVisionShaderCode = ShaderCode('color-vision');

/**
 * Colour vision simulation: the image as with a colour vision deficiency, a matrix per pixel on linear RGB (the image's
 * sRGB decoded, encoded again after), the colour without its alpha. In the final group after sharpening, last of all
 * (it simulates the finished image); once on an accumulated image
 */
export const ColorVisionEffect: ScreenEffect<ColorVisionProps> = {
  id: 'colorVision',
  param: ColorVisionParam,
  stage: 'final',
  classes: ['simulate'],
  after: ['sharpen'],
  order: 100,
  phase: 'output',
  reads: [],
  programs: [ColorVisionShaderCode],
  isEnabled: (props) => props.name === 'on' && props.params.severity > 0,
  create(ctx) {
    const values: Values<typeof ColorVisionSchema> = {
      ...QuadValues,
      tColor: ValueCell.create(ctx.input),
      uTexSizeInv: ValueCell.create(Vec2.create(1 / ctx.width, 1 / ctx.height)),
      uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
      uMatrix: ValueCell.create(Mat3.identity()),
      uExtended: ValueCell.create(false),
    };
    const renderItem = ctx.graphics.createComputeRenderItem(
      'triangles',
      ColorVisionShaderCode,
      { ...ColorVisionSchema },
      values,
    );
    const renderable = createComputeRenderable(renderItem, values);
    let deficiency: ColorVisionDeficiency | undefined;
    let severity = -1;
    return {
      plan(b, io, props) {
        if (props.name !== 'on') return;
        if (values.tColor.ref.value !== io.input) {
          ValueCell.update(values.tColor, io.input);
          renderable.update();
        }
        if (b.drawing) {
          const p = props.params;
          if (p.deficiency !== deficiency || p.severity !== severity) {
            deficiency = p.deficiency;
            severity = p.severity;
            ValueCell.update(values.uMatrix, getColorVisionMatrix(values.uMatrix.ref.value, deficiency, severity));
          }
          ValueCell.updateIfChanged(values.uExtended, !!io.extended);
          updateBounds(values.uBounds, io.viewport, io.input.getWidth(), io.input.getHeight());
        }
        b.fullscreen(renderable, io.output, io.viewport, { label: 'color-vision' });
      },
      setSize(width, height) {
        ValueCell.update(values.uTexSizeInv, Vec2.set(values.uTexSizeInv.ref.value, 1 / width, 1 / height));
      },
      getByteCount: () => 0,
      dispose: () => renderable.dispose(),
    };
  },
};
