/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec2, Vec4 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type ScreenEffect, updateBounds } from '@molstar/graphics/canvas3d/effects/effect';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { TextureSpec, UniformSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
// its programs, per backend (a build of one backend stubs the other's module)
import './dither.glsl-programs.js';
import './dither.wgsl-programs.js';

export const DitherParams = {
  deband: PD.Boolean(true, {
    description: 'Smooth the 8-bit steps of gradients (a dark background with a glow, fog or a vignette), not edges',
  }),
  grain: PD.Numeric(
    0,
    { min: 0, max: 0.2, step: 0.005 },
    { description: 'Film grain: noise of this amplitude, strongest in the mid-tones', immediateUpdate: true },
  ),
  // a quantity of the image, not pixels (graphics spec, effects.md §1)
  grainSize: PD.Numeric(
    0.001,
    { min: 0.0005, max: 0.01, step: 0.0005 },
    {
      description: "A grain's size in heights of the image (0.001: about a pixel at 1080p); a pixel at least",
      immediateUpdate: true,
      hideIf: (p) => p.grain === 0,
    },
  ),
};

export const DitherParam = PD.MappedStatic(
  'off',
  {
    on: PD.Group(DitherParams),
    off: PD.Group({}),
  },
  {
    cycle: true,
    label: 'Dither & Grain',
    description: 'Gradients without banding (deband and dither before the 8-bit output), and film grain',
    hideIf: (p) => p.enabled === false,
  },
);

export type DitherProps = PD.Values<{ v: typeof DitherParam }>['v'];

const DitherSchema = {
  ...QuadSchema,
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uTexSizeInv: UniformSpec('v2'),
  // the view's rectangle in uv (`updateBounds`): its reads within it (the bounded reads of both backends)
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  /** 1 to deband, 0 not */
  uDeband: UniformSpec('f'),
  uGrain: UniformSpec('f'),
  /** the grain's size in pixels (`getGrainPixels`) */
  uGrainSize: UniformSpec('f'),
  /** the extended range (`EffectIO.extended`): the light above white kept, not clamped */
  uExtended: UniformSpec('b'),
};

/** A grain's size in pixels for `grainSize` in heights of a view `height` pixels high: a pixel at least */
export function getGrainPixels(grainSize: number, height: number) {
  return Math.max(1, grainSize * height);
}

/** The program, by name: its GLSL and WGSL registered by the program modules */
export const DitherShaderCode = ShaderCode('dither');

/**
 * Dither and grain: debanding (per pixel 4 reads at random places within 16 pixels; where all are within 3 levels of
 * it, their average: the steps of a gradient smoothed, an edge kept), a triangular dither of about a level (the smoothed
 * gradient not stepped again by the 8-bit output; none on a channel at black or white) and an optional film grain (luminance noise, strongest in the
 * mid-tones, in grains of `grainSize` heights of the view: value noise between their centers); on the colour without its alpha (premultiplied again after, the alpha kept). The noise fixed in screen
 * space (no redraw for it). In the final group after sharpening (CAS would sharpen the noise), before the colour vision
 * simulation (last of all); once on an accumulated image
 */
export const DitherEffect: ScreenEffect<DitherProps> = {
  id: 'dither',
  param: DitherParam,
  stage: 'final',
  classes: ['grain', 'dither'],
  after: ['sharpen'],
  before: ['simulate'],
  order: 0,
  phase: 'output',
  reads: [],
  programs: [DitherShaderCode],
  isEnabled: (props) => props.name === 'on',
  create(ctx) {
    const values: Values<typeof DitherSchema> = {
      ...QuadValues,
      tColor: ValueCell.create(ctx.input),
      uTexSizeInv: ValueCell.create(Vec2.create(1 / ctx.width, 1 / ctx.height)),
      uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
      uDeband: ValueCell.create(1),
      uGrain: ValueCell.create(0),
      uGrainSize: ValueCell.create(1),
      uExtended: ValueCell.create(false),
    };
    const renderItem = ctx.graphics.createComputeRenderItem('triangles', DitherShaderCode, { ...DitherSchema }, values);
    const renderable = createComputeRenderable(renderItem, values);
    return {
      plan(b, io, props) {
        if (props.name !== 'on') return;
        if (values.tColor.ref.value !== io.input) {
          ValueCell.update(values.tColor, io.input);
          renderable.update();
        }
        if (b.drawing) {
          ValueCell.updateIfChanged(values.uDeband, props.params.deband ? 1 : 0);
          ValueCell.updateIfChanged(values.uGrain, props.params.grain);
          ValueCell.updateIfChanged(values.uGrainSize, getGrainPixels(props.params.grainSize, io.viewport.height));
          ValueCell.updateIfChanged(values.uExtended, !!io.extended);
          updateBounds(values.uBounds, io.viewport, io.input.getWidth(), io.input.getHeight());
        }
        b.fullscreen(renderable, io.output, io.viewport, { label: 'dither' });
      },
      setSize(width, height) {
        ValueCell.update(values.uTexSizeInv, Vec2.set(values.uTexSizeInv.ref.value, 1 / width, 1 / height));
      },
      getByteCount: () => 0,
      dispose: () => renderable.dispose(),
    };
  },
};
