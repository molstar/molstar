/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Mat4, Vec2, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type ScreenEffect, updateBounds } from '@molstar/graphics/canvas3d/effects/effect';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { TextureSpec, UniformSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
// its programs, per backend (a build of one backend stubs the other's module)
import './depth-tint.glsl-programs.js';
import './depth-tint.wgsl-programs.js';

export const DepthTintParams = {
  strength: PD.Numeric(
    0.5,
    { min: 0, max: 1, step: 0.01 },
    { description: 'How far the farthest pixels go toward the tint: 1 all the way', immediateUpdate: true },
  ),
  desaturation: PD.Numeric(
    0.5,
    { min: 0, max: 1, step: 0.01 },
    { description: 'How much the farthest pixels lose their color, before the tint', immediateUpdate: true },
  ),
  start: PD.Numeric(
    0.3,
    { min: 0, max: 1, step: 0.01 },
    {
      description: "Where the tint starts, as a fraction of the scene's depth (from the near to the far clip plane)",
      immediateUpdate: true,
    },
  ),
  end: PD.Numeric(
    1,
    { min: 0, max: 1, step: 0.01 },
    { description: "Where the tint is full, as a fraction of the scene's depth", immediateUpdate: true },
  ),
  color: PD.Color(Color(0x6a7f99), { description: 'The color the far pixels go toward' }),
};

export const DepthTintParam = PD.MappedStatic(
  'off',
  {
    on: PD.Group(DepthTintParams),
    off: PD.Group({}),
  },
  {
    cycle: true,
    label: 'Depth Tint',
    description: 'The scene tinted and desaturated with distance, a depth cue beside fog (the background untouched)',
    hideIf: (p) => p.enabled === false,
  },
);

export type DepthTintProps = PD.Values<{ v: typeof DepthTintParam }>['v'];

const DepthTintSchema = {
  ...QuadSchema,
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  // the opaque scene depth (the `depth` product): a depth texture, or packed `rgba` (WebGL without depth textures)
  tSceneDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uTexSizeInv: UniformSpec('v2'),
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  // tagged: adapted to the backend's clip depth range, as the depth is read
  uInvProjection: { ...UniformSpec('m4'), depthRange: 'inverse' as const },
  uNear: UniformSpec('f'),
  uFar: UniformSpec('f'),
  uStart: UniformSpec('f'),
  uEnd: UniformSpec('f'),
  uStrength: UniformSpec('f'),
  uDesaturation: UniformSpec('f'),
  uColor: UniformSpec('v3'),
};

/** The program, by name: its GLSL and WGSL registered by the program modules */
export const DepthTintShaderCode = ShaderCode('depth-tint');

/**
 * A depth tint: each pixel of the opaque scene desaturated and mixed toward a color by its view distance, from `start`
 * to `end` of the scene's depth (the camera's near to far clip plane, which follow the scene's extent); premultiplied,
 * the alpha kept. It reads the opaque depth: a transparent object takes the tint of what is behind it, and over the
 * background (nothing there) it is untouched. In the color group after tone mapping, before grading
 */
export const DepthTintEffect: ScreenEffect<DepthTintProps> = {
  id: 'depthTint',
  param: DepthTintParam,
  stage: 'color',
  classes: ['tint'],
  after: ['tone'],
  before: ['grade'],
  order: -10,
  phase: 'output',
  reads: ['depth'],
  programs: [DepthTintShaderCode],
  isEnabled: (props) =>
    props.name === 'on' && (props.params.strength > 0 || props.params.desaturation > 0) && props.params.start < 1,
  create(ctx) {
    const values: Values<typeof DepthTintSchema> = {
      ...QuadValues,
      tColor: ValueCell.create(ctx.input),
      tSceneDepth: ValueCell.create(ctx.input),
      uTexSizeInv: ValueCell.create(Vec2.create(1 / ctx.width, 1 / ctx.height)),
      uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
      uInvProjection: ValueCell.create(Mat4.identity()),
      uNear: ValueCell.create(1),
      uFar: ValueCell.create(10000),
      uStart: ValueCell.create(0.3),
      uEnd: ValueCell.create(1),
      uStrength: ValueCell.create(0.5),
      uDesaturation: ValueCell.create(0.5),
      uColor: ValueCell.create(Vec3()),
    };
    const renderItem = ctx.graphics.createComputeRenderItem(
      'triangles',
      DepthTintShaderCode,
      { ...DepthTintSchema },
      values,
    );
    const renderable = createComputeRenderable(renderItem, values);
    return {
      plan(b, io, props) {
        if (props.name !== 'on') return;
        const depth = io.products.get('depth')?.texture;
        let needsUpdate = false;
        if (values.tColor.ref.value !== io.input) {
          ValueCell.update(values.tColor, io.input);
          needsUpdate = true;
        }
        if (depth && values.tSceneDepth.ref.value !== depth) {
          ValueCell.update(values.tSceneDepth, depth);
          needsUpdate = true;
        }
        if (needsUpdate) renderable.update();
        if (b.drawing) {
          const { camera } = io;
          const { strength, desaturation, start, end, color } = props.params;
          ValueCell.update(values.uInvProjection, Mat4.invert(values.uInvProjection.ref.value, camera.projection));
          ValueCell.updateIfChanged(values.uNear, camera.near);
          ValueCell.updateIfChanged(values.uFar, camera.far);
          ValueCell.updateIfChanged(values.uStart, start);
          // above the start: a step there when they meet
          ValueCell.updateIfChanged(values.uEnd, Math.max(end, start + 1e-4));
          // no depth (none drawn yet): the image as it is
          ValueCell.updateIfChanged(values.uStrength, depth ? strength : 0);
          ValueCell.updateIfChanged(values.uDesaturation, depth ? desaturation : 0);
          ValueCell.update(values.uColor, Color.toVec3Normalized(values.uColor.ref.value, color));
          updateBounds(values.uBounds, io.viewport, io.input.getWidth(), io.input.getHeight());
        }
        b.fullscreen(renderable, io.output, io.viewport, { label: 'depth-tint' });
      },
      setSize(width, height) {
        ValueCell.update(values.uTexSizeInv, Vec2.set(values.uTexSizeInv.ref.value, 1 / width, 1 / height));
      },
      getByteCount: () => 0,
      dispose: () => renderable.dispose(),
    };
  },
};
