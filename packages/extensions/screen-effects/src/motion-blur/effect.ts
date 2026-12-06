/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Mat4, Vec2, Vec4 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type ScreenEffect, updateBounds } from '@molstar/graphics/canvas3d/effects/effect';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { TextureSpec, UniformSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
// its programs, per backend (stubbed by a build of the other backend)
import './motion-blur.glsl-programs.js';
import './motion-blur.wgsl-programs.js';

export const MotionBlurParams = {
  shutter: PD.Numeric(
    0.5,
    { min: 0, max: 1, step: 0.05 },
    { description: "The part of the camera's motion since the last frame that is blurred over (1: all of it)" },
  ),
  samples: PD.Numeric(8, { min: 2, max: 32, step: 1 }, { description: 'Reads along the motion per pixel' }),
};

export const MotionBlurParam = PD.MappedStatic(
  'off',
  {
    on: PD.Group(MotionBlurParams),
    off: PD.Group({}),
  },
  {
    cycle: true,
    label: 'Motion Blur',
    description: "The image blurred along the camera's motion since the last frame (not the objects' own motion)",
    hideIf: (p) => p.enabled === false,
  },
);

export type MotionBlurProps = PD.Values<{ v: typeof MotionBlurParam }>['v'];

/** Longer since the last frame than this (ms): a cut, not motion, and not blurred */
const MaxFrameGapMs = 250;

const MotionBlurSchema = {
  ...QuadSchema,
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  // the opaque scene depth (the `depth` product): a depth texture, or packed `rgba` (WebGL without depth textures)
  tSceneDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uTexSizeInv: UniformSpec('v2'),
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  // tagged: adapted to the backend's clip depth range, as the depth is read
  uInvViewProjection: { ...UniformSpec('m4'), depthRange: 'inverse' as const },
  uPrevViewProjection: { ...UniformSpec('m4'), depthRange: 'projection' as const },
  /** 0: the input as it is (the camera still, no previous frame) */
  uShutter: UniformSpec('f'),
  uSamples: UniformSpec('i'),
};

export const MotionBlurShaderCode = ShaderCode('motion-blur');

/**
 * Camera motion blur: each pixel's position in the last frame drawn reprojected from its depth and the last frame's
 * view-projection (`EffectIO.view`), the image read along the way between. The objects' own motion is not blurred (no
 * velocity output). Drawn as its input where the camera is still, before the first frame, in stereo and XR, and after a
 * gap (a cut); once blurred it asks for another frame, so the image settles when the camera stops
 */
export const MotionBlurEffect: ScreenEffect<MotionBlurProps> = {
  id: 'motionBlur',
  param: MotionBlurParam,
  stage: 'optics',
  classes: ['motion'],
  // as the standard chains: the image in focus or not, then blurred by the motion
  after: ['focus'],
  order: 5,
  phase: 'output',
  reads: ['depth'],
  programs: [MotionBlurShaderCode],
  isEnabled: (props) => props.name === 'on' && props.params.shutter > 0,
  create(ctx) {
    const values: Values<typeof MotionBlurSchema> = {
      ...QuadValues,
      tColor: ValueCell.create(ctx.input),
      tSceneDepth: ValueCell.create(ctx.input),
      uTexSizeInv: ValueCell.create(Vec2.create(1 / ctx.width, 1 / ctx.height)),
      uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
      uInvViewProjection: ValueCell.create(Mat4.identity()),
      uPrevViewProjection: ValueCell.create(Mat4.identity()),
      uShutter: ValueCell.create(0),
      uSamples: ValueCell.create(8),
    };
    const renderItem = ctx.graphics.createComputeRenderItem(
      'triangles',
      MotionBlurShaderCode,
      { ...MotionBlurSchema },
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
          const { camera, view } = io;
          const previous = view?.previous;
          const moved =
            !!depth &&
            !!previous &&
            // a gap of a frame: not a cut (a pause, a video's frames from 0 again, a loop restarted: a negative one)
            view!.time - previous.time >= 0 &&
            view!.time - previous.time <= MaxFrameGapMs &&
            // the frame's view-projection, not the camera's: a sample's (multi-sampling) is jittered, not moved
            !Mat4.areEqual(previous.viewProjection, view!.viewProjection, 1e-6);
          ValueCell.updateIfChanged(values.uShutter, moved ? props.params.shutter : 0);
          ValueCell.updateIfChanged(values.uSamples, props.params.samples);
          if (moved) {
            Mat4.invert(values.uInvViewProjection.ref.value, camera.projectionView);
            ValueCell.update(values.uInvViewProjection, values.uInvViewProjection.ref.value);
            ValueCell.update(
              values.uPrevViewProjection,
              Mat4.copy(values.uPrevViewProjection.ref.value, previous!.viewProjection),
            );
            // the next frame drawn even if the camera stops: the image settles unblurred
            view!.requestFrame();
          }
          updateBounds(values.uBounds, io.viewport, io.input.getWidth(), io.input.getHeight());
        }
        b.fullscreen(renderable, io.output, io.viewport, { label: 'motion-blur' });
      },
      setSize(width, height) {
        ValueCell.update(values.uTexSizeInv, Vec2.set(values.uTexSizeInv.ref.value, 1 / width, 1 / height));
      },
      getByteCount: () => 0,
      dispose: () => renderable.dispose(),
    };
  },
};
