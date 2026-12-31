/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ValueCell } from '@molstar/core/util';
import { clamp } from '@molstar/core/math/interpolate';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { type ComputeRenderable, createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { DefineSpec, TextureSpec, UniformSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { RenderState } from '@molstar/graphics/gl/render-state';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import type { Texture } from '@molstar/graphics/gl/texture';
import type { Camera } from '../camera.js';
import { getTargetProjection } from '../camera/util.js';
import { updateBounds } from '../effects/effect.js';
import type { PassBuilder } from './pass-builder.js';
import type { PassTargets } from './pass-targets.js';

/** How far apart the taps of each pass are, in pixels (`illuminationReach`: their sum) */
export const DenoiseSteps: readonly number[] = [1, 2, 4, 8];

/**
 * How much the light may differ, within `IlluminationParams.denoiseTolerance`, averaged over `rays` rays a pixel: the
 * upper end for one, then falling faster than the noise, of which ever less is in a difference. `samples` of such averages
 * make up the image, which takes some of their noise out itself
 */
export function getDenoiseTolerance([min, max]: readonly [number, number], rays: number, samples: number) {
  return clamp(max * Math.pow(rays * Math.sqrt(samples), -0.9), min, max);
}

/**
 * The illumination denoiser (`effects.md §4`): averages the traced light of the pixels around on the same surface, in
 * passes of 3 × 3 taps, each twice as far apart as those of the one before (an à-trous filter)
 */
export class DenoisePass {
  private readonly targets: readonly [RenderTarget, RenderTarget];
  /** what the passes share */
  private readonly shared: ReturnType<typeof getSharedValues>;
  private readonly renderables: readonly DenoiseRenderable[];
  private readonly fillRenderable: DenoiseRenderable;
  private readonly projection = Mat4();

  constructor(
    graphics: GraphicsContext,
    targets: PassTargets,
    light: Texture,
    normal: Texture,
    depth: Texture,
    /** `fill`'s */
    quarterLight: Texture,
  ) {
    const width = light.getWidth();
    const height = light.getHeight();
    // light above 1 (beside an emitter) and steps finer than 8 bits
    const type = graphics.capabilities.halfFloatRenderTarget ? 'fp16' : 'float32';
    const createTarget = () => targets.createRenderTarget(width, height, 'none', type, 'nearest');
    this.targets = [createTarget(), createTarget()];
    this.shared = getSharedValues(normal, depth);
    this.renderables = DenoiseSteps.map((step, i) =>
      getDenoiseRenderable(graphics, this.shared, i === 0 ? light : this.targets[(i - 1) % 2].texture, step),
    );
    this.fillRenderable = getDenoiseRenderable(graphics, this.shared, quarterLight, 2, true);
  }

  setSize(width: number, height: number) {
    for (const target of this.targets) target.setSize(width, height);
    const { uTexSize } = this.shared;
    ValueCell.update(uTexSize, Vec2.set(uTexSize.ref.value, width, height));
  }

  getByteCount() {
    return this.targets[0].getByteCount() + this.targets[1].getByteCount();
  }

  /** Sets what the passes share for `camera` */
  private update(camera: Camera) {
    const { uTexSize, uBounds, uEye, uNear, uFar, dOrthographic } = this.shared;
    const [width, height] = uTexSize.ref.value;
    const { viewport } = camera;
    const projection = getTargetProjection(this.projection, camera.projection, viewport, width, height);
    const orthographic = camera.state.mode === 'orthographic' ? 1 : 0;
    if (dOrthographic.ref.value !== orthographic) {
      ValueCell.update(dOrthographic, orthographic);
      for (const renderable of this.renderables) renderable.update();
      this.fillRenderable.update();
    }
    ValueCell.updateIfChanged(uNear, camera.near);
    ValueCell.updateIfChanged(uFar, camera.far);
    updateBounds(uBounds, viewport, width, height);
    ValueCell.update(
      uEye,
      Vec3.set(
        uEye.ref.value,
        (width / 2) * (1 - projection[8]),
        (height / 2) * (1 - projection[9]),
        (width / 2) * projection[0],
      ),
    );
  }

  /**
   * Draws the light of all pixels into `target` (`TracingHistory.accumulateTarget`) where that of the first of each 2 x 2
   * is traced (`TracingPass.quarterTarget`), each from those around on its surface; in the current viewport, `camera`'s
   */
  fill(b: PassBuilder, camera: Camera, target: RenderTarget) {
    this.update(camera);
    b.begin(target, { label: 'trace fill' });
    b.quad(this.fillRenderable, RenderState.Default);
  }

  /**
   * `light` (`TracingHistory.accumulateTarget`) denoised, its differences up to about `tolerance` taken for noise; drawn
   * in the current viewport, `camera`'s
   */
  render(b: PassBuilder, camera: Camera, light: Texture, tolerance: number): Texture {
    this.update(camera);
    const { tLight } = this.renderables[0].values;
    const lightChanged = tLight.ref.value !== light;
    if (lightChanged) ValueCell.update(tLight, light);

    // each pass' light is smoother than what it read: its differences more likely the surface's, so half the tolerance
    this.renderables.forEach((renderable, i) => {
      ValueCell.updateIfChanged(renderable.values.uTolerance, tolerance / 2 ** i);
      if (i === 0 && lightChanged) renderable.update();
      b.begin(this.targets[i % 2], { label: 'denoise' });
      b.quad(renderable, RenderState.Default);
    });
    return this.targets[(this.renderables.length - 1) % 2].texture;
  }

  /** Frees its programs on the context, which may outlive the pass (`Passes.destroy`); the pass is not drawn after */
  destroy() {
    for (const renderable of this.renderables) renderable.dispose();
    this.fillRenderable.dispose();
  }
}

//

export const DenoiseSchema = {
  ...QuadSchema,
  /** the traced light, or as the pass before leaves it; that of the first pixel of each 2 x 2 (`dFill`) */
  tLight: TextureSpec('texture', 'rgba', 'float', 'nearest'),
  /** octahedral-encoded normals, `packNormalToRGBA` */
  tNormal: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uTexSize: UniformSpec('v2'),
  /** the view's rectangle in uv (`updateBounds`): the taps stay within it */
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  /**
   * the view's eye in units of pixels: over the target's pixel `xy` from the bottom left, `z` from it (orthographic:
   * pixels per unit)
   */
  uEye: UniformSpec('v3'),

  dOrthographic: DefineSpec('number'),
  uNear: UniformSpec('f'),
  uFar: UniformSpec('f'),

  /** how far apart the taps are, in pixels */
  uStep: UniformSpec('f'),
  uTolerance: UniformSpec('f'),
  /** each pixel's light is made of that of the traced ones around, no matter how it differs (`DenoisePass.fill`) */
  dFill: DefineSpec('boolean'),
};
export const DenoiseShaderCode = ShaderCode('illumination-denoise');
type DenoiseRenderable = ComputeRenderable<Values<typeof DenoiseSchema>>;

function getSharedValues(normal: Texture, depth: Texture) {
  return {
    ...QuadValues,
    tNormal: ValueCell.create(normal),
    tDepth: ValueCell.create(depth),
    uTexSize: ValueCell.create(Vec2.create(depth.getWidth(), depth.getHeight())),
    uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
    uEye: ValueCell.create(Vec3()),

    dOrthographic: ValueCell.create(0),
    uNear: ValueCell.create(1),
    uFar: ValueCell.create(10000),
  };
}

function getDenoiseRenderable(
  graphics: GraphicsContext,
  shared: ReturnType<typeof getSharedValues>,
  light: Texture,
  step: number,
  fill = false,
): DenoiseRenderable {
  const values: Values<typeof DenoiseSchema> = {
    ...shared,
    tLight: ValueCell.create(light),
    uStep: ValueCell.create(step),
    uTolerance: ValueCell.create(1),
    dFill: ValueCell.create(fill),
  };

  const schema = { ...DenoiseSchema };
  const renderItem = graphics.createComputeRenderItem('triangles', DenoiseShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}
