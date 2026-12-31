/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { PassBuilder } from './pass-builder.js';
import type { PassTargets } from './pass-targets.js';
import type { RenderPassTarget } from '@molstar/graphics/gl/context';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { Texture } from '@molstar/graphics/gl/texture';
import type { Renderer } from '@molstar/graphics/gl/renderer';
import type { Scene } from '@molstar/graphics/gl/scene';
import type { GraphicsRenderable } from '@molstar/graphics/gl/renderable';
import type { GaussianSplatsValues } from '@molstar/graphics/gl/renderable/gaussian-splats';
import { MaxLightChannels, type SplatLightLook } from '@molstar/graphics/gl/renderable/gaussian-splats-light';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { type ComputeRenderable, createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { TextureSpec, UniformSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { createRenderPassAttachments, type RenderPassAttachments } from '@molstar/graphics/gl/render-pass-attachments';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import { RenderState } from '@molstar/graphics/gl/render-state';
import { ValueCell } from '@molstar/core/util';
import { Color } from '@molstar/core/util/color';
import { Mat4, Vec2, Vec4 } from '@molstar/core/math/linear-algebra';
import type { ICamera } from '../camera.js';
// its programs, per backend (`programs/*.glsl-programs.ts`, `*.wgsl-programs.ts`)
import './programs/splat-light.glsl-programs.js';
import './programs/splat-light.wgsl-programs.js';

export const SplatLightSchema = {
  ...QuadSchema,
  tSplatLight: TextureSpec('texture', 'rgba', 'float', 'nearest'),
  uTexSize: UniformSpec('v2'),
  /** per channel where its window starts and one over its width */
  uWindowFrom: UniformSpec('v4'),
  uWindowScale: UniformSpec('v4'),
  /** per column a channel's color */
  uChannelColor: UniformSpec('m4'),
  uLinearColor: UniformSpec('b'),
  uTransparentBackground: UniformSpec('b'),
};
export const SplatLightShaderCode = ShaderCode('splat-light');
type SplatLightRenderable = ComputeRenderable<Values<typeof SplatLightSchema>>;

/** Objects summed together: of one look and one scale */
interface Sum {
  look: SplatLightLook;
  scale: Vec4;
  renderables: GraphicsRenderable[];
}

/**
 * The light of Gaussian splats that add theirs (`GaussianSplats.Params.light`): per sum the splats blended one onto
 * another into a float target, a channel a component, then its channels through their windows and colors, added to
 * what is drawn. The objects of a scene with the same channels and the same scale are one sum. Made where a scene
 * has such splats
 */
export class SplatLightPass {
  private readonly sums: Texture;
  private readonly target: RenderPassAttachments;
  /** per sum one: their windows are uniforms of a frame's draws */
  private readonly composites: SplatLightRenderable[] = [];

  /** Why it is not available, if it is not */
  static getUnsupportedReason(graphics: GraphicsContext): string | undefined {
    if (!graphics.isProgramSupported(SplatLightShaderCode)) return 'programs not supported';
    const { backend, depthTexture, floatBlend, halfFloatRenderTarget } = graphics.capabilities;
    if (backend === 'webgl') return 'WebGL1 (needs WebGL2 or WebGPU)';
    if (!depthTexture) return 'missing depthTexture';
    if (!floatBlend && !halfFloatRenderTarget) return 'missing floatBlend or halfFloatRenderTarget';
  }

  private static readonly warned = new WeakSet<GraphicsContext>();
  /** Whether a context draws it, warning once where not */
  static isSupported(graphics: GraphicsContext) {
    const reason = SplatLightPass.getUnsupportedReason(graphics);
    if (reason && !SplatLightPass.warned.has(graphics)) {
      SplatLightPass.warned.add(graphics);
      console.warn(`Gaussian splats that add light are not drawn: ${reason}`);
    }
    return !reason;
  }

  constructor(
    private readonly targets: PassTargets,
    private width: number,
    private height: number,
  ) {
    const { graphics } = targets;
    // a sum of thousands: in half floats what is under a two-thousandth of the sum so far is lost
    this.sums = graphics.capabilities.floatBlend
      ? targets.texture('image-float32', 'rgba', 'float', 'nearest')
      : targets.texture('image-float16', 'rgba', 'fp16', 'nearest');
    this.sums.define(width, height);
    this.target = createRenderPassAttachments(graphics.resources, [this.sums]);
  }

  getByteCount() {
    return this.sums.getByteCount();
  }

  setSize(width: number, height: number) {
    if (width === this.width && height === this.height) return;
    this.width = width;
    this.height = height;
    this.sums.define(width, height);
  }

  dispose() {
    for (const c of this.composites) c.dispose();
    this.composites.length = 0;
    this.target.destroy();
    this.sums.destroy();
  }

  /**
   * Adds the light of `scene`'s splats to `output` (the color of the scene so far, the size of this pass), where not
   * behind the opaque depth `depthTexture`
   */
  render(
    b: PassBuilder,
    renderer: Renderer,
    camera: ICamera,
    scene: Scene,
    depthTexture: Texture,
    output: RenderPassTarget,
    transparentBackground: boolean,
  ) {
    const linear = renderer.props.colorSpace === 'linear';
    const sums = b.drawing ? getSums(scene.primitives) : [undefined];
    for (let i = 0; i < sums.length; ++i) {
      const sum = sums[i];
      b.begin(this.target, { label: 'splat light', clear: { color: [0, 0, 0, 0] } });
      // one sum: the scene's own group
      const group =
        sums.length === 1 ? scene.primitives : { ...scene.primitives, renderables: sum!.renderables, table: undefined };
      b.renderer({ name: 'splatLight' }, group, () => renderer.renderSplatLight(group, camera, depthTexture));

      const composite = this.getComposite(i);
      if (sum) setLook(composite.values, sum.look, linear, transparentBackground);
      composite.update();
      b.begin(output, { label: 'splat light composite' });
      b.quad(composite, RenderState.Additive);
    }
  }

  private getComposite(i: number) {
    const composite = (this.composites[i] ??= createComposite(this.targets.graphics, this.sums));
    const { uTexSize } = composite.values;
    if (uTexSize.ref.value[0] !== this.width || uTexSize.ref.value[1] !== this.height) {
      ValueCell.update(uTexSize, Vec2.set(uTexSize.ref.value, this.width, this.height));
    }
    return composite;
  }
}

function createComposite(graphics: GraphicsContext, sums: Texture): SplatLightRenderable {
  const values: Values<typeof SplatLightSchema> = {
    ...QuadValues,
    tSplatLight: ValueCell.create(sums),
    uTexSize: ValueCell.create(Vec2()),
    uWindowFrom: ValueCell.create(Vec4()),
    uWindowScale: ValueCell.create(Vec4()),
    uChannelColor: ValueCell.create(Mat4()),
    uLinearColor: ValueCell.create<boolean>(false),
    uTransparentBackground: ValueCell.create<boolean>(false),
  };
  const renderItem = graphics.createComputeRenderItem('triangles', SplatLightShaderCode, SplatLightSchema, values);
  return createComputeRenderable(renderItem, values);
}

function isSplatLight(r: GraphicsRenderable) {
  const { dSplatLight } = r.values as unknown as Partial<GaussianSplatsValues>;
  return !!dSplatLight?.ref.value && r.state.visible && !r.state.disposed;
}

/** The visible splats that add light, by what is summed together */
function getSums(group: Scene.Group): Sum[] {
  const sums: Sum[] = [];
  for (const r of group.renderables) {
    if (!isSplatLight(r)) continue;
    const { splatLight, uSplatLightScale } = r.values as unknown as GaussianSplatsValues;
    const look = splatLight.ref.value as SplatLightLook;
    const scale = uSplatLightScale.ref.value;
    const sum = sums.find((s) => Vec4.equals(s.scale, scale) && areLooksEqual(s.look, look));
    if (sum) sum.renderables.push(r);
    else sums.push({ look, scale, renderables: [r] });
  }
  return sums;
}

function areLooksEqual(a: SplatLightLook, b: SplatLightLook) {
  if (a === b) return true;
  if (a.channels.length !== b.channels.length) return false;
  return a.channels.every((c, i) => {
    const d = b.channels[i];
    return c.color === d.color && c.window[0] === d.window[0] && c.window[1] === d.window[1];
  });
}

/** A window of no width (or upside down) is a step at its start */
const MinWindow = 1e-6;

function setLook(
  values: Values<typeof SplatLightSchema>,
  { channels }: SplatLightLook,
  linear: boolean,
  transparentBackground: boolean,
) {
  const from = values.uWindowFrom.ref.value;
  const scale = values.uWindowScale.ref.value;
  const color = values.uChannelColor.ref.value;
  for (let i = 0; i < MaxLightChannels; ++i) {
    const c = channels[i];
    from[i] = c ? c.window[0] : 0;
    // a channel without a look adds nothing
    scale[i] = c ? 1 / Math.max(c.window[1] - c.window[0], MinWindow) : 0;
    if (c) Color.toArrayNormalized(c.color, color, i * 4);
    else color.fill(0, i * 4, i * 4 + 4);
  }
  ValueCell.update(values.uWindowFrom, from);
  ValueCell.update(values.uWindowScale, scale);
  ValueCell.update(values.uChannelColor, color);
  ValueCell.updateIfChanged(values.uLinearColor, linear);
  ValueCell.updateIfChanged(values.uTransparentBackground, transparentBackground);
}
