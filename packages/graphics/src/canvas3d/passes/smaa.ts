/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { type EffectBuilder, updateBounds } from '../effects/effect.js';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { type ComputeRenderable, createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { TextureSpec, UniformSpec, DefineSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import type { GraphicsContext, RenderPassTarget } from '@molstar/graphics/gl/context';
import { RenderState } from '@molstar/graphics/gl/render-state';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import type { Texture } from '@molstar/graphics/gl/texture';
import { Vec2, Vec4 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { Viewport } from '../camera/util.js';
import { isTimingMode } from '@molstar/core/util/debug';
import type { PassTargets } from './pass-targets.js';
import { getLookupImage } from './smaa-lookup.js';
import { SmaaParams, type SmaaProps } from './params.js';
// its programs, per backend (`programs/*.glsl-programs.ts`, `*.wgsl-programs.ts`)
import './programs/smaa.glsl-programs.js';
import './programs/smaa.wgsl-programs.js';

export { SmaaParams, type SmaaProps };

export class SmaaPass {
  private readonly graphics: GraphicsContext;
  private readonly edgesTarget: RenderTarget;
  private readonly weightsTarget: RenderTarget;

  /** the lookup images while they load, no frame's work yet (`requestLookups`) */
  private loading: Promise<void> | undefined;

  private readonly edgesRenderable: EdgesRenderable;
  private readonly weightsRenderable: WeightsRenderable;
  private readonly blendRenderable: BlendRenderable;

  constructor(targets: PassTargets, input: Texture) {
    const graphics = (this.graphics = targets.graphics);
    const width = input.getWidth();
    const height = input.getHeight();

    this.edgesTarget = targets.createRenderTarget(width, height, 'none', 'uint8', 'linear');
    this.weightsTarget = targets.createRenderTarget(width, height, 'none', 'uint8', 'linear');

    this.edgesRenderable = getEdgesRenderable(graphics, input);
    this.weightsRenderable = getWeightsRenderable(graphics, this.edgesTarget.texture);
    this.blendRenderable = getBlendRenderable(graphics, input, this.weightsTarget.texture);
    const { tArea, tSearch } = this.weightsRenderable.values;
    this.loading = Promise.all([loadLookup(tArea, 'area'), loadLookup(tSearch, 'search')]).then(() => {
      this.loading = undefined;
    });
    // (reported once it is a frame's work)
    this.loading.catch(() => {});
    this.requestLookups();
  }

  /**
   * The lookup images pending work once a frame needs them: a pass made to compile its programs while at rest
   * (`collectCompiles`) loads them for none, and as they settled a frame would be drawn, an accumulated image started over
   */
  private requestLookups() {
    const { resources } = this.graphics;
    if (!this.loading || this.isRequested || resources.isCollecting) return;
    this.isRequested = true;
    void resources.pending.track(this.loading, 'SMAA lookup textures');
  }
  private isRequested = false;

  getByteCount() {
    return this.edgesTarget.getByteCount() + this.weightsTarget.getByteCount();
  }

  private updateState(viewport: Viewport) {
    const { x, y, width, height } = viewport;
    this.graphics.setRenderState(RenderState.Default);
    this.graphics.setViewport(x, y, width, height);
    this.graphics.setScissor(x, y, width, height);
    this.graphics.clear({ color: [0, 0, 0, 1] });

    ValueCell.update(
      this.edgesRenderable.values.uViewport,
      Viewport.toVec4(this.edgesRenderable.values.uViewport.ref.value, viewport),
    );
    ValueCell.update(
      this.weightsRenderable.values.uViewport,
      Viewport.toVec4(this.weightsRenderable.values.uViewport.ref.value, viewport),
    );
    ValueCell.update(
      this.blendRenderable.values.uViewport,
      Viewport.toVec4(this.blendRenderable.values.uViewport.ref.value, viewport),
    );
    // the three read textures of the input's size
    const w = this.edgesTarget.getWidth();
    const h = this.edgesTarget.getHeight();
    updateBounds(this.edgesRenderable.values.uBounds, viewport, w, h);
    updateBounds(this.weightsRenderable.values.uBounds, viewport, w, h);
    updateBounds(this.blendRenderable.values.uBounds, viewport, w, h);
  }

  setSize(width: number, height: number) {
    const w = this.edgesTarget.getWidth();
    const h = this.edgesTarget.getHeight();

    if (width !== w || height !== h) {
      this.edgesTarget.setSize(width, height);
      this.weightsTarget.setSize(width, height);

      ValueCell.update(
        this.edgesRenderable.values.uTexSizeInv,
        Vec2.set(this.edgesRenderable.values.uTexSizeInv.ref.value, 1 / width, 1 / height),
      );
      ValueCell.update(
        this.weightsRenderable.values.uTexSizeInv,
        Vec2.set(this.weightsRenderable.values.uTexSizeInv.ref.value, 1 / width, 1 / height),
      );
      ValueCell.update(
        this.blendRenderable.values.uTexSizeInv,
        Vec2.set(this.blendRenderable.values.uTexSizeInv.ref.value, 1 / width, 1 / height),
      );
    }
  }

  update(input: Texture, props: SmaaProps) {
    let edgesNeedsUpdate = false;
    if (this.edgesRenderable.values.tColor.ref.value !== input) {
      ValueCell.update(this.edgesRenderable.values.tColor, input);
      edgesNeedsUpdate = true;
    }
    if (this.edgesRenderable.values.dEdgeThreshold.ref.value !== props.edgeThreshold) {
      ValueCell.update(this.edgesRenderable.values.dEdgeThreshold, props.edgeThreshold);
      edgesNeedsUpdate = true;
    }
    if (edgesNeedsUpdate) this.edgesRenderable.update();

    if (this.weightsRenderable.values.dMaxSearchSteps.ref.value !== props.maxSearchSteps) {
      ValueCell.update(this.weightsRenderable.values.dMaxSearchSteps, props.maxSearchSteps);
      this.weightsRenderable.update();
    }

    if (this.blendRenderable.values.tColor.ref.value !== input) {
      ValueCell.update(this.blendRenderable.values.tColor, input);
      this.blendRenderable.update();
    }
  }

  render(b: EffectBuilder, viewport: Viewport, target: RenderPassTarget) {
    const timing = isTimingMode && b.drawing;
    if (timing) this.graphics.timer.group('SmaaPass.render');
    this.requestLookups();
    b.begin(this.edgesTarget, 'smaa edges');
    if (b.drawing) this.updateState(viewport);
    b.quad(this.edgesRenderable, RenderState.Default);

    b.begin(this.weightsTarget, 'smaa weights');
    if (b.drawing) this.updateState(viewport);
    b.quad(this.weightsRenderable, RenderState.Default);

    b.begin(target, 'smaa blend');
    if (b.drawing) this.updateState(viewport);
    b.quad(this.blendRenderable, RenderState.Default);
    if (timing) this.graphics.timer.groupEnd('SmaaPass.render');
  }

  dispose() {
    this.edgesRenderable.dispose();
    // the lookup images' textures are the pass's own (`getWeightsRenderable`), not the targets'
    const { tArea, tSearch } = this.weightsRenderable.values;
    this.weightsRenderable.dispose();
    tArea.ref.value.destroy();
    tSearch.ref.value.destroy();
    this.blendRenderable.dispose();
  }
}

//

export const EdgesSchema = {
  ...QuadSchema,
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  uTexSizeInv: UniformSpec('v2'),
  uViewport: { ...UniformSpec('v4'), windowRect: 'pixels' as const },
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },

  dEdgeThreshold: DefineSpec('number'),
};
export const EdgesShaderCode = ShaderCode('smaa-edges');
type EdgesRenderable = ComputeRenderable<Values<typeof EdgesSchema>>;

function getEdgesRenderable(ctx: GraphicsContext, colorTexture: Texture): EdgesRenderable {
  const width = colorTexture.getWidth();
  const height = colorTexture.getHeight();

  const values: Values<typeof EdgesSchema> = {
    ...QuadValues,
    tColor: ValueCell.create(colorTexture),
    uTexSizeInv: ValueCell.create(Vec2.create(1 / width, 1 / height)),
    uViewport: ValueCell.create(Vec4()),
    uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),

    dEdgeThreshold: ValueCell.create(0.1),
  };

  const schema = { ...EdgesSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', EdgesShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}

//

export const WeightsSchema = {
  ...QuadSchema,
  tEdges: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  tArea: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  tSearch: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uTexSizeInv: UniformSpec('v2'),
  uViewport: { ...UniformSpec('v4'), windowRect: 'pixels' as const },
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },

  dMaxSearchSteps: DefineSpec('number'),
};
export const WeightsShaderCode = ShaderCode('smaa-weights');
type WeightsRenderable = ComputeRenderable<Values<typeof WeightsSchema>>;

function getWeightsRenderable(ctx: GraphicsContext, edgesTexture: Texture): WeightsRenderable {
  const width = edgesTexture.getWidth();
  const height = edgesTexture.getHeight();

  const areaTexture = ctx.resources.texture('image-uint8', 'rgba', 'ubyte', 'linear');
  const searchTexture = ctx.resources.texture('image-uint8', 'rgba', 'ubyte', 'nearest');

  const values: Values<typeof WeightsSchema> = {
    ...QuadValues,
    tEdges: ValueCell.create(edgesTexture),
    tArea: ValueCell.create(areaTexture),
    tSearch: ValueCell.create(searchTexture),
    uTexSizeInv: ValueCell.create(Vec2.create(1 / width, 1 / height)),
    uViewport: ValueCell.create(Vec4()),
    uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),

    dMaxSearchSteps: ValueCell.create(16),
  };

  const schema = { ...WeightsSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', WeightsShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}

//

export const BlendSchema = {
  ...QuadSchema,
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  tWeights: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  uTexSizeInv: UniformSpec('v2'),
  uViewport: { ...UniformSpec('v4'), windowRect: 'pixels' as const },
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
};
export const BlendShaderCode = ShaderCode('smaa-blend');
type BlendRenderable = ComputeRenderable<Values<typeof BlendSchema>>;

function getBlendRenderable(ctx: GraphicsContext, colorTexture: Texture, weightsTexture: Texture): BlendRenderable {
  const width = colorTexture.getWidth();
  const height = colorTexture.getHeight();

  const values: Values<typeof BlendSchema> = {
    ...QuadValues,
    tColor: ValueCell.create(colorTexture),
    tWeights: ValueCell.create(weightsTexture),
    uTexSizeInv: ValueCell.create(Vec2.create(1 / width, 1 / height)),
    uViewport: ValueCell.create(Vec4()),
    uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
  };

  const schema = { ...BlendSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', BlendShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}

/** Loads the lookup image `name` into the texture of `cell`, then updates it */
async function loadLookup(cell: ValueCell<Texture>, name: 'area' | 'search') {
  const image = await getLookupImage(name);
  cell.ref.value.load(image);
  ValueCell.update(cell, cell.ref.value);
}
