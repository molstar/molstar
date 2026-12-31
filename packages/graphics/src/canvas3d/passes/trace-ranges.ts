/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import { ValueCell } from '@molstar/core/util';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { type ComputeRenderable, createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { DefineSpec, TextureSpec, UniformSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { RenderState } from '@molstar/graphics/gl/render-state';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import type { Texture } from '@molstar/graphics/gl/texture';
import type { ICamera } from '../camera.js';
import type { TracingProps } from './params.js';
import type { PassBuilder } from './pass-builder.js';
import type { PassTargets } from './pass-targets.js';

/** The last level of `TraceRanges` */
export const MaxRangeLevel = 10;

/** The surfaces seen: their depth, that of the farthest back faces (packed), their color with their density in alpha */
export interface TraceSurfaces {
  readonly depth: Texture;
  /** the depth is packed RGBA, else in red */
  readonly packedDepth: boolean;
  readonly thickness: Texture;
  readonly color: Texture;
}

/** One draw of `TraceRanges.plan`: cells of a level from `source`, in texels of the textures */
interface RangeDraw {
  /** 0: a copy of the cells of `source` */
  readonly level: number;
  /** into the even levels' own texture, from the other, or the other way round */
  readonly toEven: boolean;
  readonly origin: Vec2;
  readonly width: number;
  readonly height: number;
  /** the cells of the level before (the surfaces for the first): where they start, how many across and down */
  readonly source: Vec4;
}

/**
 * Where on screen a ray of illumination may hit something (`effects.md §4`): cells of the surfaces seen, with the view z
 * of the nearest front in red and of the farthest back in green, each surface as thick as the trace takes it to be. A
 * cell of level `l`, from 1, is `2^l` texels a side. The first level has in blue and alpha the front and the back of one
 * of its cell's texels, as they are: what a ray reads where it looks for a hit.
 *
 * The levels are in one texture, no wider than the depth, which may be as wide as a device allows: the first at its
 * origin, the others beside it, below each other, each where the depth's size tells (`getOrigin`; the trace's shaders
 * work it out too). A level is drawn from the one before, which must not be in the texture drawn into: the even ones are
 * drawn into a texture of their own and copied from there.
 */
export class TraceRanges {
  private readonly target: RenderTarget;
  private readonly evenTarget: RenderTarget;
  private readonly renderable: TraceRangesRenderable;
  private draws: RangeDraw[] = [];

  get texture() {
    return this.target.texture;
  }

  constructor(
    private readonly graphics: GraphicsContext,
    targets: PassTargets,
    surfaces: TraceSurfaces,
  ) {
    this.target = targets.createRenderTarget(1, 1, 'none', 'float32', 'nearest');
    this.evenTarget = targets.createRenderTarget(1, 1, 'none', 'float32', 'nearest');
    this.renderable = getTraceRangesRenderable(graphics, surfaces, this.evenTarget.texture);
  }

  /** Where the cells of `level` start for a depth of `width` × `height` texels, past those before it, each rounded up */
  static getOrigin(width: number, height: number, level: number) {
    if (level === 1) return Vec2.create(0, 0);
    return Vec2.create((width + 1) >> 1, (height >> 1) - (height >> (level - 1)) + level - 2);
  }

  /** The size of the texture for a depth of `width` × `height` texels */
  static getSize(width: number, height: number) {
    return Vec2.create(((width + 1) >> 1) + ((width + 3) >> 2), (height >> 1) + MaxRangeLevel - 1);
  }

  /** For a depth of `width` × `height` texels */
  setSize(width: number, height: number) {
    const { uTexSize } = this.renderable.values;
    if (this.draws.length > 0 && width === uTexSize.ref.value[0] && height === uTexSize.ref.value[1]) return;
    ValueCell.update(uTexSize, Vec2.set(uTexSize.ref.value, width, height));

    // (no stretch of a ray is longer than the depth is wide or high: levels of larger cells are not read)
    const count = Math.min(MaxRangeLevel, Math.max(1, Math.ceil(Math.log2(Math.max(width, height)))));
    this.draws = [];
    let source = Vec4.create(0, 0, width, height);
    let evenX = 0;
    for (let level = 1; level <= count; ++level) {
      const w = Math.ceil(width / 2 ** level);
      const h = Math.ceil(height / 2 ** level);
      const origin = TraceRanges.getOrigin(width, height, level);
      if (level % 2 === 0) {
        this.draws.push({ level, toEven: true, origin: Vec2.create(evenX, 0), width: w, height: h, source });
        source = Vec4.create(evenX, 0, w, h);
        this.draws.push({ level: 0, toEven: false, origin, width: w, height: h, source });
        evenX += w;
      } else {
        this.draws.push({ level, toEven: false, origin, width: w, height: h, source });
        source = Vec4.create(origin[0], origin[1], w, h);
      }
    }
    const size = TraceRanges.getSize(width, height);
    this.target.setSize(size[0], size[1]);
    this.evenTarget.setSize(Math.max(1, evenX), Math.ceil(height / 4));
  }

  /**
   * Plans the levels of `surfaces` as `camera` sees them within `bounds` (a `bounds` window rect of the depth);
   * `frontThickness`: `TraceSchema`'s
   */
  plan(
    b: PassBuilder,
    surfaces: TraceSurfaces,
    camera: ICamera,
    bounds: Vec4,
    props: TracingProps,
    frontThickness: number,
  ) {
    const { graphics, renderable, target, evenTarget } = this;
    const { values } = renderable;
    ValueCell.updateIfChanged(values.tDepth, surfaces.depth);
    ValueCell.updateIfChanged(values.tThickness, surfaces.thickness);
    ValueCell.updateIfChanged(values.tColor, surfaces.color);
    ValueCell.updateIfChanged(values.dPackedDepth, surfaces.packedDepth);
    ValueCell.updateIfChanged(values.dOrthographic, camera.state.mode === 'orthographic' ? 1 : 0);
    ValueCell.updateIfChanged(values.uNear, camera.near);
    ValueCell.updateIfChanged(values.uFar, camera.far);
    ValueCell.updateIfChanged(values.dThicknessMode, props.thicknessMode);
    ValueCell.updateIfChanged(values.uMinThickness, props.minThickness);
    ValueCell.updateIfChanged(values.uThicknessFactor, props.thicknessFactor);
    ValueCell.updateIfChanged(values.uThickness, props.thickness);
    ValueCell.updateIfChanged(values.uFrontThickness, frontThickness);
    ValueCell.update(values.uBounds, Vec4.copy(values.uBounds.ref.value, bounds));

    for (const { level, toEven, origin, width, height, source } of this.draws) {
      const from = toEven ? target : evenTarget;
      ValueCell.updateIfChanged(values.tSource, from.texture);
      ValueCell.update(values.uSourceSize, Vec2.set(values.uSourceSize.ref.value, from.getWidth(), from.getHeight()));
      ValueCell.updateIfChanged(values.uLevel, level);
      ValueCell.update(values.uOrigin, Vec2.copy(values.uOrigin.ref.value, origin));
      ValueCell.update(values.uSource, Vec4.copy(values.uSource.ref.value, source));
      renderable.update();
      const into = toEven ? evenTarget : target;
      b.begin(into, { label: 'trace ranges' });
      if (b.drawing) {
        // the rows from the texels' first: the top on WebGPU, the bottom on WebGL
        const fromTop = graphics.capabilities.backend === 'webgpu';
        const y = fromTop ? origin[1] : into.getHeight() - height - origin[1];
        graphics.setViewport(origin[0], y, width, height);
        graphics.setScissor(origin[0], y, width, height);
      }
      b.quad(renderable, RenderState.Default);
    }
  }

  getByteCount() {
    return this.target.getByteCount() + this.evenTarget.getByteCount();
  }

  destroy() {
    this.renderable.dispose();
    this.target.destroy();
    this.evenTarget.destroy();
  }
}

//

export const TraceRangesSchema = {
  ...QuadSchema,
  tDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tThickness: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  /** the level before, in the texture not drawn into */
  tSource: TextureSpec('texture', 'rgba', 'float', 'nearest'),
  /** of `tSource`, for WebGL (WebGPU reads texels) */
  uSourceSize: UniformSpec('v2'),
  dPackedDepth: DefineSpec('boolean'),
  /** of the depth */
  uTexSize: UniformSpec('v2'),
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },

  dOrthographic: DefineSpec('number'),
  uNear: UniformSpec('f'),
  uFar: UniformSpec('f'),

  dThicknessMode: DefineSpec('string', ['auto', 'fixed']),
  uMinThickness: UniformSpec('f'),
  uThicknessFactor: UniformSpec('f'),
  uThickness: UniformSpec('f'),
  uFrontThickness: UniformSpec('f'),

  /** the level drawn, 0 for a copy of the level before */
  uLevel: UniformSpec('i'),
  /** where its cells start */
  uOrigin: UniformSpec('v2'),
  /** where the cells of the level before start, and how many it has across and down */
  uSource: UniformSpec('v4'),
};
export const TraceRangesShaderCode = ShaderCode('trace-ranges');
type TraceRangesRenderable = ComputeRenderable<Values<typeof TraceRangesSchema>>;

function getTraceRangesRenderable(
  ctx: GraphicsContext,
  surfaces: TraceSurfaces,
  source: Texture,
): TraceRangesRenderable {
  const values: Values<typeof TraceRangesSchema> = {
    ...QuadValues,
    tDepth: ValueCell.create(surfaces.depth),
    tThickness: ValueCell.create(surfaces.thickness),
    tColor: ValueCell.create(surfaces.color),
    tSource: ValueCell.create(source),
    uSourceSize: ValueCell.create(Vec2.create(1, 1)),
    dPackedDepth: ValueCell.create(surfaces.packedDepth),
    uTexSize: ValueCell.create(Vec2()),
    uBounds: ValueCell.create(Vec4()),

    dOrthographic: ValueCell.create(0),
    uNear: ValueCell.create(1),
    uFar: ValueCell.create(10000),

    dThicknessMode: ValueCell.create('auto'),
    uMinThickness: ValueCell.create(0.5),
    uThicknessFactor: ValueCell.create(1),
    uThickness: ValueCell.create(4),
    uFrontThickness: ValueCell.create(0),

    uLevel: ValueCell.create(1),
    uOrigin: ValueCell.create(Vec2()),
    uSource: ValueCell.create(Vec4()),
  };

  const schema = { ...TraceRangesSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', TraceRangesShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}
