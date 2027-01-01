/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import type { PassBuilder } from './pass-builder.js';
import type { FrameOccluder } from './frame-occluder.js';
import { createOccluderGridValues, OccluderGridSchema } from '@molstar/graphics/gl/compute/occluder-grid';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import {
  DefineSpec,
  MaxLightCount,
  TextureSpec,
  UniformSpec,
  type Values,
} from '@molstar/graphics/gl/renderable/schema';
import type { Texture } from '@molstar/graphics/gl/texture';
import type { GraphicsContext, PipelineRequest, RenderTargetType } from '@molstar/graphics/gl/context';
import { RenderState } from '@molstar/graphics/gl/render-state';
import { ValueCell } from '@molstar/core/util';
import { isTimingMode } from '@molstar/core/util/debug';
import type { Renderer } from '@molstar/graphics/gl/renderer';
import type { Camera, ICamera } from '../camera.js';
import { getTargetProjection } from '../camera/util.js';
import type { Scene } from '@molstar/graphics/gl/scene';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import { type ComputeRenderable, createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import type { DrawPass } from './draw.js';
import { setFrameBounds } from './frame-context.js';
import type { RenderContext } from '../util.js';
import { createRenderPassAttachments, type RenderPassAttachments } from '@molstar/graphics/gl/render-pass-attachments';
import type { ViewHistoryEntry } from '../view-history.js';
import type { PassTargets } from './pass-targets.js';
import { TracingParams, type TracingProps } from './params.js';
import { TraceQuality, type TraceWork } from './trace-quality.js';
import { TraceRanges, type TraceSurfaces } from './trace-ranges.js';
// the programs of tracing, its denoiser and the illumination pass's compose, per backend (`programs/*.glsl-programs.ts`,
// `*.wgsl-programs.ts`): imported with the pass that makes the first of them, not only with the illumination pass
import './programs/illumination.glsl-programs.js';
import './programs/illumination.wgsl-programs.js';

export { TracingParams, type TracingProps };

/**
 * From a pixel's ray to its next in the sequence that spreads their first directions evenly, however many they are (R2,
 * https://extremelearning.com.au/unreasonable-effectiveness-of-quasirandom-sequences/), which the shaders go on with
 * within a frame (`spreadUnitVector`). Its place at the frame's first ray is worked out here: a view can take millions
 * of rays, too many to count in a shader's floats
 */
const RayStep = Vec2.create(0.7548776662466927, 0.5698402909980532);

/**
 * What tracing keeps of a view across frames (`ViewHistory`, through `IlluminationPass`): the running average of the
 * traces and the quality adapted to their times
 */
export class TracingHistory implements ViewHistoryEntry {
  /**
   * the running average of the light on each pixel's surface, without its color (`effects.md §4`): in alpha the share
   * that leaves the scene, in rgb what other surfaces reflect and emit onto it; 0 at the background
   */
  readonly accumulateTarget: RenderTarget;
  /** the rays a pixel in the average so far */
  rays = 0;
  /** whether that is filled in from one pixel in four (`TracingPass.isQuarter`): the next iteration replaces it */
  isFilled = false;
  /** the rays a pixel since the first iteration, over all the averages */
  allRays = 0;
  /**
   * what tells of the space hidden in its input: the grid loaded as that was drawn, for the iterations after it too;
   * none: how far back everything reaches (`TracingPass.renderThickness`)
   */
  occluder?: FrameOccluder;
  /** whether it is traced by the program that reads a grid's cells (`TracingPass.isGridAwaited`: not yet) */
  readsGrid = false;
  /** how much its frames trace, adapted to the times of its iterations */
  readonly quality = new TraceQuality();
  /** the pass's generation that is of (`TracingPass.resetQuality`) */
  qualityGeneration = 0;

  constructor(targets: PassTargets, width: number, height: number) {
    this.accumulateTarget = targets.createRenderTarget(width, height, 'none', 'float32');
  }

  setSize(width: number, height: number) {
    if (width === this.accumulateTarget.getWidth() && height === this.accumulateTarget.getHeight()) return;
    this.accumulateTarget.setSize(width, height);
    this.quality.reset();
  }

  getByteCount() {
    return this.accumulateTarget.getByteCount();
  }

  dispose() {
    this.accumulateTarget.destroy();
  }
}

export class TracingPass {
  /** the tracing input: shaded, normal and color, with the draw pass's opaque depth */
  private readonly inputTarget: RenderPassAttachments;
  /** the thickness, with the transparency passes' depth-stencil */
  private readonly thicknessPass: RenderPassAttachments;

  readonly colorTextureOpaque: Texture;
  readonly normalTextureOpaque: Texture;
  readonly shadedTextureOpaque: Texture;

  private readonly thicknessTarget: RenderTarget;
  /** the farthest back faces' depth, packed (`thicknessMode` `auto`) */
  get thicknessTexture() {
    return this.thicknessTarget.texture;
  }
  readonly composeTarget: RenderTarget;
  /** the light of the first pixel of each 2 x 2, where a frame traces no more (`isQuarter`); sized where first drawn */
  readonly quarterTarget: RenderTarget;
  /** the view traced (`use`) */
  private h!: TracingHistory;
  /** the running average of the view traced */
  get accumulateTarget() {
    return this.h.accumulateTarget;
  }
  /** whether the last frame traced one pixel in four: `quarterTarget` is to be filled into `accumulateTarget` */
  get isQuarter() {
    return this.h.isFilled;
  }
  /** the rays a pixel in that average */
  get rays() {
    return this.h.rays;
  }
  /** bumped by `resetQuality`: each view's adapted quality starts over */
  private qualityGeneration = 0;

  /** where a ray may hit something, of the tracing input and of an image's context (`FrameContext.trace`) */
  private readonly ranges: TraceRanges;
  private contextRanges: TraceRanges | undefined;
  /** the view whose `ranges` were made last: at its borders the cells are its own, not those of a view beside it */
  private rangesOf: TracingHistory | undefined;

  private readonly traceRenderable: TraceRenderable;
  /** whether the input's colour textures are of their own type (8-bit), not float as the normals' (WebGL1) */
  private readonly mixedAttachmentFormats: boolean;

  /**
   * The types of the input's color (`colorTextureOpaque`, at most 1) and shading (`shadedTextureOpaque`, above 1 by what
   * a surface emits), where of their own type; float where the attachments share a format
   */
  setInputType(b: PassBuilder, color: RenderTargetType, shaded: RenderTargetType) {
    if (!this.mixedAttachmentFormats) return;
    b.setType(this.colorTextureOpaque, color);
    b.setType(this.shadedTextureOpaque, shaded);
  }

  constructor(
    private readonly graphics: GraphicsContext,
    private readonly drawPass: DrawPass,
  ) {
    const {
      capabilities: { mixedAttachmentFormats },
    } = graphics;
    const { targets } = drawPass;

    const { depthTextureOpaque } = drawPass;
    const width = depthTextureOpaque.getWidth();
    const height = depthTextureOpaque.getHeight();

    if (mixedAttachmentFormats) {
      this.shadedTextureOpaque = targets.texture('image-uint8', 'rgba', 'ubyte', 'nearest');
      this.shadedTextureOpaque.define(width, height);

      // octahedral-encoded normals with the emissive strength, `packNormalToRGBA`
      this.normalTextureOpaque = targets.texture('image-uint8', 'rgba', 'ubyte', 'nearest');
      this.normalTextureOpaque.define(width, height);

      this.colorTextureOpaque = targets.texture('image-uint8', 'rgba', 'ubyte', 'nearest');
      this.colorTextureOpaque.define(width, height);
    } else {
      // webgl1 requires consistent bit plane counts

      this.shadedTextureOpaque = targets.texture('image-float32', 'rgba', 'float', 'nearest');
      this.shadedTextureOpaque.define(width, height);

      this.normalTextureOpaque = targets.texture('image-float32', 'rgba', 'float', 'nearest');
      this.normalTextureOpaque.define(width, height);

      this.colorTextureOpaque = targets.texture('image-float32', 'rgba', 'float', 'nearest');
      this.colorTextureOpaque.define(width, height);
    }

    this.inputTarget = createRenderPassAttachments(
      graphics.resources,
      [this.shadedTextureOpaque, this.normalTextureOpaque, this.colorTextureOpaque],
      drawPass.depthTextureOpaque,
    );

    // the farthest back faces, drawn with the transparency passes' depth-stencil buffer (depth cleared by the pass,
    // stencil per solid interior cap, not read after): the trace reads the packed depth only
    this.thicknessTarget = targets.createRenderTarget(width, height, 'none', 'uint8', 'nearest');
    this.thicknessPass = createRenderPassAttachments(
      graphics.resources,
      [this.thicknessTarget.texture],
      drawPass.depthTargetTransparent.depthRenderbuffer!,
    );
    this.composeTarget = targets.createRenderTarget(width, height, 'none', 'uint8', 'linear');
    this.quarterTarget = targets.createRenderTarget(1, 1, 'none', 'float32');
    this.mixedAttachmentFormats = mixedAttachmentFormats;

    this.ranges = new TraceRanges(graphics, targets, this.surfaces);
    this.ranges.setSize(width, height);

    // bound where the trace has no context (a binding is needed though the shader reads none)
    this.contextDepthPlaceholder = graphics.capabilities.floatRenderTarget
      ? targets.createRenderTarget(1, 1, 'none', 'float32', 'nearest', 'r')
      : targets.createRenderTarget(1, 1, 'none', 'uint8', 'nearest', 'rgba');
    this.contextPlaceholder = targets.createRenderTarget(1, 1, 'none', 'uint8', 'nearest', 'rgba');

    this.traceRenderable = getTraceRenderable(
      graphics,
      this.colorTextureOpaque,
      this.normalTextureOpaque,
      this.shadedTextureOpaque,
      this.thicknessTarget.texture,
      this.drawPass.depthTextureOpaque,
      this.ranges.texture,
      this.contextDepthPlaceholder.texture,
      this.contextPlaceholder.texture,
    );
  }

  private get surfaces(): TraceSurfaces {
    return {
      depth: this.drawPass.depthTextureOpaque,
      packedDepth: false,
      thickness: this.thicknessTarget.texture,
      color: this.colorTextureOpaque,
    };
  }

  private readonly contextDepthPlaceholder: RenderTarget;
  private readonly contextPlaceholder: RenderTarget;

  /**
   * An image with its frame's context (`FrameContext.trace`): a ray past the tile reads its tracing input, within the
   * frame and its guard band; returns whether a define changed
   */
  private setContext(camera: Camera, w: number, h: number) {
    const { values } = this.traceRenderable;
    const crop = camera.crop;
    const frameContext = this.drawPass.frameContext;
    const trace = crop?.enabled ? frameContext?.trace : undefined;
    const context = trace && frameContext?.rendered ? frameContext : undefined;
    let changed = false;
    if (values.dFrameContext.ref.value !== !!context) {
      ValueCell.update(values.dFrameContext, !!context);
      changed = true;
    }
    const depth = context ? context.depth : this.contextDepthPlaceholder.texture;
    const placeholder = this.contextPlaceholder.texture;
    const textures = [
      [values.tContextDepth, depth],
      [values.tContextThickness, context ? trace!.thickness : placeholder],
      [values.tContextColor, context ? trace!.color : placeholder],
      [values.tContextNormal, context ? trace!.normal : placeholder],
      [values.tContextRanges, context ? this.getContextRanges().texture : placeholder],
    ] as const;
    for (const [cell, texture] of textures) {
      if (cell.ref.value === texture) continue;
      ValueCell.update(cell, texture);
      changed = true;
    }
    if (!context || !crop?.enabled) return changed;
    if (values.dPackedContextDepth.ref.value !== context.packedLevels) {
      ValueCell.update(values.dPackedContextDepth, context.packedLevels);
      changed = true;
    }
    ValueCell.update(values.uContextUv, Vec4.set(values.uContextUv.ref.value, ...context.uv));
    ValueCell.update(values.uContextSize, Vec2.set(values.uContextSize.ref.value, context.width, context.height));
    ValueCell.update(values.uFrameBounds, setFrameBounds(values.uFrameBounds.ref.value, crop, w, h));
    const guard = Math.max(context.guard, crop.band ?? 0);
    ValueCell.update(values.uReadBounds, setFrameBounds(values.uReadBounds.ref.value, crop, w, h, guard));
    return changed;
  }

  /**
   * The rays dimmed by the grid that was there as the view's input was drawn, set for each render: the views of a
   * context share the renderable, each has a grid of its own; returns whether a texture changed
   */
  private setOccluder(camera: Camera, props: TracingProps) {
    const { values } = this.traceRenderable;
    const { occluder } = this.h;
    ValueCell.updateIfChanged(values.uFrontThickness, occluder ? props.frontThickness / SolidDensity : 0);
    // (no texture kept that its owner may destroy)
    const grid = occluder ? occluder.values.tGrid.ref.value : this.contextDepthPlaceholder.texture;
    const changed = values.tGrid.ref.value !== grid;
    if (changed) ValueCell.update(values.tGrid, grid);
    if (!occluder) return changed;
    for (const name of OccluderGridUniforms) {
      ValueCell.update(values[name] as ValueCell<unknown>, occluder.values[name].ref.value);
    }
    ValueCell.update(values.uGridTransform, Mat4.invert(values.uGridTransform.ref.value, camera.view));
    return changed;
  }

  /**
   * Whether the program that reads a grid's cells was drawn with: kept from then on. Without a grid its uniforms leave it
   * out (`uFrontThickness`), so no frame waits for another program as grids come and go
   */
  private isGridDrawn = false;

  /** Selects the program that reads a grid's cells, or the one without; returns whether it changed */
  private setDensityGrid(readsGrid: boolean) {
    return setDefine(this.traceRenderable.values.dDensityGrid, readsGrid);
  }

  /**
   * Whether a view that may have a grid is drawn as if it had none, its input too, the defines set (`setDefines`): a
   * grid that comes to a traced view finds its program compiling, for a second, which the program without traces, where
   * that is compiled. The view is traced anew once the other is there (`PendingWork.settled`)
   */
  private isGridAwaited() {
    if (this.isGridDrawn) return false;
    const { resources } = this.graphics;
    const request: PipelineRequest = {
      item: this.traceRenderable.renderItem,
      variant: 'compute',
      state: RenderState.Constant,
      target: this.graphics.describeTarget(this.accumulateTarget),
    };
    const isReady = (readsGrid: boolean) => {
      if (this.setDensityGrid(readsGrid)) this.traceRenderable.update();
      return resources.arePipelinesReady([request]);
    };
    this.traceRenderable.update();
    if (isReady(true)) {
      this.isGridDrawn = true;
      return false;
    }
    void resources.preparePipelines([request]);
    return isReady(false);
  }

  /** What selects the trace's program, but for a grid (`setDensityGrid`); returns whether it changed */
  private setDefines(camera: Camera, renderer: Renderer, props: TracingProps) {
    const { values } = this.traceRenderable;
    let changed = setDefine(values.dOrthographic, camera.state.mode === 'orthographic' ? 1 : 0);
    changed = setDefine(values.dLightCount, renderer.light.count) || changed;
    // (what its normal gets of the room; not what a bounce mirrors)
    changed = setDefine(values.dEnvironment, renderer.environment ? 'diffuse' : 'off') || changed;
    changed = setDefine(values.dBounces, props.bounces) || changed;
    changed = setDefine(values.dThicknessMode, props.thicknessMode) || changed;
    changed = setDefine(values.dShadowEnable, props.shadowEnable) || changed;
    return changed;
  }

  private getContextRanges() {
    this.contextRanges ??= new TraceRanges(this.graphics, this.drawPass.targets, this.surfaces);
    return this.contextRanges;
  }

  /** Plans the `ranges` of the view, and those of the image's context where its rays leave the tile */
  private planRanges(b: PassBuilder, camera: Camera, props: TracingProps) {
    const { values } = this.traceRenderable;
    const frontThickness = values.uFrontThickness.ref.value;
    this.ranges.plan(b, this.surfaces, camera, values.uBounds.ref.value, props, frontThickness);
    const context = this.drawPass.frameContext;
    if (!values.dFrameContext.ref.value || !context?.trace) return;
    const { depth, packedLevels: packedDepth, trace } = context;
    const ranges = this.getContextRanges();
    ranges.setSize(context.width, context.height);
    ranges.plan(b, { depth, packedDepth, ...trace }, camera, WholeTarget, props, frontThickness);
  }

  getByteCount() {
    return (
      this.ranges.getByteCount() +
      (this.contextRanges?.getByteCount() ?? 0) +
      this.thicknessTarget.getByteCount() +
      this.composeTarget.getByteCount() +
      this.quarterTarget.getByteCount() +
      this.colorTextureOpaque.getByteCount() +
      this.normalTextureOpaque.getByteCount() +
      this.shadedTextureOpaque.getByteCount() +
      this.contextDepthPlaceholder.getByteCount() +
      this.contextPlaceholder.getByteCount()
    );
  }

  /**
   * The thickness: the farthest back faces of everything in view, also of what the front hides whole, so never culled by
   * the front's occlusion (its pyramid or lists; the CPU's test is off in illumination). The merged objects culled on the
   * GPU are culled for it from behind, in two phases, where `occlusion` is there: what lies wholly before the farthest
   * backs leaves it as it is
   */
  private renderThickness(
    b: PassBuilder,
    renderer: Renderer,
    camera: ICamera,
    scene: Scene,
    occlusion: RenderContext['backOcclusion'],
  ) {
    const { stats } = this.graphics;
    const { skippedDraws } = stats;
    if (b.drawing) {
      renderer.prepareCullView(scene.primitives, true, !!occlusion, occlusion?.pyramid);
      renderer.prepareSphereRaster(scene.primitives, camera, 'back');
    }
    b.begin(this.thicknessPass, {
      label: 'thickness',
      // the farthest back faces (`renderDepthOpaqueBack`), depth reversed: cleared to the near plane (packed as ones)
      clear: { color: [1, 1, 1, 1], depth: 1 },
    });
    b.renderer({ name: 'depthOpaqueBack' }, scene.primitives, () =>
      renderer.renderDepthOpaqueBack(scene.primitives, camera),
    );
    // the levels of what is drawn so far: the second phase's, and the next frame's first's
    if (!occlusion || !b.drawing || renderer.gpuCulledCount === 0) return;
    const isSecondPending = renderer.cullSecondPending > 0;
    const pyramid = occlusion.plan(b, camera, this.thicknessTarget.texture, stats.skippedDraws === skippedDraws);
    if (isSecondPending) {
      renderer.prepareCullSecond(scene.primitives, pyramid);
      b.begin(this.thicknessPass, { label: 'thickness second' });
      renderer.renderDepthOpaqueBackSecond(scene.primitives, camera);
    }
    // the levels' passes set theirs
    const { x, y, width, height } = camera.viewport;
    this.graphics.setViewport(x, y, width, height);
    this.graphics.setScissor(x, y, width, height);
  }

  private renderInput(
    b: PassBuilder,
    renderer: Renderer,
    camera: ICamera,
    scene: Scene,
    props: TracingProps,
    ctx: RenderContext,
    clipGhost: boolean,
  ) {
    const { occlusion } = ctx;
    const timing = isTimingMode && b.drawing;
    if (timing) this.graphics.timer.group('TracePass.renderInput');

    // before the input: the passes after draw the input's lists, not the thickness'. Prepared also where a grid tells
    // of hidden space now (its object moved or made transparent, it does no more)
    if (props.thicknessMode === 'auto' && !(b.drawing && this.h.occluder))
      this.renderThickness(b, renderer, camera, scene, ctx.backOcclusion);

    // no pass open yet: GPU culling for the tracing input, against the pyramid of an earlier frame
    // (`setOcclusionPyramid`) and, with `occlusion`, in a second phase against that of its depth so far (as `DrawPass`'s
    // opaque pass); with `clipGhost`, the ghost pass's lists too (drawn when the illuminated image is composed)
    const skippedDraws = this.graphics.stats.skippedDraws;
    if (b.drawing) {
      renderer.prepareCull(scene.primitives, !!occlusion, clipGhost);
      // the gaussian splats' order, for the transparent block of the illuminated image
      renderer.prepareGaussianSplats(scene, camera);
      // the sphere raster of this view, resolved in both parts of the input
      renderer.prepareSphereRaster(scene.primitives, camera, 'input');
    }
    // the direct volumes' coarser levels, drawn at the full resolution there
    renderer.prepareVolumes(scene, camera, 1, b.drawing);
    this.inputTarget.depth = this.drawPass.depthTextureOpaque;
    b.begin(this.inputTarget, { label: 'tracing input' });
    if (b.drawing) renderer.clear(true);
    b.renderer({ name: 'tracing' }, scene.primitives, () => renderer.renderTracing(scene.primitives, camera));
    if (occlusion && b.drawing && renderer.cullSecondPending > 0) {
      // a pyramid of a depth lacking skipped draws (pipelines compiling) would hide what they hide
      const pyramid = occlusion(b, camera, this.graphics.stats.skippedDraws === skippedDraws);
      renderer.prepareCullSecond(scene.primitives, pyramid);
      b.begin(this.inputTarget, { label: 'tracing input second' });
      renderer.renderTracingSecond(scene.primitives, camera);
    }
    if (timing) this.graphics.timer.groupEnd('TracePass.renderInput');
  }

  setSize(width: number, height: number) {
    const w = this.composeTarget.getWidth();
    const h = this.composeTarget.getHeight();

    if (width !== w || height !== h) {
      this.thicknessTarget.setSize(width, height);
      this.composeTarget.setSize(width, height);
      this.setQuarterSize(1, 1);

      this.colorTextureOpaque.define(width, height);
      this.normalTextureOpaque.define(width, height);
      this.shadedTextureOpaque.define(width, height);
      this.ranges.setSize(width, height);

      ValueCell.update(
        this.traceRenderable.values.uTexSize,
        Vec2.set(this.traceRenderable.values.uTexSize.ref.value, width, height),
      );
    }
  }

  private setQuarterSize(width: number, height: number) {
    const { quarterTarget } = this;
    if (quarterTarget.getWidth() === width && quarterTarget.getHeight() === height) return;
    quarterTarget.setSize(width, height);
  }

  /** Traces for the view of `h` (`IlluminationPass`'s state of it) */
  use(h: TracingHistory) {
    this.h = h;
  }

  /** Every view's quality starts over (`TracingParams`' bounds) */
  resetQuality() {
    this.qualityGeneration += 1;
  }

  restart() {
    this.graphics.beginRenderPass(this.accumulateTarget, { label: 'trace clear', clear: { color: [0, 0, 0, 0] } });
    this.graphics.beginRenderPass(this.composeTarget, { label: 'trace clear', clear: { color: [0, 0, 0, 0] } });
  }

  /** The quality of a frame (`TraceQuality`): full without a frame rate to reach, as an image's */
  private getAdjustedProps(
    props: TracingProps,
    iteration: number,
    startAverage: boolean,
    endAverage: boolean,
  ): TraceWork {
    if (props.targetFps === 0) {
      const { rendersPerFrame, refineSteps, steps } = props;
      return { rendersPerFrame: rendersPerFrame[1], refineSteps, steps, isQuarter: false };
    }
    if (this.h.qualityGeneration !== this.qualityGeneration) {
      this.h.qualityGeneration = this.qualityGeneration;
      this.h.quality.reset();
    }
    return this.h.quality.next(props, iteration === 0, iteration > 0 && startAverage, endAverage);
  }

  /**
   * Traces a frame (`b`, see `PassBuilder`); preparing keeps the quality adapted to the times so far, which only
   * changes uniforms, and the running average
   */
  render(
    b: PassBuilder,
    ctx: RenderContext<Camera>,
    transparentBackground: boolean,
    props: TracingProps,
    iteration: number,
    forceRenderInput: boolean,
    /** the running average starts over with this frame (`effects.md §4`) */
    startAverage: boolean,
    /** and no iteration goes on with it */
    endAverage: boolean,
    clipGhost = false,
  ) {
    const { values } = this.traceRenderable;
    const inputDrawn = iteration === 0 || forceRenderInput;
    const { rendersPerFrame, refineSteps, steps, isQuarter } = b.drawing
      ? this.getAdjustedProps(props, iteration, startAverage, endAverage)
      : {
          rendersPerFrame: values.uRendersPerFrame.ref.value,
          refineSteps: values.uRefineSteps.ref.value,
          steps: values.uSteps.ref.value,
          isQuarter: false,
        };

    if (isTimingMode && b.drawing) {
      this.graphics.timer.group('TracePass.render', {
        note: `${rendersPerFrame} rendersPerFrame, ${refineSteps} refineSteps, ${steps} steps${isQuarter ? ', one pixel in four' : ''}`,
      });
    }

    const { renderer, camera, scene, frame } = ctx;
    const { x, y, width, height } = camera.viewport;

    const [w, h] = values.uTexSize.ref.value;
    let needsUpdateTrace = this.setContext(camera, w, h);
    if (this.setDefines(camera, renderer, props)) needsUpdateTrace = true;
    let readsGrid = this.h.readsGrid;
    if (inputDrawn || !b.drawing) {
      readsGrid = props.thicknessMode === 'auto' && (!!ctx.occluder || !!ctx.mayHaveOccluder?.());
      if (b.drawing) {
        if (readsGrid && this.isGridAwaited()) readsGrid = false;
        this.h.readsGrid = readsGrid;
        this.h.occluder = readsGrid ? ctx.occluder : undefined;
      }
    }
    if (this.setDensityGrid(readsGrid || this.isGridDrawn)) needsUpdateTrace = true;

    if (inputDrawn) {
      // render color & depth
      renderer.setTransparentBackground(transparentBackground);
      if (b.drawing) {
        this.h.occluder?.load();
        renderer.setDrawingBufferSize(this.composeTarget.getWidth(), this.composeTarget.getHeight());
        renderer.setPixelRatio(ctx.helper.screen.pixelRatio);
        renderer.setViewport(x, y, width, height);
        renderer.update(camera, scene, frame);
      }
      this.renderInput(b, renderer, camera, scene, props, ctx, clipGhost);
    }

    const v = camera.viewport;

    // the renderer's, in its colour space (decoded to linear light where linear)
    const { ambientColor } = renderer;

    Vec4.set(values.uBounds.ref.value, v.x / w, v.y / h, (v.x + v.width) / w, (v.y + v.height) / h);
    ValueCell.update(values.uBounds, values.uBounds.ref.value);
    if (b.drawing && this.setOccluder(camera, props)) needsUpdateTrace = true;
    if (inputDrawn || this.rangesOf !== this.h) {
      this.planRanges(b, camera, props);
      if (b.drawing) this.rangesOf = this.h;
    }

    if (b.drawing) {
      this.graphics.setRenderState(RenderState.Default);
      if (isQuarter) this.setQuarterSize(Math.ceil(w / 2), Math.ceil(h / 2));
      // (each 2 x 2 that the view has a pixel of)
      const size = isQuarter ? 2 : 1;
      const left = Math.floor(x / size);
      const bottom = Math.floor(y / size);
      const right = Math.ceil((x + width) / size);
      const top = Math.ceil((y + height) / size);
      this.graphics.setViewport(left, bottom, right - left, top - bottom);
      this.graphics.setScissor(left, bottom, right - left, top - bottom);
    }

    // trace, blended into the running average: a frame weighs as many rays as it traced (the quality is adapted), so
    // the first replaces
    // (no value of an earlier frame is left in the other target: `restart` clears the average alone)
    if (isQuarter) b.begin(this.quarterTarget, { label: 'trace', clear: { color: [0, 0, 0, 0] } });
    else b.begin(this.accumulateTarget, { label: 'trace' });
    ValueCell.updateIfChanged(values.uQuarter, isQuarter);
    ValueCell.update(this.traceRenderable.values.uFrameNo, iteration);
    const { crop } = camera;
    const fo = this.traceRenderable.values.uFrameOffset.ref.value;
    const fx = crop?.enabled ? crop.offsetX : 0;
    const fy = crop?.enabled ? crop.fullHeight - crop.offsetY - v.height : 0;
    if (fo[0] !== fx || fo[1] !== fy) ValueCell.update(this.traceRenderable.values.uFrameOffset, Vec2.set(fo, fx, fy));
    // (the adapted quality, `getAdjustedProps`, is uniforms: adapting it compiles nothing)
    ValueCell.updateIfChanged(this.traceRenderable.values.uRendersPerFrame, rendersPerFrame);
    const projection = getTargetProjection(values.uProjection.ref.value, camera.projection, v, w, h);
    ValueCell.update(values.uProjection, projection);
    ValueCell.update(values.uInvProjection, Mat4.invert(values.uInvProjection.ref.value, projection));
    ValueCell.updateIfChanged(this.traceRenderable.values.uNear, camera.near);
    ValueCell.updateIfChanged(this.traceRenderable.values.uFar, camera.far);
    ValueCell.update(this.traceRenderable.values.uLightDirection, renderer.light.direction);
    ValueCell.update(this.traceRenderable.values.uLightColor, renderer.light.color);
    ValueCell.update(this.traceRenderable.values.uAmbientColor, ambientColor);
    const { environment } = renderer;
    if (environment) {
      ValueCell.update(this.traceRenderable.values.uEnvironmentLight, environment.light);
      const { uEnvironmentTransform } = this.traceRenderable.values;
      ValueCell.update(uEnvironmentTransform, environment.getTransform(uEnvironmentTransform.ref.value, camera));
    }
    ValueCell.updateIfChanged(this.traceRenderable.values.uExposure, renderer.props.exposure);
    ValueCell.updateIfChanged(this.traceRenderable.values.uSteps, steps);
    ValueCell.updateIfChanged(this.traceRenderable.values.uRefineSteps, refineSteps);
    ValueCell.updateIfChanged(this.traceRenderable.values.uRayDistance, props.rayDistance);
    ValueCell.updateIfChanged(this.traceRenderable.values.uMinThickness, props.minThickness);
    ValueCell.updateIfChanged(this.traceRenderable.values.uThicknessFactor, props.thicknessFactor);
    ValueCell.updateIfChanged(this.traceRenderable.values.uThickness, props.thickness);
    ValueCell.updateIfChanged(this.traceRenderable.values.uShadowSoftness, props.shadowSoftness);
    ValueCell.updateIfChanged(this.traceRenderable.values.uShadowThickness, props.shadowThickness);
    if (needsUpdateTrace) this.traceRenderable.update();
    if (b.drawing) {
      if (iteration === 0) this.h.allRays = 0;
      const { allRays } = this.h;
      const so = values.uSpreadOffset.ref.value;
      ValueCell.update(values.uSpreadOffset, Vec2.set(so, (allRays * RayStep[0]) % 1, (allRays * RayStep[1]) % 1));
      this.h.allRays += rendersPerFrame;
      this.h.rays = startAverage || this.h.isFilled ? rendersPerFrame : this.h.rays + rendersPerFrame;
      this.h.isFilled = isQuarter;
      const weight = rendersPerFrame / this.h.rays;
      this.graphics.setBlendConstant(weight, weight, weight, weight);
    }
    b.quad(this.traceRenderable, RenderState.Constant);
    if (isTimingMode && b.drawing) this.graphics.timer.groupEnd('TracePass.render');
  }

  /** Frees its program on the context, which may outlive the pass (`Passes.destroy`); the pass is not drawn after */
  destroy() {
    this.traceRenderable.dispose();
    this.ranges.destroy();
    this.contextRanges?.destroy();
    this.contextDepthPlaceholder.destroy();
    this.contextPlaceholder.destroy();
  }
}

//

/** Returns whether it changed */
function setDefine<T extends string | number | boolean>(cell: ValueCell<T>, value: T) {
  if (cell.ref.value === value) return false;
  ValueCell.update(cell, value);
  return true;
}

const WholeTarget = Vec4.create(0, 0, 1, 1);

/** The material density `frontThickness` is of: a spacefill's and a surface's, in the representations of structures */
const SolidDensity = 0.5;

const OccluderGridUniforms = (Object.keys(OccluderGridSchema) as (keyof typeof OccluderGridSchema)[]).filter(
  (name) => name !== 'tGrid',
);

export const TraceSchema = {
  ...QuadSchema,
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tNormal: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tShaded: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tThickness: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  /** where a ray may hit something (`TraceRanges`) */
  tRanges: TextureSpec('texture', 'rgba', 'float', 'nearest'),
  uTexSize: UniformSpec('v2'),

  dOrthographic: DefineSpec('number'),
  uNear: UniformSpec('f'),
  uFar: UniformSpec('f'),

  /** onto the target, not onto the view's part of it (`getTargetProjection`): the rays march in the target's uv */
  uProjection: { ...UniformSpec('m4'), depthRange: 'projection' as const },
  uInvProjection: { ...UniformSpec('m4'), depthRange: 'inverse' as const },
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  /** the whole frame, in the target's uv (a tile of an image's, `Camera.Crop`) */
  uFrameBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  /** what the rays read: the frame and its guard band (`FrameContext.guard`, `Camera.Crop.band`) */
  uReadBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  /** the context of an image (`FrameContext.trace`): a ray past the tile reads its input, at the frame's uv mapped */
  dFrameContext: DefineSpec('boolean'),
  tContextDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tContextThickness: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tContextColor: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tContextNormal: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  /** `TraceRanges` of the context */
  tContextRanges: TextureSpec('texture', 'rgba', 'float', 'nearest'),
  /** the context's depth packed RGBA (`FrameContext.packedLevels`), else float (red) */
  dPackedContextDepth: DefineSpec('boolean'),
  /** what the frame's uv maps to the context's by: `uv * xy + zw` (`FrameContext.uv`) */
  uContextUv: UniformSpec('v4'),
  /** the context's size in texels: where one's centre is (`depthTexel`) */
  uContextSize: UniformSpec('v2'),

  uLightDirection: UniformSpec('v3[]', undefined, undefined, MaxLightCount, 'dLightCount'),
  uLightColor: UniformSpec('v3[]', undefined, undefined, MaxLightCount, 'dLightCount'),
  dLightCount: DefineSpec('number'),
  uAmbientColor: UniformSpec('v3'),
  /** the ambient light by direction (`RendererProps.environment`), as `GlobalUniformSchema` has it */
  dEnvironment: DefineSpec('string', ['off', 'diffuse']),
  uEnvironmentLight: UniformSpec('v3[]', undefined, undefined, 9),
  uEnvironmentTransform: UniformSpec('m4'),
  uExposure: UniformSpec('f'),

  uFrameNo: UniformSpec('i'),
  /** where the sequence that spreads a pixel's rays (`RayStep`) is after those of the frames before */
  uSpreadOffset: UniformSpec('v2'),
  /**
   * the offset of the target's bottom-left in the frame's pixels (0 but in a tile of an image, `Camera.Crop`): the
   * random numbers are the frame's, a tile draws the whole frame's noise
   */
  uFrameOffset: UniformSpec('v2'),
  uRendersPerFrame: UniformSpec('i'),
  /** the target has one pixel for each 2 x 2, the first of them */
  uQuarter: UniformSpec('b'),

  dBounces: DefineSpec('number'),
  uSteps: UniformSpec('i'),
  uRefineSteps: UniformSpec('i'),
  uRayDistance: UniformSpec('f'),

  dThicknessMode: DefineSpec('string', ['auto', 'fixed']),
  uMinThickness: UniformSpec('f'),
  uThicknessFactor: UniformSpec('f'),
  uThickness: UniformSpec('f'),
  /**
   * above 0 where a grid tells of hidden space (WebGPU, `FrameOccluder`), `dThicknessMode` then unread: how far behind its
   * front a surface blocks every ray, times its material's density
   */
  uFrontThickness: UniformSpec('f'),
  /** the grid's cells are read (WGSL's alone, `TracingPass.setDensityGrid`) */
  dDensityGrid: DefineSpec('boolean'),
  ...OccluderGridSchema,
  /** from view space into the grid's */
  uGridTransform: UniformSpec('m4'),

  dShadowEnable: DefineSpec('boolean'),
  uShadowSoftness: UniformSpec('f'),
  uShadowThickness: UniformSpec('f'),
};
export const TraceShaderCode = ShaderCode('trace', { shaderTextureLod: 'optional' });
type TraceRenderable = ComputeRenderable<Values<typeof TraceSchema>>;

function getTraceRenderable(
  ctx: GraphicsContext,
  colorTexture: Texture,
  normalTexture: Texture,
  shadedTexture: Texture,
  thicknessTexture: Texture,
  depthTexture: Texture,
  ranges: Texture,
  contextDepth: Texture,
  contextPlaceholder: Texture,
): TraceRenderable {
  const values: Values<typeof TraceSchema> = {
    ...QuadValues,
    tColor: ValueCell.create(colorTexture),
    tNormal: ValueCell.create(normalTexture),
    tShaded: ValueCell.create(shadedTexture),
    tThickness: ValueCell.create(thicknessTexture),
    tDepth: ValueCell.create(depthTexture),
    tRanges: ValueCell.create(ranges),
    uTexSize: ValueCell.create(Vec2.create(colorTexture.getWidth(), colorTexture.getHeight())),

    dOrthographic: ValueCell.create(0),
    uNear: ValueCell.create(1),
    uFar: ValueCell.create(10000),

    uProjection: ValueCell.create(Mat4.identity()),
    uInvProjection: ValueCell.create(Mat4.identity()),
    uBounds: ValueCell.create(Vec4()),
    uFrameBounds: ValueCell.create(Vec4()),
    uReadBounds: ValueCell.create(Vec4()),
    dFrameContext: ValueCell.create(false),
    tContextDepth: ValueCell.create(contextDepth),
    tContextThickness: ValueCell.create(contextPlaceholder),
    tContextColor: ValueCell.create(contextPlaceholder),
    tContextNormal: ValueCell.create(contextPlaceholder),
    tContextRanges: ValueCell.create(contextPlaceholder),
    dPackedContextDepth: ValueCell.create(false),
    uContextUv: ValueCell.create(Vec4.create(1, 1, 0, 0)),
    uContextSize: ValueCell.create(Vec2.create(1, 1)),

    uLightDirection: ValueCell.create([]),
    uLightColor: ValueCell.create([]),
    dLightCount: ValueCell.create(0),
    uAmbientColor: ValueCell.create(Vec3()),
    dEnvironment: ValueCell.create('off'),
    uEnvironmentLight: ValueCell.create(new Array(27).fill(0)),
    uEnvironmentTransform: ValueCell.create(Mat4.identity()),
    uExposure: ValueCell.create(1),

    uFrameNo: ValueCell.create(0),
    uSpreadOffset: ValueCell.create(Vec2()),
    uFrameOffset: ValueCell.create(Vec2()),
    uRendersPerFrame: ValueCell.create(1),
    uQuarter: ValueCell.create(false),

    dBounces: ValueCell.create(4),
    uSteps: ValueCell.create(32),
    uRefineSteps: ValueCell.create(4),
    uRayDistance: ValueCell.create(256),

    dThicknessMode: ValueCell.create('auto'),
    uMinThickness: ValueCell.create(0.5),
    uThicknessFactor: ValueCell.create(1),
    uThickness: ValueCell.create(4),
    uFrontThickness: ValueCell.create(0),
    dDensityGrid: ValueCell.create(false),
    ...createOccluderGridValues(contextDepth),
    uGridTransform: ValueCell.create(Mat4.identity()),

    dShadowEnable: ValueCell.create(false),
    uShadowSoftness: ValueCell.create(0.1),
    uShadowThickness: ValueCell.create(0.1),
  };

  const schema = { ...TraceSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', TraceShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}
