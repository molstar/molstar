/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import type { PassBuilder } from './pass-builder.js';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import {
  DefineSpec,
  MaxLightCount,
  TextureSpec,
  UniformSpec,
  type Values,
} from '@molstar/graphics/gl/renderable/schema';
import type { Texture } from '@molstar/graphics/gl/texture';
import type { GraphicsContext, RenderTargetType } from '@molstar/graphics/gl/context';
import { RenderState } from '@molstar/graphics/gl/render-state';
import { ValueCell } from '@molstar/core/util';
import { isTimingMode } from '@molstar/core/util/debug';
import type { Renderer } from '@molstar/graphics/gl/renderer';
import type { Camera, ICamera } from '../camera.js';
import { getTargetProjection } from '../camera/util.js';
import type { Scene } from '@molstar/graphics/gl/scene';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import {
  type ComputeRenderable,
  createComputeRenderable,
  type Frame,
  createFrame,
} from '@molstar/graphics/gl/renderable';
import { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { now } from '@molstar/core/util/now';
import { clamp } from '@molstar/core/math/interpolate';
import type { DrawPass } from './draw.js';
import { setFrameBounds } from './frame-context.js';
import type { RenderContext } from '../util.js';
import { createRenderPassAttachments, type RenderPassAttachments } from '@molstar/graphics/gl/render-pass-attachments';
import type { ViewHistoryEntry } from '../view-history.js';
import type { PassTargets } from './pass-targets.js';
import { TracingParams, type TracingProps } from './params.js';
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
 * traces and the quality adapted to the frame times
 */
export class TracingHistory implements ViewHistoryEntry {
  /**
   * the running average of the light on each pixel's surface, without its color (`effects.md §4`): in alpha the share
   * that leaves the scene, in rgb what other surfaces reflect and emit onto it; 0 at the background
   */
  readonly accumulateTarget: RenderTarget;
  /** the rays a pixel in the average so far */
  rays = 0;
  /** the rays a pixel since the first iteration, over all the averages */
  allRays = 0;
  /** when the last frame was traced; 0 where the time since is no frame's: none traced yet, paused since */
  prevTime = 0;
  /** the time from the frame before to that one, 0 where not known */
  frameTime = 0;
  rendersPerFrame = 1;
  refineSteps = 1;
  steps = 16;
  clearAdjustedProps = true;
  /** the pass's quality generation adapted from (`TracingPass.resetQuality`) */
  quality = 0;

  constructor(targets: PassTargets, width: number, height: number) {
    this.accumulateTarget = targets.createRenderTarget(width, height, 'none', 'float32');
  }

  setSize(width: number, height: number) {
    if (width === this.accumulateTarget.getWidth() && height === this.accumulateTarget.getHeight()) return;
    this.accumulateTarget.setSize(width, height);
  }

  /** The next frame is held back: the quality is not adapted to the time till it (`effects.md §4`) */
  pause() {
    this.prevTime = 0;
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
  /** the view traced (`use`) */
  private h!: TracingHistory;
  /** the running average of the view traced */
  get accumulateTarget() {
    return this.h.accumulateTarget;
  }
  /** the rays a pixel in that average */
  get rays() {
    return this.h.rays;
  }
  /** bumped by `resetQuality`: each view's adapted quality starts over */
  private quality = 0;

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

  private getContextRanges() {
    this.contextRanges ??= new TraceRanges(this.graphics, this.drawPass.targets, this.surfaces);
    return this.contextRanges;
  }

  /** Plans the `ranges` of the view, and those of the image's context where its rays leave the tile */
  private planRanges(b: PassBuilder, camera: Camera, props: TracingProps) {
    const { values } = this.traceRenderable;
    this.ranges.plan(b, this.surfaces, camera, values.uBounds.ref.value, props);
    const context = this.drawPass.frameContext;
    if (!values.dFrameContext.ref.value || !context?.trace) return;
    const { depth, packedLevels: packedDepth, trace } = context;
    const ranges = this.getContextRanges();
    ranges.setSize(context.width, context.height);
    ranges.plan(b, { depth, packedDepth, ...trace }, camera, WholeTarget, props);
  }

  getByteCount() {
    return (
      this.ranges.getByteCount() +
      (this.contextRanges?.getByteCount() ?? 0) +
      this.thicknessTarget.getByteCount() +
      this.composeTarget.getByteCount() +
      this.colorTextureOpaque.getByteCount() +
      this.normalTextureOpaque.getByteCount() +
      this.shadedTextureOpaque.getByteCount() +
      this.contextDepthPlaceholder.getByteCount() +
      this.contextPlaceholder.getByteCount()
    );
  }

  private renderInput(
    b: PassBuilder,
    renderer: Renderer,
    camera: ICamera,
    scene: Scene,
    props: TracingProps,
    frame: Frame,
    occlusion: RenderContext['occlusion'],
    clipGhost: boolean,
  ) {
    const timing = isTimingMode && b.drawing;
    if (timing) this.graphics.timer.group('TracePass.renderInput');

    // no pass open yet: GPU culling for the tracing input, against the pyramid of an earlier frame
    // (`setOcclusionPyramid`) and, with `occlusion`, in a second phase against that of its depth so far (as `DrawPass`'s
    // opaque pass); with `clipGhost`, the ghost pass's lists too (drawn when the illuminated image is composed)
    const skippedDraws = this.graphics.stats.skippedDraws;
    if (b.drawing) {
      renderer.prepareCull(scene.primitives, !!occlusion, clipGhost);
      // the gaussian splats' order, for the transparent block of the illuminated image
      renderer.prepareGaussianSplats(scene, camera);
    }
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

    //

    if (props.thicknessMode === 'auto') {
      // the farthest back faces of everything in view, also of what the front hides whole: never culled by the front's
      // occlusion (its pyramid or lists); a frame of its own, so the merged objects culled on the GPU are culled for it
      // there, the others on the CPU (frustum and levels of detail, the occlusion test is off in illumination)
      if (b.drawing) {
        renderer.update(camera, scene, createFrame(), true);
        // no pass open
        renderer.prepareCullView(scene.primitives);
      }
      b.begin(this.thicknessPass, {
        label: 'thickness',
        // the farthest back faces (`renderDepthOpaqueBack`), depth reversed: cleared to the near plane (packed as ones)
        clear: { color: [1, 1, 1, 1], depth: 1 },
      });
      b.renderer({ name: 'depthOpaqueBack' }, scene.primitives, () =>
        renderer.renderDepthOpaqueBack(scene.primitives, camera),
      );
      // the passes after draw the frame's GPU culling
      if (b.drawing) renderer.update(camera, scene, frame);
    }
    if (timing) this.graphics.timer.groupEnd('TracePass.renderInput');
  }

  setSize(width: number, height: number) {
    const w = this.composeTarget.getWidth();
    const h = this.composeTarget.getHeight();

    if (width !== w || height !== h) {
      this.thicknessTarget.setSize(width, height);
      this.composeTarget.setSize(width, height);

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

  /** Traces for the view of `h` (`IlluminationPass`'s state of it) */
  use(h: TracingHistory) {
    this.h = h;
  }

  /** Every view's quality adapted to the frame times starts over (`TracingParams`' bounds) */
  resetQuality() {
    this.quality += 1;
  }

  restart(clearAdjustedProps = false) {
    this.graphics.beginRenderPass(this.accumulateTarget, { label: 'trace clear', clear: { color: [0, 0, 0, 0] } });
    this.graphics.beginRenderPass(this.composeTarget, { label: 'trace clear', clear: { color: [0, 0, 0, 0] } });

    if (clearAdjustedProps) {
      this.h.prevTime = 0;
      this.h.clearAdjustedProps = true;
    }
  }

  private increaseAdjustedProps(props: TracingProps) {
    this.h.steps += 1;
    if (this.h.steps > props.steps) {
      this.h.refineSteps += 1;
    }
    if (this.h.refineSteps > props.refineSteps) {
      this.h.rendersPerFrame += 1;
    }
  }

  private decreaseAdjustedProps(props: TracingProps) {
    const minRefineSteps = Math.min(1, props.refineSteps);
    this.h.rendersPerFrame -= 1;
    if (this.h.rendersPerFrame < 1) {
      this.h.refineSteps -= 1;
    }
    if (this.h.refineSteps < minRefineSteps) {
      this.h.steps -= 1;
    }
  }

  /** The quality of an iteration (`effects.md §4`): full without a frame rate to reach, as an image's */
  private getAdjustedProps(props: TracingProps, iteration: number) {
    if (props.targetFps === 0) {
      return { rendersPerFrame: props.rendersPerFrame[1], refineSteps: props.refineSteps, steps: props.steps };
    }

    if (this.h.quality !== this.quality) {
      this.h.quality = this.quality;
      this.h.prevTime = 0;
      this.h.clearAdjustedProps = true;
    }
    const currTime = now();
    const frameTime = this.h.prevTime > 0 ? currTime - this.h.prevTime : 0;
    const minRefineSteps = Math.min(1, props.refineSteps);
    // (the light of a view in motion is mostly noise: more looks at each ray show less than they cost)
    const minSteps = Math.ceil((props.steps * 3) / 8);

    if (this.h.clearAdjustedProps) {
      this.h.rendersPerFrame = props.rendersPerFrame[0];
      this.h.refineSteps = minRefineSteps;
      this.h.steps = minSteps;
      this.h.clearAdjustedProps = false;
    }

    if (iteration > 0 && frameTime > 0) {
      const targetTimeMs = 1000 / props.targetFps;
      // a long time alone is a wait (the page hidden or busy), not a slow frame, which another follows
      const slowTime = Math.min(frameTime, this.h.frameTime);
      if (frameTime < targetTimeMs) {
        this.increaseAdjustedProps(props);
      } else if (slowTime > targetTimeMs + 0.5) {
        for (let f = Math.max(1, Math.round(slowTime / targetTimeMs)); f > 0; --f) this.decreaseAdjustedProps(props);
      }
    }

    this.h.prevTime = currTime;
    this.h.frameTime = frameTime;
    this.h.rendersPerFrame = clamp(this.h.rendersPerFrame, props.rendersPerFrame[0], props.rendersPerFrame[1]);
    this.h.refineSteps = clamp(this.h.refineSteps, minRefineSteps, props.refineSteps);
    this.h.steps = clamp(this.h.steps, minSteps, props.steps);

    return {
      rendersPerFrame: iteration === 0 ? Math.ceil(this.h.rendersPerFrame / 2) : this.h.rendersPerFrame,
      refineSteps: iteration === 0 ? minRefineSteps : this.h.refineSteps,
      steps: iteration === 0 ? minSteps : this.h.steps,
    };
  }

  /**
   * Traces a frame (`b`, see `PassBuilder`); preparing keeps the quality adapted to the frame times so far, which only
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
    clipGhost = false,
  ) {
    const { values } = this.traceRenderable;
    const { rendersPerFrame, refineSteps, steps } = b.drawing
      ? this.getAdjustedProps(props, iteration)
      : {
          rendersPerFrame: values.uRendersPerFrame.ref.value,
          refineSteps: values.uRefineSteps.ref.value,
          steps: values.uSteps.ref.value,
        };

    if (isTimingMode && b.drawing) {
      this.graphics.timer.group('TracePass.render', {
        note: `${rendersPerFrame} rendersPerFrame, ${refineSteps} refineSteps, ${steps} steps`,
      });
    }

    const { renderer, camera, scene, frame } = ctx;
    const { x, y, width, height } = camera.viewport;

    const inputDrawn = iteration === 0 || forceRenderInput;
    if (inputDrawn) {
      // render color & depth
      renderer.setTransparentBackground(transparentBackground);
      if (b.drawing) {
        renderer.setDrawingBufferSize(this.composeTarget.getWidth(), this.composeTarget.getHeight());
        renderer.setPixelRatio(ctx.helper.screen.pixelRatio);
        renderer.setViewport(x, y, width, height);
        renderer.update(camera, scene, frame);
      }
      this.renderInput(b, renderer, camera, scene, props, frame, ctx.occlusion, clipGhost);
    }

    const orthographic = camera.state.mode === 'orthographic' ? 1 : 0;
    const [w, h] = this.traceRenderable.values.uTexSize.ref.value;
    const v = camera.viewport;

    // the renderer's, in its colour space (decoded to linear light where linear)
    const { ambientColor } = renderer;

    Vec4.set(values.uBounds.ref.value, v.x / w, v.y / h, (v.x + v.width) / w, (v.y + v.height) / h);
    ValueCell.update(values.uBounds, values.uBounds.ref.value);
    let needsUpdateTrace = this.setContext(camera, w, h);
    if (inputDrawn || this.rangesOf !== this.h) {
      this.planRanges(b, camera, props);
      if (b.drawing) this.rangesOf = this.h;
    }

    if (b.drawing) {
      this.graphics.setRenderState(RenderState.Default);
      this.graphics.setViewport(x, y, width, height);
      this.graphics.setScissor(x, y, width, height);
    }

    // trace, blended into the running average: a frame weighs as many rays as it traced (the quality is adapted), so
    // the first replaces
    b.begin(this.accumulateTarget, { label: 'trace' });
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
    if (this.traceRenderable.values.dOrthographic.ref.value !== orthographic) {
      ValueCell.update(this.traceRenderable.values.dOrthographic, orthographic);
      needsUpdateTrace = true;
    }
    ValueCell.update(this.traceRenderable.values.uLightDirection, renderer.light.direction);
    ValueCell.update(this.traceRenderable.values.uLightColor, renderer.light.color);
    if (this.traceRenderable.values.dLightCount.ref.value !== renderer.light.count) {
      ValueCell.update(this.traceRenderable.values.dLightCount, renderer.light.count);
      needsUpdateTrace = true;
    }
    ValueCell.update(this.traceRenderable.values.uAmbientColor, ambientColor);
    const { environment } = renderer;
    // (what its normal gets of the room; not what a bounce mirrors)
    const environmentMode = environment ? 'diffuse' : 'off';
    if (this.traceRenderable.values.dEnvironment.ref.value !== environmentMode) {
      ValueCell.update(this.traceRenderable.values.dEnvironment, environmentMode);
      needsUpdateTrace = true;
    }
    if (environment) {
      ValueCell.update(this.traceRenderable.values.uEnvironmentLight, environment.light);
      const { uEnvironmentTransform } = this.traceRenderable.values;
      ValueCell.update(uEnvironmentTransform, environment.getTransform(uEnvironmentTransform.ref.value, camera));
    }
    ValueCell.updateIfChanged(this.traceRenderable.values.uExposure, renderer.props.exposure);
    if (this.traceRenderable.values.dBounces.ref.value !== props.bounces) {
      ValueCell.update(this.traceRenderable.values.dBounces, props.bounces);
      needsUpdateTrace = true;
    }
    ValueCell.updateIfChanged(this.traceRenderable.values.uSteps, steps);
    ValueCell.updateIfChanged(this.traceRenderable.values.uRefineSteps, refineSteps);
    ValueCell.updateIfChanged(this.traceRenderable.values.uRayDistance, props.rayDistance);
    if (this.traceRenderable.values.dThicknessMode.ref.value !== props.thicknessMode) {
      ValueCell.update(this.traceRenderable.values.dThicknessMode, props.thicknessMode);
      needsUpdateTrace = true;
    }
    ValueCell.updateIfChanged(this.traceRenderable.values.uMinThickness, props.minThickness);
    ValueCell.updateIfChanged(this.traceRenderable.values.uThicknessFactor, props.thicknessFactor);
    ValueCell.updateIfChanged(this.traceRenderable.values.uThickness, props.thickness);
    if (this.traceRenderable.values.dShadowEnable.ref.value !== props.shadowEnable) {
      ValueCell.update(this.traceRenderable.values.dShadowEnable, props.shadowEnable);
      needsUpdateTrace = true;
    }
    ValueCell.updateIfChanged(this.traceRenderable.values.uShadowSoftness, props.shadowSoftness);
    ValueCell.updateIfChanged(this.traceRenderable.values.uShadowThickness, props.shadowThickness);
    if (needsUpdateTrace) this.traceRenderable.update();
    if (b.drawing) {
      if (iteration === 0) this.h.allRays = 0;
      const { allRays } = this.h;
      const so = values.uSpreadOffset.ref.value;
      ValueCell.update(values.uSpreadOffset, Vec2.set(so, (allRays * RayStep[0]) % 1, (allRays * RayStep[1]) % 1));
      this.h.allRays += rendersPerFrame;
      this.h.rays = startAverage ? rendersPerFrame : this.h.rays + rendersPerFrame;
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

const WholeTarget = Vec4.create(0, 0, 1, 1);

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

  dBounces: DefineSpec('number'),
  uSteps: UniformSpec('i'),
  uRefineSteps: UniformSpec('i'),
  uRayDistance: UniformSpec('f'),

  dThicknessMode: DefineSpec('string', ['auto', 'fixed']),
  uMinThickness: UniformSpec('f'),
  uThicknessFactor: UniformSpec('f'),
  uThickness: UniformSpec('f'),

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

    dBounces: ValueCell.create(4),
    uSteps: ValueCell.create(32),
    uRefineSteps: ValueCell.create(4),
    uRayDistance: ValueCell.create(256),

    dThicknessMode: ValueCell.create('auto'),
    uMinThickness: ValueCell.create(0.5),
    uThicknessFactor: ValueCell.create(1),
    uThickness: ValueCell.create(4),

    dShadowEnable: ValueCell.create(false),
    uShadowSoftness: ValueCell.create(0.1),
    uShadowThickness: ValueCell.create(0.1),
  };

  const schema = { ...TraceSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', TraceShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}
