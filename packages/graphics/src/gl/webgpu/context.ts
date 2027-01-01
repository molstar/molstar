/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createWebGPUComputeContext } from './compute.js';
import { testBundleDraws } from './bundle-draws.js';
import { testBundleFragDepth } from './bundle-frag-depth.js';
import { testViewportOutsideTarget } from './viewport-outside-target.js';
import { Subject } from 'rxjs';
import { isDebugMode } from '@molstar/core/util/debug';
import { fromHalfFloat } from '@molstar/core/util/number-conversion';
import type { TextureReadFormat } from '../texture-reader.js';
import { createWebGPUTextureReader, type WebGPUTextureReadContext } from './texture-reader.js';
import { now } from '@molstar/core/util/now';
import { isTimingMode } from '@molstar/core/util/debug';
import type { GraphicsCapabilities } from '../capabilities.js';
import {
  type DescribeTargetOptions,
  type DisplayRange,
  type DrawLists,
  type GraphicsContext,
  type GraphicsDestroyOptions,
  type GraphicsResources,
  type GraphicsXR,
  logGraphicsContextInfo,
  type PipelineRequest,
  type RenderPassOptions,
  type RenderPassTarget,
  type RenderTargetType,
  type TargetDescriptor,
} from '../context.js';
import {
  ComputeRenderVariants,
  type ComputeRenderVariant,
  type DrawList,
  type DrawMode,
  type GlobalBindings,
  type ComputeRenderItem,
  type GraphicsRenderItem,
  GraphicsRenderVariants,
  type GraphicsRenderVariant,
  type ProgramItem,
  type ProgramVariant,
} from '../render-item.js';
import { type ClearValues, intersectTargetRect, type RenderState, type TargetRect } from '../render-state.js';
import { createGraphicsStats, type GraphicsStats } from '../stats.js';
import { createGraphicsTimer, type TimerSource } from '../timer.js';
import { createWebGPUTimerSource } from './timer.js';
import { BufferUsage, MapMode, TextureUsage } from './constants.js';
import { notSupported } from './errors.js';
import {
  createOutsideAttachment,
  createWebGPUAttachmentSet,
  isGPUTexture,
  isWebGPUAttachmentSet,
  type WebGPUAttachment,
  type WebGPUAttachmentSet,
} from './attachment-set.js';
import { asWebGPUGlobalBindings, createWebGPUGlobalBindings, type WebGPUBindingContext } from './global-bindings.js';
import { createWebGPUProgramCache, type WebGPUProgram, type WebGPUProgramCache } from './program.js';
import { createWebGPUProgramItem, createWebGPURenderItem } from './render-item.js';
import {
  createClearDraw,
  getTargetKey,
  type PassTarget,
  type WebGPUTargetDescriptor,
  withDepthReadOnly,
} from './render-pass.js';
import { getColorTargetState, getDepthStencilState, getPrimitiveState, getRenderStateId } from './render-state.js';
import { createMipmapGenerator } from './mipmap.js';
import { ReversedZeroToOne } from '../depth-range.js';
import {
  asWebGPUTexture,
  CubeLayerSides,
  countResource,
  createWebGPUByteCounts,
  createWebGPUCubeTexture,
  createWebGPUTexture,
  type Release,
  type WebGPUResourceEnv,
} from './texture.js';
import { asWebGPURenderbuffer, createWebGPURenderbuffer } from './renderbuffer.js';
import { createRenderTargetFromResources, FixedTargetType, type RenderTarget } from '../render-target.js';
import { type CubeFaces, createNullTexture, decodeImage, type Texture, type TextureAttachment } from '../texture.js';
import { createSharedTextures, type SharedTextures } from '../shared-texture.js';
import {
  createQuadIndices,
  LineItems,
  getMaxQuadItemCount,
  type ItemIndexPattern,
  type QuadIndices,
  QuadItems,
} from '../quad-indices.js';
import { Compile, type CompileJob } from '../compile-job.js';
import { createPendingWork } from '../pending-work.js';
import { ValueCell } from '@molstar/core/util';
import { createUniformRing } from './uniform-ring.js';
import { type BufferPages, createBufferPages } from './buffer-pages.js';
import { createBundlePassState, createCaptureEncoder, createPassState, type PassState } from './pass-state.js';
import { getWgslProgram } from './shader/programs.js';
import type { ShaderCode } from '../shader-code.js';
import {
  getRuntimeProgramSources,
  onRuntimeProgramRemoved,
  type ProgramError,
  type ProgramStatus,
  ProgramStatusCompiling,
  ProgramStatusReady,
  ProgramStatusUnused,
} from '../runtime-program.js';
import type { WgslSampler } from './wgsl-declarations.js';
import {
  type BackendRenderPassAttachments,
  createBackendRenderPassAttachments,
  createFixedRenderPassAttachments,
  isRenderPassAttachments,
  isTextureAttachment,
  type RenderPassAttachmentsBackend,
} from '../render-pass-attachments.js';

/** render pass attachments of this backend, on an attachment set each */
type GPURenderPassAttachments = BackendRenderPassAttachments<WebGPUAttachmentSet>;

const AllProgramVariants: ProgramVariant[] = [...GraphicsRenderVariants, ...ComputeRenderVariants];
const DepthStencilFormat: GPUTextureFormat = 'depth24plus-stencil8';

/**
 * The color format of a canvas: the browser's preferred one (`bgra8unorm` on Windows and macOS, `rgba8unorm` on
 * Android), which the compositor takes without a copy per frame
 */
/** `format` of the channel type of `type` (`rgba8unorm` as `fp16`: `rgba16float`), see `describeTarget`'s `types` */
function retypedFormat(format: GPUTextureFormat, type: RenderTargetType): GPUTextureFormat {
  const channels = /^(rgba|rg|r)\d/.exec(format)?.[1];
  if (!channels) return format;
  const suffix = type === 'uint8' ? '8unorm' : type === 'fp16' ? '16float' : '32float';
  return `${channels}${suffix}` as GPUTextureFormat;
}

function getCanvasFormat(): GPUTextureFormat {
  const preferred = typeof navigator !== 'undefined' ? navigator.gpu?.getPreferredCanvasFormat?.() : undefined;
  return preferred === 'bgra8unorm' ? 'bgra8unorm' : 'rgba8unorm';
}

/** Swaps red and blue of rgba8 texels read from a `bgra8unorm` texture */
function swapRedBlue(data: Uint8Array) {
  for (let i = 0, il = data.length; i < il; i += 4) {
    const r = data[i];
    data[i] = data[i + 2];
    data[i + 2] = r;
  }
}

/**
 * rgba8 of the `rgba16float` texels in `data` (the extended range's drawing buffer, `setDisplayRange`): clamped to
 * 0..1, as a standard screen shows them
 */
function halfToRgba8(data: Uint8Array) {
  const half = new Uint16Array(data.buffer, data.byteOffset, data.byteLength >> 1);
  const out = new Uint8Array(half.length);
  for (let i = 0, il = half.length; i < il; ++i) {
    out[i] = Math.round(Math.min(Math.max(fromHalfFloat(half[i]), 0), 1) * 255);
  }
  return out;
}

/**
 * The recordings of a draw list, for the items drawn in them: `version` advances where one moved or changed what they
 * hold (`invalidateRecordings` of `render-item.ts`), then they are not replayed; `epoch` is the submission one was last
 * replayed in (`UniformRing.epoch`)
 */
export interface RecordingToken {
  version: number;
  epoch: number;
}

/** Internals the WebGPU render items draw with */
export interface WebGPUDrawContext extends WebGPUBindingContext, WebGPUResourceEnv {
  readonly stats: GraphicsStats;
  /** The state of the open render pass (its encoder begun on first use), with the dynamic state applied */
  getPassState: () => PassState;
  /** Of the draw list being recorded: an item drawn keeps it */
  readonly recordingToken: RecordingToken | undefined;
  /** Drops the recording being made, if any: a draw was skipped, a replay would skip it too */
  failRecording: (reason: string) => void;
  /** Pipeline of `program` for the current render state and pass target, `undefined` while it compiles */
  getPipeline: (program: WebGPUProgram, drawMode: DrawMode) => GPURenderPipeline | undefined;
  /** The programs of the render items, for `resources.preparePipelines` */
  readonly itemPrograms: WeakMap<GraphicsRenderItem | ComputeRenderItem | ProgramItem, WebGPUItemPrograms>;
  /** Programs shared by the render items of the context */
  readonly programs: WebGPUProgramCache;
  /** Current render state, for dynamic state (stencil reference) */
  readonly renderState: RenderState;
  onError: (message: string) => void;
  /** Whether render items of programs that are not ported throw instead of drawing nothing */
  readonly strict: boolean;
  /** Warns once per message about a render item that draws nothing */
  warnUnsupported: (message: string) => void;
  /** Render items whose programs `linkPrograms` creates ahead of their first draw */
  readonly linkables: WebGPULinkables;
  /**
   * Shared buffers the vertex and index data of render items is sub-allocated in: draws binding ranges of a few buffers
   * replay far faster than draws binding buffers of their own
   */
  readonly geometryPages: BufferPages;
  /** Shared storage buffers the theme layers of render items are sub-allocated in (`data-layers.ts`) */
  readonly dataPages: BufferPages;
  /** The bytes a data page binding may span: an item's layers beyond it go into more pages (`DataPageNames`) */
  readonly dataBindingSize: number;
  /**
   * Shared uniform buffers the object and draw blocks of render items are sub-allocated in: items binding the same
   * share their object bind group (`render-item.ts`)
   */
  readonly uniformPages: BufferPages;
  /** Textures shared by render items, gone with the device */
  readonly sharedTextures: SharedTextures;
  /** The index buffer of quad items (spheres, cylinders, points), shared by all (`quad-indices.ts`), a buffer of its own */
  readonly quadIndices: QuadIndices<GPUBuffer>;
  /** The index buffer of line items, shared by all */
  readonly lineIndices: QuadIndices<GPUBuffer>;
  /** The index buffer of the items of another pattern (a tube grid's), shared by all */
  readonly patternIndices: (items: ItemIndexPattern) => QuadIndices<GPUBuffer>;
}

/**
 * Render items with programs to link per variant: added when created or when their programs changed, `linkPrograms`
 * links the pending ones of the requested variants
 */
export interface WebGPULinkables {
  /** marks `linkable` pending for all variants */
  add: (linkable: WebGPULinkable) => void;
  delete: (linkable: WebGPULinkable) => void;
}

/** The program of a render item for `variant` (with `define` on as `renderFullscreen`'s) and how it draws, if any */
export type WebGPUItemPrograms = (
  variant: ProgramVariant,
  define?: string,
) => { readonly program: WebGPUProgram; readonly drawMode: DrawMode } | undefined;

/** Creates the programs of a render item for a render variant (shader module, pipelines of known keys) */
export interface WebGPULinkable {
  link: (variant: ProgramVariant) => void;
}

export interface WebGPUContext extends GraphicsContext {
  readonly device: GPUDevice;
  readonly drawLists: DrawLists;
  /**
   * Whether a viewport partly outside the target is set as given (cropped); false where the device rejects one, which
   * is then clipped to the target; undefined until the probe answers (`testViewportOutsideTarget`)
   */
  readonly viewportOutsideTarget: boolean | undefined;
  /** The index buffer of quad items, shared by all (`quad-indices.ts`) */
  readonly quadIndices: QuadIndices<GPUBuffer>;
  /** The index buffer of line items, shared by all */
  readonly lineIndices: QuadIndices<GPUBuffer>;
  /** The index buffer of the items of another pattern (a tube grid's), shared by all */
  readonly patternIndices: (items: ItemIndexPattern) => QuadIndices<GPUBuffer>;
  /** Textures shared by render items, as WebGL's `resources.sharedTextures` */
  readonly sharedTextures: SharedTextures;
  /**
   * Records the draws of `draw` into a render bundle for the open pass's target, instead of the pass; undefined when
   * the draws can't be replayed from one (a clear between them, a pipeline still compiling, the viewport, scissor or
   * stencil reference changing between them): the caller draws them directly then
   */
  recordRenderBundle: (draw: () => void) => GPURenderBundle | undefined;
  /** Replays `bundles` in the open pass, with the pass's viewport, scissor and stencil reference */
  executeRenderBundles: (bundles: readonly GPURenderBundle[]) => void;
  /**
   * Reads the drawing buffer, rows top to bottom; ends the open pass and submits pending commands. With a canvas, call it
   * in the task that rendered the frame (the canvas texture changes per frame).
   */
  readDrawingBuffer: () => Promise<ImageData>;
  /**
   * The drawing buffer's values, rgba, rows top to bottom, as `readDrawingBuffer`: in the extended range
   * (`setDisplayRange`) the values above 1 kept, in 0..1 otherwise
   */
  readDrawingBufferData: () => Promise<{ array: Float32Array; width: number; height: number }>;
  /** Submits the recorded commands now (otherwise at the end of the task); the browser presents the canvas texture */
  present: () => void;
  /** Returns and clears device and shader compilation errors */
  takeErrors: () => string[];
  setDrawingBufferSize: (width: number, height: number) => void;
}

/**
 * Bytes of a page of `WebGPUDrawContext.geometryPages`: many objects' geometry in one buffer, few pages for typical
 * scenes; ranges beyond a quarter get a buffer of their own
 */
const GeometryPageSize = 32 * 1024 * 1024;

/** Bytes of a page of `WebGPUDrawContext.dataPages`, bound whole as storage (at most the binding size limit) */
const DataPageSize = 32 * 1024 * 1024;

/** Bytes of a page of `WebGPUDrawContext.uniformPages`: the blocks of thousands of objects */
const UniformPageSize = 8 * 1024 * 1024;

/** Features used where available, see `capabilities` */
const OptionalFeatures: GPUFeatureName[] = [
  'float32-filterable',
  'float32-blendable',
  'depth-clip-control',
  'depth32float-stencil8',
  // GPU timer
  'timestamp-query',
  // indirect draws of instance ranges (GPU culling of merged render objects)
  'indirect-first-instance',
  // 64-bit atomic min and max (`atomicStoreMax` on `atomic<vec2u>`), not in the WebGPU types yet
  'atomic-vec2u-min-max' as GPUFeatureName,
];

/** Image bitmap of `source` with the raw pixel values, as WebGL uploads with `UNPACK_COLORSPACE_CONVERSION_WEBGL` `NONE` */
async function decodeImageBitmap(source: string | File | Promise<Blob>): Promise<ImageBitmap> {
  const options: ImageBitmapOptions = { colorSpaceConversion: 'none', premultiplyAlpha: 'none' };
  if (typeof source === 'string') return createImageBitmap(await decodeImage(source), options);
  return createImageBitmap(await source, options);
}

export function isWebGPUContext(ctx: GraphicsContext): ctx is WebGPUContext {
  return ctx.capabilities.backend === 'webgpu';
}

/**
 * Limits of a device: the maxima of its adapter (`adapter`), or the core defaults of the spec (`core`, the minimum
 * spec)
 */
export type WebGPULimits = 'adapter' | 'core';

/** Optional features of a device: those of `OptionalFeatures` its adapter has (`optional`), or none (the minimum spec) */
export type WebGPUFeatures = 'optional' | 'none';

/**
 * Every `max*` limit of `adapter` at its value; alignment limits (`min*`) keep their defaults (smaller is "better"
 * there, and the uniform ring assumes 256 bytes)
 */
export function getAdapterMaxLimits(adapter: Pick<GPUAdapter, 'limits'>): Record<string, number> {
  const limits: Record<string, number> = {};
  // limits are getters of the prototype in browsers
  for (const key in adapter.limits) {
    const value = (adapter.limits as unknown as Record<string, unknown>)[key];
    if (key.startsWith('max') && typeof value === 'number') limits[key] = value;
  }
  return limits;
}

/**
 * The device of an adapter of `gpu` (by default the browser's `navigator.gpu`, e.g. Dawn's in Node.js); `undefined`
 * where the adapter lacks one of `requiredFeatures`, or is a fallback (software) adapter and `rejectFallbackAdapter` is
 * set (callers fall back, e.g. to WebGL)
 */
export async function requestWebGPUDevice(
  powerPreference: 'default' | 'high-performance' | 'low-power' = 'high-performance',
  gpu: GPU | undefined = typeof navigator === 'undefined' ? undefined : navigator.gpu,
  limits: WebGPULimits = 'adapter',
  features: WebGPUFeatures = 'optional',
  requiredFeatures: readonly GPUFeatureName[] = [],
  rejectFallbackAdapter = false,
): Promise<GPUDevice | undefined> {
  if (!gpu) return;
  const adapter = await gpu.requestAdapter(powerPreference === 'default' ? undefined : { powerPreference });
  if (!adapter) return;
  // `isFallbackAdapter` on the adapter itself in older browsers
  if (
    rejectFallbackAdapter &&
    (adapter.info?.isFallbackAdapter || (adapter as { isFallbackAdapter?: boolean }).isFallbackAdapter)
  ) {
    if (isDebugMode) console.log('WebGPU adapter is a fallback adapter');
    return;
  }
  const lacking = requiredFeatures.filter((f) => !adapter.features.has(f));
  if (lacking.length) {
    if (isDebugMode) console.log(`WebGPU adapter without required features: ${lacking.join(', ')}`);
    return;
  }
  const optional = features === 'optional' ? OptionalFeatures.filter((f) => adapter.features.has(f)) : [];
  const requiredLimits = limits === 'adapter' ? getAdapterMaxLimits(adapter) : undefined;
  try {
    return await adapter.requestDevice({
      requiredFeatures: [...new Set([...requiredFeatures, ...optional])],
      requiredLimits,
    });
  } catch (e) {
    // e.g. the D3D12 shader compiler failing to load; callers fall back (other backends)
    console.warn('WebGPU device request failed:', e);
    return undefined;
  }
}

/** The properties of a WebGPU info object (getters of its prototype) as a plain object, for logging */
function toPlainObject(o: object | undefined) {
  const plain: Record<string, unknown> = {};
  for (const key in o) plain[key] = (o as Record<string, unknown>)[key];
  return plain;
}

type Rect = { x: number; y: number; width: number; height: number };

/**
 * WebGPU graphics context. The drawing buffer is the canvas texture of the current frame (the preferred canvas format,
 * see `getCanvasFormat`, with a `depth24plus-stencil8` attachment), or an offscreen `rgba8unorm` texture without canvas. Recorded commands are submitted at the
 * end of the task that recorded them, as WebGL flushes implicitly.
 */
export interface WebGPUContextOptions {
  width: number;
  height: number;
  canvas?: HTMLCanvasElement;
  pixelScale?: number;
  /**
   * Unported programs are reported as supported and using them throws a `WebGPUUnsupportedError`, instead of passes
   * falling back and render items drawing nothing (with a warning)
   */
  strict?: boolean;
  /** Requests a device for a new context replacing a lost one (`recreate`); without it a lost context is not replaced */
  requestDevice?: () => Promise<GPUDevice | undefined>;
  /**
   * The context owns its device (requested for it): `destroy` destroys it, and contexts replacing it (`recreate`) own
   * theirs; not for a device shared with others (e.g. tests creating contexts on one device)
   */
  ownsDevice?: boolean;
  /** The bytes a data page binding may span, at most the device's `maxStorageBufferBindingSize` (lower in tests) */
  maxDataBindingSize?: number;
  /** Whether draws may be recorded into render bundles, instead of probing the device (`testBundleDraws`); for tests */
  drawsInBundles?: boolean;
  /**
   * Whether draws writing `frag_depth` may be recorded into render bundles, instead of probing the device
   * (`testBundleFragDepth`); for tests
   */
  fragDepthInBundles?: boolean;
  /**
   * Whether viewports partly outside the target may be set as given, instead of probing the device
   * (`testViewportOutsideTarget`); for tests
   */
  viewportOutsideTarget?: boolean;
}

/** The least time between reports of out-of-memory errors (`GraphicsResources.outOfMemory`) */
const OutOfMemoryReportMs = 5000;

export function createWebGPUContext(device: GPUDevice, options: WebGPUContextOptions): WebGPUContext {
  /** the options of the context, where `destroy`'s parameter shadows `options` */
  const contextOptions = options;
  let destroyed = false;
  /** pending errors until `takeErrors`, the oldest are dropped when nobody takes them */
  const errors: string[] = [];
  const onError = (message: string) => {
    if (isDebugMode) console.error(message);
    if (errors.length >= 100) errors.shift();
    errors.push(message);
  };
  const contextLost = new Subject<now.Timestamp>();
  const outOfMemory = new Subject<string>();
  /** when out-of-memory errors were last reported, see `OutOfMemoryReportMs` */
  let outOfMemoryReported = -Infinity;
  let isContextLost = false;
  /** the device destroyed on purpose (`release`): its loss is expected */
  let released = false;
  const setContextLost = () => {
    if (isContextLost) return;
    isContextLost = true;
    contextLost.next(now());
  };

  /**
   * Removes the context's error listener from its device: the device can outlive the context (Dawn's Node.js bindings
   * keep it by a handle of their own, also destroyed), and the listener's scope is the whole context, its resources
   * and their memory (in RAM on a software adapter: a test run's contexts held to the end)
   */
  let detachDevice: (() => void) | undefined;
  function attachDevice(d: GPUDevice) {
    const onUncapturedError = (e: Event) => {
      const { error } = e as GPUUncapturedErrorEvent;
      onError(`WebGPU error: ${error.message}`);
      // one allocation failing is usually followed by many: reported once in a while
      if (typeof GPUOutOfMemoryError !== 'undefined' && error instanceof GPUOutOfMemoryError) {
        const time = now();
        if (time - outOfMemoryReported < OutOfMemoryReportMs) return;
        outOfMemoryReported = time;
        outOfMemory.next(`Not enough GPU memory: ${error.message}`);
      }
    };
    d.addEventListener('uncapturederror', onUncapturedError);
    detachDevice = () => d.removeEventListener('uncapturederror', onUncapturedError);
    d.lost.then((info) => {
      // losses of replaced devices and of destroyed contexts are expected
      if (d !== device || destroyed) return;
      if (!released) onError(`WebGPU device lost (${info.reason}): ${info.message}`);
      setContextLost();
    });
  }
  attachDevice(device);

  const canvasContext = options.canvas?.getContext('webgpu') as GPUCanvasContext | null | undefined;
  /** the drawing buffer's format in the standard range: the canvas's, or the offscreen buffer's */
  const standardFormat: GPUTextureFormat = canvasContext ? getCanvasFormat() : 'rgba8unorm';
  /** the drawing buffer's range in effect (`setDisplayRange`) */
  let displayRange: DisplayRange = 'standard';
  /** the drawing buffer's format: half-float in the extended range (`setDisplayRange`) */
  let drawingBufferFormat: GPUTextureFormat = standardFormat;
  const describeDrawingBuffer = (format: GPUTextureFormat): WebGPUTargetDescriptor => ({
    key: getTargetKey([format], DepthStencilFormat),
    colorFormats: [format],
    depthFormat: DepthStencilFormat,
    hasStencil: true,
  });
  /** The drawing buffer's formats, the canvas' (and the zero-size buffer's) or the offscreen buffer's */
  let drawingBufferTarget: WebGPUTargetDescriptor = describeDrawingBuffer(drawingBufferFormat);
  let canvasConfigured = false;
  /**
   * Configures the canvas context for the current device once the canvas has a size: Firefox validates the size in
   * `configure` (zero-sized canvases fail, e.g. before the page is laid out), Chrome when the frame's texture is taken.
   * In the extended range, standard again where the browser does not confirm it (`getConfiguration`: an unknown
   * `toneMapping` ignored, the half-float canvas then clamped as a standard one)
   */
  function configureCanvas() {
    canvasConfigured = false;
    if (!canvasContext || !options.canvas || options.canvas.width === 0 || options.canvas.height === 0) return;
    const configure = () =>
      canvasContext.configure({
        device,
        format: drawingBufferFormat,
        usage: TextureUsage.RENDER_ATTACHMENT | TextureUsage.COPY_SRC | TextureUsage.COPY_DST,
        alphaMode: 'premultiplied',
        ...(displayRange === 'extended' ? { toneMapping: { mode: 'extended' as const } } : {}),
      });
    configure();
    if (displayRange === 'extended' && canvasContext.getConfiguration?.()?.toneMapping?.mode !== 'extended') {
      useDisplayRange('standard');
      configure();
    }
    canvasConfigured = true;
  }

  /** The drawing buffer of `range` from the next frame: its format, the buffers of the old one released */
  function useDisplayRange(range: DisplayRange) {
    displayRange = range;
    drawingBufferFormat = range === 'extended' ? 'rgba16float' : standardFormat;
    drawingBufferTarget = describeDrawingBuffer(drawingBufferFormat);
    if (drawingBuffer && !canvasContext) {
      release(drawingBuffer.color);
      release(drawingBuffer.depth);
    }
    // a canvas's texture is the next frame's (`getCurrentTexture`); its depth kept where the size is
    if (!canvasContext) drawingBuffer = undefined;
    zeroSizeBuffer?.color.destroy();
    zeroSizeBuffer?.depth.destroy();
    zeroSizeBuffer = undefined;
    preservedColor?.destroy();
    preservedColor = undefined;
    canvasDrawn = undefined;
  }
  configureCanvas();
  /** drawn into while the canvas has no size (nothing to show) */
  let zeroSizeBuffer: { color: GPUTexture; depth: GPUTexture; target: PassTarget } | undefined;

  const stats = createGraphicsStats();
  const pending = createPendingWork();

  /**
   * Whether passes are recorded into render bundles at all: not where a bundle loses draws (`testBundleDraws`, Safari);
   * unknown, and so not recorded, until the probe answers
   */
  let drawsInBundles = options.drawsInBundles;
  if (drawsInBundles === undefined) {
    pending.track(
      testBundleDraws(device).then((kept) => {
        drawsInBundles = kept;
        if (!kept && isDebugMode) console.log('WebGPU: passes are not recorded into render bundles');
      }),
      'render bundle draws probe',
    );
  }
  /**
   * Whether draws writing `frag_depth` may be recorded into render bundles: not where they lose their depth there
   * (`testBundleFragDepth`, Safari); unknown, and so not recorded, until the probe answers
   */
  let fragDepthInBundles = options.fragDepthInBundles;
  if (fragDepthInBundles === undefined) {
    pending.track(
      testBundleFragDepth(device).then((kept) => {
        fragDepthInBundles = kept;
        if (!kept && isDebugMode) console.log('WebGPU: draws writing frag_depth are not recorded into render bundles');
      }),
      'render bundle frag_depth probe',
    );
  }
  /**
   * Whether a viewport partly outside the target is set as given (cropped, as in WebGL): not where the device rejects
   * it (`testViewportOutsideTarget`, Safari), there it is clipped to the target (squashed into it, but its pass drawn);
   * clipped until the probe answers, and beyond the spec's bounds (`toTargetViewport`). Canvas3D crops its frame itself
   * (`Camera.Crop`), so this is a guard
   */
  let viewportOutsideTarget = options.viewportOutsideTarget;
  if (viewportOutsideTarget === undefined) {
    pending.track(
      testViewportOutsideTarget(device).then((taken) => {
        viewportOutsideTarget = taken;
        if (!taken && isDebugMode) console.log('WebGPU: viewports outside the target are clipped to it');
      }),
      'viewport outside the target probe',
    );
  }
  let loggedClippedViewport = false;
  /** the spec's bounds of `setViewport` (2 × `maxTextureDimension2D` either way, its size at most one) */
  const maxViewportSize = device.limits.maxTextureDimension2D;
  const maxViewportRange = 2 * maxViewportSize;
  /**
   * the viewport as set: as given where the device takes one outside the target and the spec's bounds hold (an
   * oversized one, e.g. a frame in stereo, would invalidate the pass everywhere), else clipped to the target
   */
  function toTargetViewport(rect: Rect, target: PassTarget): Rect {
    if (
      viewportOutsideTarget === true &&
      rect.x >= -maxViewportRange &&
      rect.y >= -maxViewportRange &&
      rect.width <= maxViewportSize &&
      rect.height <= maxViewportSize &&
      rect.x + rect.width <= maxViewportRange - 1 &&
      rect.y + rect.height <= maxViewportRange - 1
    ) {
      return rect;
    }
    const x0 = Math.min(Math.max(rect.x, 0), target.width);
    const y0 = Math.min(Math.max(rect.y, 0), target.height);
    const x1 = Math.min(Math.max(rect.x + rect.width, 0), target.width);
    const y1 = Math.min(Math.max(rect.y + rect.height, 0), target.height);
    if (x0 === rect.x && y0 === rect.y && x1 === rect.x + rect.width && y1 === rect.y + rect.height) return rect;
    if (isDebugMode && !loggedClippedViewport) {
      loggedClippedViewport = true;
      console.log(
        `WebGPU: viewport ${rect.x},${rect.y},${rect.width},${rect.height} outside the ${target.width}x${target.height} target clipped to it`,
      );
    }
    return { x: x0, y: y0, width: x1 - x0, height: y1 - y0 };
  }

  /** per program, whether its fragment stage writes `frag_depth` */
  const writesFragDepth = new WeakMap<WebGPUProgram, boolean>();
  function isWritingFragDepth(program: WebGPUProgram) {
    let writes = writesFragDepth.get(program);
    if (writes === undefined) writesFragDepth.set(program, (writes = program.code.includes('@builtin(frag_depth)')));
    return writes;
  }
  const timerSource = createWebGPUTimerSource(device);
  /** the timer keeps its source, which changes with the device */
  const timerSourceRef: TimerSource | undefined = timerSource && {
    begin: () => timerSource?.begin() ?? -1,
    end: () => timerSource?.end(),
    poll: () => timerSource?.poll() ?? [],
    clear: () => timerSource?.clear(),
  };
  const timer = createGraphicsTimer(timerSourceRef, stats);
  /** bytes of the live resources, see `resources.getByteCounts` */
  const byteCounts = createWebGPUByteCounts();
  const ring = createUniformRing(device, byteCounts, stats);
  const globalRing = createUniformRing(device, byteCounts, stats);
  const samplers = {} as { [k in WgslSampler]: GPUSampler };
  function createSamplers() {
    const sampler = (filter: GPUFilterMode, mipmapFilter: GPUMipmapFilterMode = 'nearest') =>
      device.createSampler({ magFilter: filter, minFilter: filter, mipmapFilter });
    samplers.sNearest = sampler('nearest');
    samplers.sLinear = sampler('linear');
    samplers.sLinearMipmap = sampler('linear', 'linear');
  }
  createSamplers();

  // drawing buffer

  let drawingBuffer: { color: GPUTexture; depth: GPUTexture; target: PassTarget } | undefined;
  /** `setPreserveDrawingBuffer`: the canvas's image, copied into each frame's new texture */
  let preserveDrawingBuffer = false;
  let preservedColor: GPUTexture | undefined;
  /**
   * the canvas's texture where the commands not submitted yet draw into it: what a submit saves. It expires when its
   * task ends, and a submission naming an expired one is dropped whole: so not known by a timer, which may run late, but
   * by the commands, which are submitted in the task
   */
  let canvasDrawn: GPUTexture | undefined;
  let drawingBufferWidth = options.width;
  let drawingBufferHeight = options.height;
  let pixelScale = options.pixelScale ?? 1;

  function createDrawingBufferTarget(color: GPUTexture, depth: GPUTexture): PassTarget {
    return {
      key: getTargetKey([color.format], DepthStencilFormat),
      color,
      colorViews: [color.createView()],
      colorFormats: [color.format],
      depthView: depth.createView(),
      depthFormat: DepthStencilFormat,
      hasStencil: true,
      width: color.width,
      height: color.height,
    };
  }

  function createDepthTexture(width: number, height: number) {
    return device.createTexture({
      size: { width, height },
      format: DepthStencilFormat,
      usage: TextureUsage.RENDER_ATTACHMENT,
      label: 'drawing buffer depth',
    });
  }

  /** A 1×1 target for frames while the canvas has no size */
  function getZeroSizeBuffer() {
    if (!zeroSizeBuffer) {
      const size = { width: 1, height: 1 };
      const color = device.createTexture({
        size,
        format: drawingBufferFormat,
        usage: TextureUsage.RENDER_ATTACHMENT | TextureUsage.COPY_SRC | TextureUsage.TEXTURE_BINDING,
        label: 'zero size drawing buffer',
      });
      const depth = createDepthTexture(1, 1);
      zeroSizeBuffer = { color, depth, target: createDrawingBufferTarget(color, depth) };
    }
    return zeroSizeBuffer;
  }

  /** Into a new canvas texture, in a submit of its own: the current encoder may hold an open pass */
  function restorePreservedColor(color: GPUTexture) {
    if (!preservedColor || preservedColor.width !== color.width || preservedColor.height !== color.height) return;
    const encoder = device.createCommandEncoder();
    encoder.copyTextureToTexture({ texture: preservedColor }, { texture: color }, [color.width, color.height]);
    device.queue.submit([encoder.finish()]);
  }

  /** Commands drawing into `target` were recorded (a pass begun, a host's draw) */
  function markCanvasDrawn(target: PassTarget) {
    if (canvasContext && target.color && target.color === drawingBuffer?.color) canvasDrawn = target.color;
  }

  /** Before `encoder` is submitted: the canvas's image copied where the encoder draws into it */
  function savePreservedColor(encoder: GPUCommandEncoder) {
    const color = canvasDrawn;
    canvasDrawn = undefined;
    if (!color || !preserveDrawingBuffer) return;
    if (preservedColor && (preservedColor.width !== color.width || preservedColor.height !== color.height)) {
      preservedColor.destroy();
      preservedColor = undefined;
    }
    preservedColor ??= device.createTexture({
      size: [color.width, color.height],
      format: drawingBufferFormat,
      usage: TextureUsage.COPY_SRC | TextureUsage.COPY_DST,
      label: 'preserved drawing buffer',
    });
    encoder.copyTextureToTexture({ texture: color }, { texture: preservedColor }, [color.width, color.height]);
  }

  /** The canvas texture of the current frame, or an offscreen texture without canvas */
  function getDrawingBuffer() {
    if (canvasContext) {
      // a canvas resized to zero after it was configured has no texture either
      if (options.canvas && (options.canvas.width === 0 || options.canvas.height === 0)) return getZeroSizeBuffer();
      if (!canvasConfigured) configureCanvas();
      if (!canvasConfigured) return getZeroSizeBuffer();
      // a new texture per frame, presented when the task that rendered into it ends
      const color = canvasContext.getCurrentTexture();
      if (drawingBuffer?.color !== color) {
        if (preserveDrawingBuffer) restorePreservedColor(color);
        let depth = drawingBuffer?.depth;
        if (!depth || depth.width !== color.width || depth.height !== color.height) {
          if (depth) release(depth);
          depth = createDepthTexture(color.width, color.height);
        }
        drawingBuffer = { color, depth, target: createDrawingBufferTarget(color, depth) };
      }
      return drawingBuffer;
    }
    if (!drawingBuffer) {
      const size = { width: Math.max(1, drawingBufferWidth), height: Math.max(1, drawingBufferHeight) };
      const color = device.createTexture({
        size,
        format: drawingBufferFormat,
        usage: TextureUsage.RENDER_ATTACHMENT | TextureUsage.COPY_SRC | TextureUsage.TEXTURE_BINDING,
        label: 'drawing buffer',
      });
      const depth = device.createTexture({
        size,
        format: DepthStencilFormat,
        usage: TextureUsage.RENDER_ATTACHMENT,
        label: 'drawing buffer depth',
      });
      drawingBuffer = {
        color,
        depth,
        target: {
          key: drawingBufferTarget.key,
          colorViews: [color.createView()],
          colorFormats: [drawingBufferFormat],
          depthView: depth.createView(),
          depthFormat: DepthStencilFormat,
          hasStencil: true,
          ...size,
        },
      };
    }
    return drawingBuffer;
  }

  function describeAttachmentSet(
    set: WebGPUAttachmentSet,
    types?: ReadonlyMap<number, RenderTargetType>,
  ): WebGPUTargetDescriptor {
    const colorFormats = set.getColorAttachments().map((c) => {
      if (!c) throw new Error('color attachment of the target is missing');
      const type = c.ref.kind === 'texture' ? types?.get(c.ref.id) : undefined;
      return type ? retypedFormat(c.format, type) : c.format;
    });
    const depth = set.getDepthAttachment();
    return {
      key: getTargetKey(colorFormats, depth?.format),
      colorFormats,
      depthFormat: depth?.format,
      hasStencil: !!depth?.hasStencil,
    };
  }

  /** Depth and stencil of a read-only depth attachment are not cleared, see `RenderPassOptions.depthReadOnly` */
  function checkReadOnlyClear(values: ClearValues) {
    if (passTarget?.depthReadOnly && (values.depth !== undefined || values.stencil !== undefined)) {
      throw new Error('clearing the depth or stencil of a render pass with a read-only depth attachment');
    }
  }

  function describeTarget(target: RenderPassTarget, options?: DescribeTargetOptions): WebGPUTargetDescriptor {
    const descriptor = describeWritableTarget(target, options?.types);
    return options?.depthReadOnly ? withDepthReadOnly(descriptor) : descriptor;
  }

  function describeWritableTarget(
    passTo: RenderPassTarget,
    types?: ReadonlyMap<number, RenderTargetType>,
  ): WebGPUTargetDescriptor {
    if (passTo === 'drawing-buffer') return drawingBufferTarget;
    const target = isRenderPassAttachments(passTo) ? (passTo as GPURenderPassAttachments).getBackendTarget() : passTo;
    if ('attachments' in target && drawTargets.has(target)) return drawingBufferTarget;
    const set = 'attachments' in target ? (target.attachments as GPURenderPassAttachments).getBackendTarget() : target;
    if (isWebGPUAttachmentSet(set)) return describeAttachmentSet(set, types);
    throw new Error('expected WebGPU render pass attachments or a render target');
  }

  /**
   * The pass target of each attachment set, made again where its attachments (`version`), their views (storage
   * recreated) or its size changed: a pass into a set makes none (and its descriptor is kept, `getPassDescriptor`)
   */
  const attachmentSetTargets = new WeakMap<
    WebGPUAttachmentSet,
    { version: number; colors: WebGPUAttachment[]; depth?: WebGPUAttachment; target: PassTarget }
  >();
  function isAttachmentSetTargetCurrent(c: {
    colors: WebGPUAttachment[];
    depth?: WebGPUAttachment;
    target: PassTarget;
  }) {
    const { target } = c;
    for (let i = 0, il = c.colors.length; i < il; ++i) {
      if (c.colors[i].getAttachmentView() !== target.colorViews[i]) return false;
    }
    if (c.depth && c.depth.getAttachmentView() !== target.depthView) return false;
    const first = c.colors[0] ?? c.depth;
    return !!first && first.getWidth() === target.width && first.getHeight() === target.height;
  }

  function getAttachmentSetTarget(set: WebGPUAttachmentSet): PassTarget {
    const cached = attachmentSetTargets.get(set);
    if (cached && cached.version === set.version && isAttachmentSetTargetCurrent(cached)) return cached.target;
    const colors = set.getColorAttachments();
    const depth = set.getDepthAttachment();
    const first = colors[0] ?? depth;
    if (!first) throw new Error('render pass without attachments');
    const colorViews: GPUTextureView[] = [];
    for (let i = 0; i < colors.length; ++i) {
      const view = colors[i]?.getAttachmentView();
      if (!view) throw new Error(`color attachment ${i} of the render pass is missing or undefined`);
      colorViews.push(view);
    }
    const colorFormats = colors.map((c) => c!.format);
    const target: PassTarget = {
      key: getTargetKey(colorFormats, depth?.format),
      color: colors[0]?.getGPUTexture(),
      colorViews,
      colorDepthSlices: colors.map((c) => c!.depthSlice),
      colorFormats,
      depthView: depth?.getAttachmentView(),
      depthFormat: depth?.format,
      hasStencil: !!depth?.hasStencil,
      width: first.getWidth(),
      height: first.getHeight(),
    };
    attachmentSetTargets.set(set, {
      version: set.version,
      colors: colors as WebGPUAttachment[],
      depth,
      target,
    });
    return target;
  }

  /** render targets of the drawing buffer, see `createDrawTarget` */
  const drawTargets = new WeakSet<RenderTarget>();
  /** the color textures of render targets from outside, see `wrapTarget` (read by `readRenderTarget`) */
  const outsideColors = new WeakMap<RenderTarget, GPUTexture>();

  function getDrawingBufferTarget() {
    return getDrawingBuffer().target;
  }

  function getPassTarget(passTo: RenderPassTarget): PassTarget {
    if (passTo === 'drawing-buffer') return getDrawingBufferTarget();
    const target = isRenderPassAttachments(passTo) ? (passTo as GPURenderPassAttachments).getBackendTarget() : passTo;
    if ('attachments' in target && drawTargets.has(target)) return getDrawingBufferTarget();
    const set = 'attachments' in target ? (target.attachments as GPURenderPassAttachments).getBackendTarget() : target;
    if (isWebGPUAttachmentSet(set)) return getAttachmentSetTarget(set);
    throw new Error('expected WebGPU render pass attachments or a render target');
  }

  /** Rows of a 2d texture (or of the rectangle with a top-left origin), tightly packed, top to bottom */
  async function readGPUTexture(
    texture: GPUTexture,
    bytesPerTexel: number,
    rect = { x: 0, y: 0, width: texture.width, height: texture.height },
  ) {
    checkNotCallerFrame('a texture read');
    // used again after a frame in a caller's encoder: that encoder submitted (`FrameScopeOptions`), what waited for it
    // run (a read of that frame's maps then)
    callerSubmitted();
    submit();
    const { width, height } = rect;
    const rowSize = width * bytesPerTexel;
    const bytesPerRow = Math.ceil(rowSize / 256) * 256;
    const size = bytesPerRow * height;
    const buffer = device.createBuffer({ size, usage: BufferUsage.COPY_DST | BufferUsage.MAP_READ });
    // the staging buffer of the read, as WebGL's pixel pack buffers
    byteCounts.pixelPack += size;
    stats.resourceCounts.pixelPack += 1;
    try {
      const encoder = device.createCommandEncoder();
      encoder.copyTextureToBuffer(
        { texture, origin: { x: rect.x, y: rect.y } },
        { buffer, bytesPerRow },
        { width, height },
      );
      device.queue.submit([encoder.finish()]);
      await buffer.mapAsync(MapMode.READ);
      const src = new Uint8Array(buffer.getMappedRange());
      const out = new Uint8Array(rowSize * height);
      for (let y = 0; y < height; ++y) out.set(src.subarray(y * bytesPerRow, y * bytesPerRow + rowSize), y * rowSize);
      buffer.unmap();
      return out;
    } finally {
      buffer.destroy();
      byteCounts.pixelPack -= size;
      stats.resourceCounts.pixelPack -= 1;
    }
  }

  /** texture formats of the `TextureReader` formats, four bytes per texel */
  const ReaderFormats: { [F in TextureReadFormat]: GPUTextureFormat } = { rgba8: 'rgba8unorm', r32f: 'r32float' };

  /** what the context's texture readers use (`createWebGPUTextureReader`) */
  const textureReadContext: WebGPUTextureReadContext = {
    device,
    encode: (commands) => encode(commands),
    submit: () => submit(),
    afterSubmit: (work) => afterSubmit(work),
    getTexture: (texture, format) => {
      const t = asWebGPUTexture(texture);
      const gpuTexture = t.getGPUTexture();
      if (!gpuTexture) throw new Error('texture without storage');
      if (t.format !== ReaderFormats[format]) notSupported(`reading textures of format '${t.format}' as '${format}'`);
      return gpuTexture;
    },
    countStaging: (bytes, buffers) => {
      byteCounts.pixelPack += bytes;
      stats.resourceCounts.pixelPack += buffers;
    },
  };

  /** bytes per texel and its channels, of formats `readTextureData` reads */
  const ReadableFormats: { [k: string]: { bytes: number; channels: number; type: 'ubyte' | 'float' | 'half' } } = {
    r8unorm: { bytes: 1, channels: 1, type: 'ubyte' },
    rg8unorm: { bytes: 2, channels: 2, type: 'ubyte' },
    rgba8unorm: { bytes: 4, channels: 4, type: 'ubyte' },
    r32float: { bytes: 4, channels: 1, type: 'float' },
    rg32float: { bytes: 8, channels: 2, type: 'float' },
    rgba32float: { bytes: 16, channels: 4, type: 'float' },
    r16float: { bytes: 2, channels: 1, type: 'half' },
    rgba16float: { bytes: 8, channels: 4, type: 'half' },
  };

  // passes

  let commandEncoder: GPUCommandEncoder | undefined;
  const encode = (commands: (encoder: GPUCommandEncoder) => void) => {
    // copies run outside of passes: they end the open render pass, and the encoder of the open compute pass (the
    // next dispatch continues the compute pass in a new encoder)
    endPassEncoder();
    endComputePassEncoder();
    if (passTarget) timer.passEnd();
    passTarget = undefined;
    commands(getCommandEncoder());
  };
  const pendingReleases: { destroy(): void }[] = [];
  const release: Release = (resource) => {
    if (commandEncoder) {
      pendingReleases.push(resource);
    } else if (awaitingCallerSubmit) {
      afterCallerSubmit.push(() => resource.destroy());
    } else {
      resource.destroy();
      scheduleReclaim();
    }
  };
  /**
   * Dawn frees the memory of destroyed resources when work is submitted after it: without frames (an idle canvas, a
   * released pass target) a destroy keeps the memory until the next one, so an empty submission follows (once per task)
   */
  let reclaimScheduled = false;
  function scheduleReclaim() {
    if (reclaimScheduled) return;
    reclaimScheduled = true;
    setTimeout(() => {
      reclaimScheduled = false;
      if (!destroyed && !isContextLost) device.queue.submit([]);
    }, 0);
  }
  let computePassEncoder: GPUComputePassEncoder | undefined;
  /** label of the open compute pass, the encoder is begun on the first dispatch */
  let computePassLabel: string | undefined;

  function endComputePassEncoder() {
    computePassEncoder?.end();
    computePassEncoder = undefined;
  }

  function getComputePassEncoder() {
    if (computePassLabel === undefined) throw new Error('dispatch outside of a compute pass');
    if (!computePassEncoder) {
      const descriptor: GPUComputePassDescriptor = { label: computePassLabel };
      const timestampWrites = frameScope?.encoder ? undefined : timerSource?.getTimestampWrites();
      if (timestampWrites) descriptor.timestampWrites = timestampWrites;
      computePassEncoder = getCommandEncoder().beginComputePass(descriptor);
    }
    return computePassEncoder;
  }

  function endComputePass() {
    endComputePassEncoder();
    if (computePassLabel !== undefined) timer.passEnd();
    computePassLabel = undefined;
  }

  function beginComputePass(options: { label: string }) {
    endPassEncoder();
    if (passTarget) timer.passEnd();
    passTarget = undefined;
    endComputePass();
    timer.passBegin('compute', options.label);
    computePassLabel = options.label;
  }

  let passEncoder: GPURenderPassEncoder | undefined;
  let passState: PassState | undefined;
  /** the passes' state, rebound to each pass (`beginPassEncoder`) */
  let directPassState: PassState | undefined;
  /** target of the open pass, the encoder is begun on first draw */
  let passTarget: PassTarget | undefined;
  type PassClear = { readonly color?: ClearValues['color']; readonly depth?: number; readonly stencil?: number };
  /** a pass clearing nothing: shared, not made a pass */
  const NoClear: PassClear = {};
  let passClear: PassClear = NoClear;
  /**
   * The descriptor of each target's passes, its attachments' views, load operations and clear values set anew each
   * pass: a stable target (the drawing buffer's) begins its passes without allocating
   */
  const passDescriptors = new WeakMap<
    PassTarget,
    { descriptor: GPURenderPassDescriptor; colors: GPURenderPassColorAttachment[]; clears: GPUColorDict[] }
  >();
  function getPassDescriptor(target: PassTarget) {
    let d = passDescriptors.get(target);
    if (!d) {
      const colors: GPURenderPassColorAttachment[] = [];
      const clears: GPUColorDict[] = [];
      for (let i = 0, il = target.colorViews.length; i < il; ++i) {
        colors.push({ view: target.colorViews[i], loadOp: 'load', storeOp: 'store' });
        clears.push({ r: 0, g: 0, b: 0, a: 0 });
      }
      const descriptor: GPURenderPassDescriptor = { colorAttachments: colors };
      if (target.depthView && target.depthReadOnly) {
        // read in the pass (and bindable as a texture), so neither loaded nor stored
        descriptor.depthStencilAttachment = {
          view: target.depthView,
          depthReadOnly: true,
          stencilReadOnly: target.hasStencil ? true : undefined,
        };
      } else if (target.depthView) {
        descriptor.depthStencilAttachment = {
          view: target.depthView,
          depthLoadOp: 'load',
          depthStoreOp: 'store',
          depthClearValue: 0,
          stencilLoadOp: target.hasStencil ? 'load' : undefined,
          stencilStoreOp: target.hasStencil ? 'store' : undefined,
          stencilClearValue: 0,
        };
      }
      d = { descriptor, colors, clears };
      passDescriptors.set(target, d);
    }
    return d;
  }

  let renderState: RenderState = {};
  let blendConstant: GPUColorDict = { r: 0, g: 0, b: 0, a: 0 };
  let viewport: Rect | undefined;
  let scissor: Rect | undefined;

  /** The open frame scope (`beginFrame`), with the caller's encoder where it gave one (`FrameScopeOptions.encoder`) */
  let frameScope: { encoder?: GPUCommandEncoder } | undefined;
  /**
   * The last frame was recorded into a caller's encoder, not known to be submitted until the context is used again
   * (`FrameScopeOptions.encoder`): what waits for its submit is in `afterCallerSubmit`
   */
  let awaitingCallerSubmit = false;
  /** buffers mapped, resources destroyed and pages reclaimed once the caller's encoder is submitted */
  const afterCallerSubmit: (() => void)[] = [];
  /** The context used again after a frame recorded into a caller's encoder: that encoder is submitted */
  function callerSubmitted() {
    if (!awaitingCallerSubmit) return;
    awaitingCallerSubmit = false;
    for (const work of afterCallerSubmit.splice(0)) work();
  }
  /** Runs `work` once the commands recorded so far are submitted: now, or after a caller's submit of its encoder */
  function afterSubmit(work: () => void) {
    if (frameScope?.encoder) afterCallerSubmit.push(work);
    else work();
  }
  /** Throws inside a caller's frame scope: `operation` would wait for a submit only the caller can make */
  function checkNotCallerFrame(operation: string) {
    if (frameScope?.encoder) {
      throw new Error(
        `${operation} inside a frame scope with a caller's encoder: it could not resolve before its submit`,
      );
    }
  }

  async function waitForGpuCommandsComplete() {
    checkNotCallerFrame('waitForGpuCommandsComplete');
    // as a read: the caller's encoder submitted, its frame's reads mapped, so that waiting for them resolves
    callerSubmitted();
    submit();
    await device.queue.onSubmittedWorkDone();
  }

  function getCommandEncoder() {
    if (frameScope?.encoder) return frameScope.encoder;
    if (!commandEncoder) {
      callerSubmitted();
      commandEncoder = device.createCommandEncoder();
      // WebGL flushes implicitly: submit what the current task recorded (e.g. a frame), before the canvas is presented
      queueMicrotask(submit);
    }
    return commandEncoder;
  }

  function beginPassEncoder(target: PassTarget) {
    const { color, depth, stencil } = passClear;
    const { descriptor, colors, clears } = getPassDescriptor(target);
    for (let i = 0, il = colors.length; i < il; ++i) {
      const a = colors[i];
      a.view = target.colorViews[i];
      a.depthSlice = target.colorDepthSlices?.[i];
      a.loadOp = color ? 'clear' : 'load';
      if (color) {
        const c = clears[i];
        c.r = color[0];
        c.g = color[1];
        c.b = color[2];
        c.a = color[3];
        a.clearValue = c;
      } else {
        a.clearValue = undefined;
      }
    }
    const ds = descriptor.depthStencilAttachment;
    if (ds && target.depthView) {
      ds.view = target.depthView;
      if (!target.depthReadOnly) {
        ds.depthLoadOp = depth !== undefined ? 'clear' : 'load';
        ds.depthClearValue = depth ?? 0;
        if (target.hasStencil) ds.stencilLoadOp = stencil !== undefined ? 'clear' : 'load';
        ds.stencilClearValue = stencil ?? 0;
      }
    }
    passClear = NoClear;
    descriptor.timestampWrites = frameScope?.encoder ? undefined : timerSource?.getTimestampWrites();
    const pass = getCommandEncoder().beginRenderPass(descriptor);
    markCanvasDrawn(target);
    pass.setBlendConstant(blendConstant);
    if (directPassState) directPassState.rebind(pass);
    else directPassState = createPassState(pass);
    passState = directPassState;
    return pass;
  }

  function endPassEncoder() {
    if (passEncoder) flushBundles();
    if (passTarget && !passEncoder && hasClear(passClear)) {
      // a pass with clears only
      passEncoder = beginPassEncoder(passTarget);
    }
    passEncoder?.end();
    passEncoder = undefined;
    passState = undefined;
  }

  function hasClear(c: typeof passClear) {
    return c.color !== undefined || c.depth !== undefined || c.stencil !== undefined;
  }

  function coversTarget(rect: Rect | undefined, target: PassTarget) {
    return (
      !rect ||
      (rect.x <= 0 && rect.y <= 0 && rect.x + rect.width >= target.width && rect.y + rect.height >= target.height)
    );
  }

  const scissorRect: TargetRect = { x: 0, y: 0, width: 0, height: 0 };

  /** Whether the scissor (the target without one) lies inside the viewport (the target without one) */
  function isScissorInViewport(target: PassTarget) {
    const s = scissor ? toTargetScissor(scissor, target) : { x: 0, y: 0, width: target.width, height: target.height };
    const v = viewport
      ? toTargetViewport(viewport, target)
      : { x: 0, y: 0, width: target.width, height: target.height };
    return s.x >= v.x && s.y >= v.y && s.x + s.width <= v.x + v.width && s.y + s.height <= v.y + v.height;
  }

  /** the part of the scissor inside the target (`intersectTargetRect`) */
  function toTargetScissor(rect: Rect, target: PassTarget): TargetRect {
    return intersectTargetRect(scissorRect, rect.x, rect.y, rect.width, rect.height, target.width, target.height);
  }

  /** the render bundle being recorded (`recordRenderBundle`), the draws' state meanwhile */
  type BundleRecording = { state: PassState; failed?: string; token?: RecordingToken };
  let recording: BundleRecording | undefined;
  const failRecording = (reason: string) => {
    if (recording) recording.failed ??= reason;
  };
  /** the draws being captured (`DrawLists.capture`): their state, encoding nothing */
  let capturing: PassState | undefined;

  /**
   * Bundles replayed one after another, executed together before the next command of the pass (`getPassState`, the
   * pass's end, a blend constant): one `executeBundles` for a pass replayed in chunks; `pendingDynamic` the dynamic
   * state they run with (`readDynamicState`). Both reused: a replay allocates nothing
   */
  const pendingBundles: GPURenderBundle[] = [];
  const pendingDynamic = new Float64Array(9);
  const currentDynamic = new Float64Array(9);
  function flushBundles() {
    if (pendingBundles.length === 0) return;
    // the encoder copies the list
    passEncoder!.executeBundles(pendingBundles);
    pendingBundles.length = 0;
    // a bundle leaves the pipeline, bind groups and buffers unset
    passState!.invalidate();
  }
  /** The viewport, scissor (`-Infinity` where unset) and stencil reference into `out` */
  function readDynamicState(out: Float64Array) {
    const v = viewport;
    const s = scissor;
    out[0] = v ? v.x : -Infinity;
    out[1] = v ? v.y : -Infinity;
    out[2] = v ? v.width : -Infinity;
    out[3] = v ? v.height : -Infinity;
    out[4] = s ? s.x : -Infinity;
    out[5] = s ? s.y : -Infinity;
    out[6] = s ? s.width : -Infinity;
    out[7] = s ? s.height : -Infinity;
    out[8] = renderState.stencil?.reference ?? 0;
  }
  function isPendingDynamicState() {
    for (let i = 0; i < 9; ++i) if (currentDynamic[i] !== pendingDynamic[i]) return false;
    return true;
  }

  function getPassState() {
    if (!passTarget) throw new Error('draw outside of a render pass');
    if (!passEncoder) passEncoder = beginPassEncoder(passTarget);
    flushBundles();
    const state = capturing ?? recording?.state ?? passState!;
    const target = passTarget;
    if (viewport) {
      // as given where the device takes it: a viewport partly outside the target is cropped as in WebGL
      const { x, y, width, height } = toTargetViewport(viewport, target);
      state.setViewport(x, y, width, height);
    }
    if (scissor) {
      const r = toTargetScissor(scissor, target);
      state.setScissorRect(r.x, r.y, r.width, r.height);
    } else {
      state.setScissorRect(0, 0, target.width, target.height);
    }
    state.setStencilReference(renderState.stencil?.reference ?? 0);
    return state;
  }

  /** what `collectCompiles` collects, while its plan runs */
  let collecting: CompileJob[] | undefined;
  /** the pipelines compiling in the background, or to compile in idle time (`collectCompiles`), by key per program */
  const compilingPipelines = new WeakMap<WebGPUProgram, Map<string, Compile>>();
  /** pipeline keys whose background compilation failed: created synchronously, which reports the error once */
  const failedPipelines = new WeakMap<WebGPUProgram, Set<string>>();
  /**
   * pipeline keys found invalid (`GPUPipelineError` of reason `validation`): never created, since a draw with an invalid
   * pipeline invalidates the whole command buffer; the program's status an error (`getProgramStatus`), as WebGL's
   */
  const invalidPipelines = new WeakMap<WebGPUProgram, Set<string>>();
  const pipelineErrors = new WeakMap<WebGPUProgram, ProgramError[]>();

  /** The program independent part of a pipeline: render state, pass target formats and draw mode */
  type PipelineConfig = Pick<GPURenderPipelineDescriptor, 'primitive' | 'depthStencil'> & {
    readonly targets: GPUColorTargetState[];
  };
  /** Pipeline configurations by key (render state, target formats, draw mode), shared by the programs */
  const pipelineConfigs = new Map<string, PipelineConfig>();

  /** the runtime programs made while collecting that no frame asked the status of yet: not pending work till then */
  const plannedPrograms = new WeakSet<WebGPUProgram>();
  const trackModule = (program: WebGPUProgram) =>
    void pending.track(program.whenCompiled, `shader module ${program.name}`);

  function onProgramCreated(program: WebGPUProgram) {
    // a runtime program's compile known: the frame after draws with it, or knows it failed (`getProgramStatus`); the
    // others' compiles are their pipelines' (tracked as they are requested)
    if (getRuntimeProgramSources(program.name)) {
      if (collecting) plannedPrograms.add(program);
      else trackModule(program);
    }
    stats.resourceCounts.program += 1;
    // its shader module, holding both stages (programs and modules live as long as the context)
    stats.resourceCounts.shader += 1;
  }

  /**
   * The pipeline of `program` for the current render state and pass target, `undefined` while it compiles. Missing
   * pipelines compile in the background (`createRenderPipelineAsync`, off the GPU process' main thread) and
   * their draws are skipped until ready, so first uses (e.g. the first hover: picking and marking) don't stall frames;
   * the compilation is pending work, `Canvas3D` redraws when it settles and `ImagePass` renders again
   */
  function getPipeline(program: WebGPUProgram, drawMode: DrawMode): GPURenderPipeline | undefined {
    const target = passTarget;
    if (!target) throw new Error('draw outside of a render pass');
    // drawn directly where a render bundle loses the depth it writes
    if (recording && fragDepthInBundles !== true && isWritingFragDepth(program)) {
      recording.failed ??= 'a draw writing frag_depth';
    }
    const pipeline = getPipelineFor(program, drawMode, renderState, target);
    if (!pipeline && isDebugMode) warnSkippedDraw(program, drawMode, target);
    return pipeline;
  }

  /** the pipelines whose skipped draws were warned about (debug mode), until they are ready */
  const warnedSkips = new Set<string>();
  /**
   * Debug mode: a draw skipped while its pipeline compiles, warned once per pipeline (the frame misses it; the canvas
   * draws again once ready, `pending`), and said when it is ready
   */
  function warnSkippedDraw(program: WebGPUProgram, drawMode: DrawMode, target: WebGPUTargetDescriptor) {
    const label = `${program.name} ${program.variant} ${getRenderStateId(renderState)}|${target.key}|${drawMode}`;
    if (warnedSkips.has(label)) return;
    warnedSkips.add(label);
    const start = now();
    console.warn(`WebGPU: draws skipped while their pipeline compiles: ${label}`);
    void pending.whenReady().then(() => {
      if (!warnedSkips.delete(label)) return;
      console.log(`WebGPU: pipeline ready after ${(now() - start).toFixed(0)} ms (skipped draws): ${label}`);
    });
  }

  const itemPrograms = new WeakMap<GraphicsRenderItem | ComputeRenderItem | ProgramItem, WebGPUItemPrograms>();

  const getPipelineKey = (drawMode: DrawMode, state: RenderState, target: WebGPUTargetDescriptor) =>
    `${getRenderStateId(state)}|${target.key}|${drawMode}`;

  function getPipelineFor(
    program: WebGPUProgram,
    drawMode: DrawMode,
    state: RenderState,
    target: WebGPUTargetDescriptor,
  ): GPURenderPipeline | undefined {
    // a module that failed to compile never draws (a runtime program's errors are its status, `getProgramStatus`)
    if (program.errors) return undefined;
    const last = program.lastPipeline;
    if (last && last.state === state && last.target === target && last.drawMode === drawMode) return last.pipeline;
    const key = getPipelineKey(drawMode, state, target);
    const existing = program.pipelines.get(key);
    if (existing) {
      program.lastPipeline = { state, target, drawMode, pipeline: existing };
      return existing;
    }
    let config = pipelineConfigs.get(key);
    if (!config) {
      config = {
        targets: target.colorFormats.map((f) => getColorTargetState(state, f)),
        primitive: getPrimitiveState(state, drawMode),
        depthStencil: target.depthFormat
          ? getDepthStencilState(state, target.depthFormat, target.hasStencil, target.depthReadOnly)
          : undefined,
      };
      pipelineConfigs.set(key, config);
    }
    return requestPipeline(program, key, config);
  }

  /**
   * Pipelines compiling in the background together (timing mode): from the first request while none compiled to the
   * last of them ready, wall time (Dawn compiles on worker threads, in parallel)
   */
  let compileBatch: { start: number; count: number; longest: number; longestLabel: string } | undefined;
  let compilingCount = 0;

  function onPipelineCompiled(label: string, start: number) {
    compilingCount -= 1;
    if (!compileBatch) return;
    const time = now() - start;
    if (time > compileBatch.longest) {
      compileBatch.longest = time;
      compileBatch.longestLabel = label;
    }
    if (compilingCount > 0) return;
    const { count, longest, longestLabel } = compileBatch;
    console.log(
      `Compiled ${count} pipelines in ${(now() - compileBatch.start).toFixed(2)} ms (longest ${longest.toFixed(2)} ms: ${longestLabel})`,
    );
    compileBatch = undefined;
  }

  /** The pipeline of `program` for `config`, `undefined` while it compiles in the background */
  function requestPipeline(program: WebGPUProgram, key: string, config: PipelineConfig) {
    const existing = program.pipelines.get(key);
    if (existing) return existing;
    const descriptor: GPURenderPipelineDescriptor = {
      label: `${program.name} ${program.variant} ${key}`,
      layout: program.pipelineLayout,
      vertex: {
        module: program.module,
        entryPoint: 'vertexMain',
        buffers: [...program.vertexBuffers],
        constants: program.vertexConstants,
      },
      fragment: {
        module: program.module,
        entryPoint: 'fragmentMain',
        targets: config.targets,
        constants: program.fragmentConstants,
      },
      primitive: config.primitive,
      depthStencil: config.depthStencil,
    };
    if (invalidPipelines.get(program)?.has(key)) return undefined;
    if (failedPipelines.get(program)?.has(key)) {
      // not while its module's compile is unknown or failed: the pipeline would be invalid
      if (!program.compiled || program.errors) return undefined;
      const start = isTimingMode ? now() : 0;
      const pipeline = device.createRenderPipeline(descriptor);
      if (isTimingMode)
        console.log(`Created pipeline ${descriptor.label} synchronously in ${(now() - start).toFixed(2)} ms`);
      program.pipelines.set(key, pipeline);
      return pipeline;
    }
    let compiles = compilingPipelines.get(program);
    if (!compiles) compilingPipelines.set(program, (compiles = new Map()));
    let compile = compiles.get(key);
    if (!compile) {
      const forget = () => void compiles.delete(key);
      const begin = () => compilePipeline(program, key, descriptor).finally(forget);
      compile = new Compile(`pipeline ${descriptor.label}`, begin, forget);
      compiles.set(key, compile);
      collecting?.push(compile);
    }
    if (collecting) return undefined;
    // settling requests a redraw, which draws with the pipeline
    compile.need(pending);
    // the draw is skipped: a recording without it would replay without it
    failRecording('a pipeline compiling');
    return undefined;
  }

  /** Compiles a pipeline in the background: `program` has it by `key` once settled, or its failure */
  function compilePipeline(program: WebGPUProgram, key: string, descriptor: GPURenderPipelineDescriptor) {
    const start = now();
    compilingCount += 1;
    if (isTimingMode) {
      if (!compileBatch) compileBatch = { start, count: 0, longest: 0, longestLabel: '' };
      compileBatch.count += 1;
    }
    const pipelineDevice = device;
    return pipelineDevice
      .createRenderPipelineAsync(descriptor)
      .then(
        (p) => {
          // pipelines of a replaced device are gone with it
          if (pipelineDevice === device) program.pipelines.set(key, p);
        },
        (e) => {
          // invalid: never made again; else (an internal error) made synchronously on the next request
          const invalid = (e as { reason?: string } | undefined)?.reason === 'validation';
          const map = invalid ? invalidPipelines : failedPipelines;
          let failed = map.get(program);
          if (!failed) map.set(program, (failed = new Set()));
          failed.add(key);
          if (invalid) {
            let errors = pipelineErrors.get(program);
            if (!errors) pipelineErrors.set(program, (errors = []));
            errors.push({ message: (e as Error)?.message ?? String(e) });
          }
          throw e;
        },
      )
      .finally(() => onPipelineCompiled(descriptor.label!, start));
  }

  /** Advances when one of the shared index buffers is replaced (grown): their ids only increase */
  function getSharedIndicesVersion() {
    let version = drawContext.quadIndices.id + drawContext.lineIndices.id;
    // and the other patterns' (a tube grid's: replaced whenever a longer tube is drawn)
    for (const indices of otherIndices.values()) version += indices.id;
    return version;
  }

  /** `token` for the items drawn; without, the caller replays the bundle only while no item was updated */
  function recordRenderBundle(draw: () => void, token?: RecordingToken): GPURenderBundle | undefined {
    const target = passTarget;
    if (!target) throw new Error('recording a render bundle outside of a render pass');
    if (recording) throw new Error('recording a render bundle while recording one');
    const pass = getPassState();
    const encoder = device.createRenderBundleEncoder({
      colorFormats: [...target.colorFormats],
      depthStencilFormat: target.depthFormat,
      depthReadOnly: !!target.depthReadOnly,
      stencilReadOnly: !!target.depthReadOnly && target.hasStencil,
    });
    const current: BundleRecording = { state: pass, token };
    current.state = createBundlePassState(encoder, pass, (what) => {
      current.failed ??= `the ${what} changing`;
    });
    const arenaReplacements = ring.arenaReplacements;
    const arenaRingReads = ring.arenaRingReads;
    const sharedIndices = getSharedIndicesVersion();
    recording = current;
    try {
      draw();
    } finally {
      recording = undefined;
    }
    // draws recorded before bind the released buffer
    if (ring.arenaReplacements !== arenaReplacements) current.failed ??= 'a uniform arena growing';
    // a block changed after a draw of the submission read it binds its ring snapshot, gone with the submission: drawn
    // directly, recorded again next frame with the block in its slot
    if (ring.arenaRingReads !== arenaRingReads) current.failed ??= 'a uniform block changing mid-submission';
    // likewise the shared indices grown by a later draw (`quad-indices.ts`): drawn directly, recorded again
    // next frame with the grown buffer
    if (getSharedIndicesVersion() !== sharedIndices) {
      current.failed ??= 'the shared indices growing';
    }
    const bundle = encoder.finish();
    return current.failed ? undefined : bundle;
  }

  const captureIds = new WeakMap<object, number>();
  let nextCaptureId = 0;
  const getCaptureId = (o: object) => {
    let id = captureIds.get(o);
    if (id === undefined) captureIds.set(o, (id = nextCaptureId++));
    return id;
  };

  function captureDraws(draw: () => void): string {
    if (!passTarget) throw new Error('capturing draws outside of a render pass');
    if (recording || capturing) throw new Error('capturing draws while recording or capturing');
    const tokens: string[] = [];
    // a state of its own: every draw sets what it binds, whatever the draws before it bound
    capturing = createPassState(createCaptureEncoder(tokens, getCaptureId));
    try {
      draw();
    } finally {
      capturing = undefined;
    }
    return tokens.join(' ');
  }

  /** Recordings a draw list keeps, one per target layout its pass draws into (e.g. the canvas and image passes) */
  const MaxDrawListTargets = 4;

  /**
   * Render bundles of a pass's draws, one per target layout (`PassTarget.key`: formats, read-only depth), each replayed
   * while the pass binds the globals it was recorded with
   */
  function createDrawList(): DrawList {
    type Recording = {
      bundle: GPURenderBundle;
      state: ReturnType<ReturnType<typeof asWebGPUGlobalBindings>['getState']>;
      /** `UniformRing.arenaReplacements` when recorded: a replaced arena buffer may be bound by the bundle */
      arenaReplacements: number;
      /** `token.version` when recorded */
      version: number;
    };
    const token: RecordingToken = { version: 0, epoch: -1 };
    const recordings = new Map<string, Recording>();
    return {
      replay: (globals) => {
        if (!passTarget) return false;
        const recording = recordings.get(passTarget.key);
        if (!recording) return false;
        const state = asWebGPUGlobalBindings(globals).getState();
        const recorded = recording.state;
        if (
          state.buffer !== recorded.buffer ||
          state.offset !== recorded.offset ||
          state.textures !== recorded.textures ||
          recording.arenaReplacements !== ring.arenaReplacements ||
          recording.version !== token.version
        ) {
          recordings.delete(passTarget.key);
          return false;
        }
        token.epoch = ring.epoch;
        executeRenderBundle(recording.bundle);
        return true;
      },
      record: (globals, draw) => {
        const target = passTarget;
        if (!target) throw new Error('recording a draw list outside of a render pass');
        // copied: the bindings update their state in place
        const { buffer, offset, textures } = asWebGPUGlobalBindings(globals).getState();
        const state = { buffer, offset, textures };
        const bundle = recordRenderBundle(draw, token);
        recordings.delete(target.key);
        if (bundle) {
          if (recordings.size >= MaxDrawListTargets) recordings.delete(recordings.keys().next().value!);
          const { arenaReplacements } = ring;
          recordings.set(target.key, { bundle, state, arenaReplacements, version: token.version });
          executeRenderBundle(bundle);
        } else {
          draw();
        }
      },
      reset: () => {
        recordings.clear();
      },
    };
  }

  function executeRenderBundle(bundle: GPURenderBundle) {
    if (recording) throw new Error('replaying render bundles while recording one');
    readDynamicState(currentDynamic);
    // the dynamic state applied (and earlier bundles executed) unless it is the one of the bundles pending
    if (pendingBundles.length === 0 || !isPendingDynamicState()) {
      getPassState();
      pendingDynamic.set(currentDynamic);
    }
    pendingBundles.push(bundle);
  }
  function executeRenderBundles(bundles: readonly GPURenderBundle[]) {
    for (let i = 0, il = bundles.length; i < il; ++i) executeRenderBundle(bundles[i]);
  }

  let submitCount = 0;
  function submit() {
    endPassEncoder();
    endComputePassEncoder();
    // a caller's encoder is the caller's to submit
    if (frameScope?.encoder) return;
    if (!commandEncoder) return;
    savePreservedColor(commandEncoder);
    ring.upload();
    globalRing.upload();
    const afterSubmit = timerSource?.beforeSubmit(commandEncoder);
    device.queue.submit([commandEncoder.finish()]);
    afterSubmit?.();
    commandEncoder = undefined;
    ring.reset();
    globalRing.reset();
    submitCount += 1;
    reclaimPages(false);
    if (pendingReleases.length) {
      for (const r of pendingReleases) r.destroy();
      pendingReleases.length = 0;
      scheduleReclaim();
    }
  }

  const clearDraw = createClearDraw(device, ring);

  const programs = createWebGPUProgramCache(device, onError, onProgramCreated);
  // a runtime program removed (its last use released): its modules, layouts and pipelines dropped with it
  const removeRuntimePrograms = onRuntimeProgramRemoved((name) => {
    const count = programs.deleteName(name);
    stats.resourceCounts.program -= count;
    stats.resourceCounts.shader -= count;
  });

  function getProgramStatus(shaderCode: ShaderCode): ProgramStatus {
    const failure = programs.failureOf(shaderCode.name);
    if (failure !== undefined) return { state: 'error', errors: [{ message: failure }] };
    let any = false;
    let compiling = false;
    for (const program of programs.byName(shaderCode.name)) {
      any = true;
      if (program.errors) return { state: 'error', errors: program.errors };
      const pipelineFailure = pipelineErrors.get(program);
      if (pipelineFailure) return { state: 'error', errors: pipelineFailure };
      if (program.compiled) continue;
      compiling = true;
      if (!collecting && plannedPrograms.delete(program)) trackModule(program);
    }
    if (!any) return ProgramStatusUnused;
    return compiling ? ProgramStatusCompiling : ProgramStatusReady;
  }
  /** per variant, the render items not linked for it */
  const pendingLinks = new Map<ProgramVariant, Set<WebGPULinkable>>(AllProgramVariants.map((v) => [v, new Set()]));
  const linkables: WebGPULinkables = {
    add: (linkable) => {
      for (const pending of pendingLinks.values()) pending.add(linkable);
    },
    delete: (linkable) => {
      for (const pending of pendingLinks.values()) pending.delete(linkable);
    },
  };

  const generateMipmaps = createMipmapGenerator(device);
  const ownTextures = new WeakSet<Texture>();
  const env: WebGPUResourceEnv = {
    device,
    stats,
    byteCounts,
    release,
    encode,
    flush: submit,
    inCallerFrame: () => !!frameScope?.encoder,
    get generateMipmaps() {
      return generateMipmaps;
    },
  };

  const compute = createWebGPUComputeContext({
    device,
    ring,
    stats,
    pending,
    getCollecting: () => collecting,
    release,
    encode,
    flush: submit,
    afterSubmit,
    getSubmitCount: () => submitCount,
    getComputePassEncoder,
    beginComputePass,
    endComputePass,
    onError,
    storageBufferBytes: 0,
    byteCounts,
  });

  const strict = options.strict ?? false;
  const warned = new Set<string>();

  const geometryPages = createBufferPages(device, {
    usage: BufferUsage.VERTEX | BufferUsage.INDEX,
    pageSize: Math.min(GeometryPageSize, device.limits.maxBufferSize),
    label: 'geometry page',
    getSubmitCount: () => submitCount,
    onFree: () => schedulePageReclaim(),
  });
  const dataBindingSize = Math.min(
    device.limits.maxStorageBufferBindingSize,
    contextOptions.maxDataBindingSize ?? Number.POSITIVE_INFINITY,
  );
  const dataPages = createBufferPages(device, {
    usage: BufferUsage.STORAGE,
    pageSize: Math.min(DataPageSize, dataBindingSize),
    label: 'data page',
    getSubmitCount: () => submitCount,
    onFree: () => schedulePageReclaim(),
  });
  const uniformPages = createBufferPages(device, {
    usage: BufferUsage.UNIFORM,
    pageSize: Math.min(UniformPageSize, device.limits.maxBufferSize),
    alignment: device.limits.minUniformBufferOffsetAlignment,
    label: 'uniform page',
    getSubmitCount: () => submitCount,
    onFree: () => schedulePageReclaim(),
  });
  /**
   * The pages' freed ranges reclaimed (and empty pages dropped) after each submission, and once the canvas is idle
   * after a free (no frame follows a removal): else only by a later allocation, its pages kept meanwhile
   */
  const reclaimPages = (idle: boolean) => {
    geometryPages.reclaim(idle);
    dataPages.reclaim(idle);
    uniformPages.reclaim(idle);
  };
  let pageReclaimScheduled = false;
  function schedulePageReclaim() {
    if (pageReclaimScheduled) return;
    pageReclaimScheduled = true;
    setTimeout(() => {
      pageReclaimScheduled = false;
      if (destroyed || isContextLost) return;
      // commands recorded but not submitted may still read a freed range: those wait for their submission (a
      // caller's encoder: `callerSubmitted` reclaims)
      if (awaitingCallerSubmit || frameScope?.encoder) return;
      reclaimPages(!commandEncoder);
      // the memory of the pages dropped is freed on a submission
      scheduleReclaim();
    }, 0);
  }

  /** the shared indices of the other patterns (tube grids), by their names */
  const otherIndices = new Map<string, QuadIndices<GPUBuffer>>();
  function patternIndices(items: ItemIndexPattern) {
    let indices = otherIndices.get(items.name);
    if (!indices) {
      indices = createItemIndices(items);
      otherIndices.set(items.name, indices);
    }
    return indices;
  }

  /** The shared index buffer of the items of `items` (`quad-indices.ts`), a buffer of its own */
  function createItemIndices(items: ItemIndexPattern) {
    return createQuadIndices(
      (indices) => {
        const buffer = device.createBuffer({
          size: indices.byteLength,
          usage: BufferUsage.INDEX | BufferUsage.COPY_DST,
          label: `${items.name} indices`,
        });
        device.queue.writeBuffer(buffer, 0, indices);
        byteCounts.elements += indices.byteLength;
        stats.resourceCounts.elements += 1;
        return buffer;
      },
      (buffer) => {
        byteCounts.elements -= buffer.size;
        stats.resourceCounts.elements -= 1;
        // recorded work may still bind it
        release(buffer);
      },
      device.limits.maxBufferSize,
      items,
    );
  }

  const drawContext: WebGPUDrawContext = {
    byteCounts,
    inCallerFrame: () => !!frameScope?.encoder,
    get generateMipmaps() {
      return generateMipmaps;
    },
    encode,
    flush: submit,
    device,
    programs,
    linkables,
    release,
    ring,
    globalRing,
    geometryPages,
    dataPages,
    dataBindingSize,
    uniformPages,
    samplers,
    stats,
    getPassState,
    get recordingToken() {
      return recording?.token;
    },
    failRecording,
    getPipeline,
    itemPrograms,
    get renderState() {
      return renderState;
    },
    onError,
    strict,
    warnUnsupported: (message: string) => {
      if (warned.has(message)) return;
      warned.add(message);
      console.warn(`${message}, not drawn`);
    },
    sharedTextures: createSharedTextures(
      (spec) => createWebGPUTexture(drawContext, spec.kind, spec.format, spec.dataType, spec.filter),
      (texture) => asWebGPUTexture(texture).version,
    ),
    quadIndices: createItemIndices(QuadItems),
    lineIndices: createItemIndices(LineItems),
    patternIndices,
  };

  // stubs

  // XR with `XRGPUBinding` (sessions with the 'webgpu' feature, an `xrCompatible` adapter): a projection layer, the
  // drawing buffer a view's sub-image (`getViewSubImage`, its viewport with a top-left origin as given), projections
  // of the views with a `[0, 1]` clip depth converted to GL's
  const xr: GraphicsXR = {
    session: undefined,
    changed: new Subject<void>(),
    set: async () => notSupported('XR'),
    end: async () => {},
    isPresenting: () => false,
    getView: () => false,
  };

  const capabilities: GraphicsCapabilities = {
    backend: 'webgpu',
    texture3d: true,
    flatInterpolation: true,
    integerArithmetic: true,
    integerTextures: true,
    mixedAttachmentFormats: true,
    floatTextureLinear: device.features.has('float32-filterable'),
    halfFloatTexture: true,
    halfFloatTextureLinear: true,
    floatRenderTarget: true,
    // blending into float32 targets (wboit, dpoit) needs the feature, as WebGL needs EXT_float_blend
    floatBlend: device.features.has('float32-blendable'),
    halfFloatRenderTarget: true,
    depthTexture: true,
    fragDepth: true,
    multipleRenderTargets: true,
    textureLod: true,
    multiDraw: false,
    clipControl: true,
    depthClamp: device.features.has('depth-clip-control'),
    compute: true,
    indirectInstanceRanges: device.features.has('indirect-first-instance'),
    atomicMinMax64: device.features.has('atomic-vec2u-min-max' as GPUFeatureName),
    parallelCompile: true,
    instanceExpansion: false,
  };

  const attachmentsBackend: RenderPassAttachmentsBackend<WebGPUAttachmentSet> = {
    createTarget: () => {
      const set = createWebGPUAttachmentSet();
      const uncount = countResource(stats, 'framebuffer');
      const destroy = set.destroy;
      set.destroy = () => {
        destroy();
        uncount();
      };
      return set;
    },
    destroyTarget: (set) => set.destroy(),
    attachColor: (set, texture, index, layer) =>
      asWebGPUTexture(texture).attach(set, index as TextureAttachment, layer),
    detachColor: (set, texture, index) => asWebGPUTexture(texture).detach(set, index as TextureAttachment),
    attachDepth: (set, depth) => {
      if (isTextureAttachment(depth)) asWebGPUTexture(depth).attach(set, 'depth');
      else asWebGPURenderbuffer(depth).attach(set);
    },
    detachDepth: (set, depth) => {
      if (isTextureAttachment(depth)) asWebGPUTexture(depth).detach(set, 'depth');
      else asWebGPURenderbuffer(depth).detach(set);
    },
    setDrawBuffers: (set, count) => set.setDrawBuffers(count),
  };
  const resources: GraphicsResources = {
    limits: {
      maxTextureSize: device.limits.maxTextureDimension2D,
      max3dTextureSize: device.limits.maxTextureDimension3D,
      maxRenderbufferSize: device.limits.maxTextureDimension2D,
      maxDrawBuffers: device.limits.maxColorAttachments,
      maxTextureImageUnits: device.limits.maxSampledTexturesPerShaderStage,
      maxQuadItemCount: getMaxQuadItemCount(device.limits.maxBufferSize),
      maxLineItemCount: getMaxQuadItemCount(device.limits.maxBufferSize, LineItems),
    },
    texture: (kind, format, type, filter) => {
      const texture = createWebGPUTexture(env, kind, format, type, filter);
      ownTextures.add(texture);
      return texture;
    },
    ownsTexture: (texture) => ownTextures.has(texture),
    cubeTexture: (faces: CubeFaces, mipmaps: boolean, onload?: (errored?: boolean) => void) => {
      const texture = createWebGPUCubeTexture(env, mipmaps);
      let destroyed = false;
      const load = async () => {
        const images = await Promise.all(CubeLayerSides.map((side) => decodeImageBitmap(faces[side])));
        if (destroyed) return;
        texture.loadFaces(images);
      };
      // `onload` as part of the pending work, so that work waiting for the faces sees what `onload` did
      pending.track(
        load().then(
          () => onload?.(destroyed),
          () => onload?.(true),
        ),
        'cube texture',
      );
      const destroy = texture.destroy;
      texture.destroy = () => {
        destroyed = true;
        destroy();
      };
      return texture;
    },
    cubeLevelsTexture: (levels) => {
      const isBytes = levels[0] instanceof Uint8Array;
      const texture = createWebGPUCubeTexture(env, isBytes, isBytes ? 'rgba8unorm' : 'rgba16float');
      texture.loadLevels(levels);
      return texture;
    },
    renderPassAttachments: (color, depth) => createBackendRenderPassAttachments(attachmentsBackend, color, depth),
    renderbuffer: (format, attachment, width, height) =>
      createWebGPURenderbuffer(env, format, attachment, width, height),
    uniformBuffer: () => notSupported('uniformBuffer'),
    uniformRingBuffer: () => notSupported('uniformRingBuffer'),
    materialUniformBuffer: () => notSupported('materialUniformBuffer'),
    getByteCounts: () => ({ ...byteCounts, storageBuffer: compute.getStorageBufferByteCount() }),
    pending,
    outOfMemory,
    loadImage: (texture: Texture, source: string, cell?: ValueCell<Texture>, label = 'image') => {
      const load = async () => {
        const element = await decodeImage(source);
        // the raw pixel values, as WebGL uploads with `UNPACK_COLORSPACE_CONVERSION_WEBGL` `NONE`
        const image =
          typeof createImageBitmap === 'undefined'
            ? element
            : await createImageBitmap(element, { colorSpaceConversion: 'none', premultiplyAlpha: 'none' });
        asWebGPUTexture(texture).load(image);
        if (cell) ValueCell.update(cell, texture);
      };
      return pending.track(load(), label);
    },
    linkPrograms: (variants?: ProgramVariant[]) => {
      for (const v of variants ?? AllProgramVariants) {
        const pending = pendingLinks.get(v);
        if (!pending || pending.size === 0) continue;
        for (const l of pending) l.link(v);
        pending.clear();
      }
    },
    // frames don't wait for programs: draws of pipelines compiling in the background are skipped, see `getPipeline`
    finalizePrograms: () => true,
    preparePipelines: (requests: Iterable<PipelineRequest>) => {
      for (const { item, variant, state, target, define } of requests) {
        const p = itemPrograms.get(item)?.(variant, define);
        if (p) getPipelineFor(p.program, p.drawMode, state, target as WebGPUTargetDescriptor);
      }
      return collecting ? Promise.resolve() : pending.whenReady();
    },
    arePipelinesReady: (requests: Iterable<PipelineRequest>) => {
      for (const { item, variant, state, target, define } of requests) {
        const p = itemPrograms.get(item)?.(variant, define);
        if (!p?.program.pipelines.has(getPipelineKey(p.drawMode, state, target as WebGPUTargetDescriptor)))
          return false;
      }
      return true;
    },
    collectCompiles: (plan: () => void) => {
      const jobs: CompileJob[] = [];
      collecting = jobs;
      try {
        plan();
      } catch (e) {
        // else later plans take them for asked for
        for (const job of jobs) job.drop();
        throw e;
      } finally {
        collecting = undefined;
      }
      return jobs;
    },
    get isCollecting() {
      return !!collecting;
    },
  };

  const ctx: WebGPUContext = {
    device,
    recordRenderBundle,
    executeRenderBundles,
    drawLists: {
      get isEnabled() {
        return drawsInBundles === true;
      },
      create: createDrawList,
      capture: captureDraws,
      get submitCount() {
        return submitCount;
      },
      get resourcesVersion() {
        // both only advance: their sum advances with either
        return getSharedIndicesVersion() + drawContext.sharedTextures.version;
      },
    },
    get viewportOutsideTarget() {
      return viewportOutsideTarget;
    },
    quadIndices: drawContext.quadIndices,
    lineIndices: drawContext.lineIndices,
    patternIndices,
    sharedTextures: drawContext.sharedTextures,
    capabilities,
    resources,
    stats,
    timer,
    compute,
    get pixelRatio() {
      const dpr = typeof window !== 'undefined' ? window.devicePixelRatio || 1 : 1;
      return dpr * pixelScale;
    },
    setPixelScale: (value: number) => {
      pixelScale = value;
    },

    get isContextLost() {
      return isContextLost;
    },
    contextLost,
    setContextLost,
    simulateContextLoss: () => {
      if (isContextLost || destroyed) return false;
      // reported as a loss by `device.lost`
      device.destroy();
      return true;
    },
    release: () => {
      if (isContextLost || destroyed) return false;
      // the device's resources go with it, reported as a loss by `device.lost`; `recreate` requests a new one
      released = true;
      // reads in flight fail with the device: forgotten, not reported
      pending.clear();
      device.destroy();
      return true;
    },

    xr,

    isProgramSupported: (shaderCode) => strict || getWgslProgram(shaderCode.name) !== undefined,
    getProgramStatus,
    createProgramItem: (drawMode, shaderCode, schema, defineValues, linearTextures, transparency) =>
      createWebGPUProgramItem(drawContext, drawMode, shaderCode, schema, defineValues, linearTextures, transparency),
    createGraphicsRenderItem: (drawMode, shaderCode, schema, values, materialId, transparency) =>
      createWebGPURenderItem<GraphicsRenderVariant>(
        drawContext,
        drawMode,
        shaderCode,
        schema,
        values,
        materialId,
        transparency,
      ),
    createComputeRenderItem: (drawMode, shaderCode, schema, values, materialId = -1) =>
      createWebGPURenderItem<ComputeRenderVariant>(
        drawContext,
        drawMode,
        shaderCode,
        schema,
        values,
        materialId,
        undefined,
      ),
    createGlobalBindings: (schema, uniforms, textures): GlobalBindings =>
      createWebGPUGlobalBindings(drawContext, schema, uniforms, textures),

    createRenderTarget: (width, height, depthStencil, type, filter, format) =>
      createRenderTargetFromResources(resources, width, height, depthStencil, type, filter, format),
    createDrawTarget: () => {
      const target: RenderTarget = {
        id: -1,
        texture: createNullTexture(),
        depthRenderbuffer: null,
        ...FixedTargetType,
        attachments: createFixedRenderPassAttachments(createWebGPUAttachmentSet()),
        getByteCount: () => 0,
        getWidth: () => drawingBufferWidth,
        getHeight: () => drawingBufferHeight,
        setSize: () => {},
        destroy: () => {},
      };
      drawTargets.add(target);
      return target;
    },
    wrapTarget: (outside) => {
      const color = 'color' in outside ? outside.color : undefined;
      if (!isGPUTexture(color)) throw new Error('wrapTarget on WebGPU: expected a GPUTexture as color');
      const depth = 'color' in outside ? outside.depth : undefined;
      if (depth !== undefined && !isGPUTexture(depth)) {
        throw new Error('wrapTarget on WebGPU: expected a GPUTexture as depth');
      }
      for (const texture of depth ? [color, depth] : [color]) {
        if (texture.dimension !== '2d' || !(texture.usage & TextureUsage.RENDER_ATTACHMENT)) {
          throw new Error('wrapTarget on WebGPU: the textures must be 2d with RENDER_ATTACHMENT usage');
        }
        // the attachment is the texture's default view: one level of one layer, and the passes draw single-sampled
        if (texture.sampleCount !== 1 || texture.mipLevelCount !== 1 || texture.depthOrArrayLayers !== 1) {
          throw new Error('wrapTarget on WebGPU: the textures must be single-sampled, of one mip level and one layer');
        }
      }
      if (depth && (depth.width !== color.width || depth.height !== color.height)) {
        throw new Error('wrapTarget on WebGPU: the depth texture must be of the color texture size');
      }
      const set = createWebGPUAttachmentSet();
      set.attach('color0', createOutsideAttachment(color));
      if (depth) set.attach('depth', createOutsideAttachment(depth));
      const target: RenderTarget = {
        id: -1,
        texture: createNullTexture(),
        depthRenderbuffer: null,
        ...FixedTargetType,
        attachments: createFixedRenderPassAttachments(set),
        getByteCount: () => 0,
        getWidth: () => color.width,
        getHeight: () => color.height,
        // the size is the texture's own
        setSize: () => {},
        destroy: () => set.destroy(),
      };
      outsideColors.set(target, color);
      return target;
    },
    createCanvasOutput: (width, height) => {
      if (typeof OffscreenCanvas === 'undefined') return undefined;
      const canvas = new OffscreenCanvas(width, height);
      const canvasContext = canvas.getContext('webgpu') as GPUCanvasContext | null;
      if (!canvasContext) return undefined;
      // opaque: a frame's alpha not kept (a video's; one with alpha read back)
      canvasContext.configure({
        device,
        format: getCanvasFormat(),
        usage: TextureUsage.RENDER_ATTACHMENT,
        alphaMode: 'opaque',
      });
      let wrapped: RenderTarget | undefined;
      return {
        canvas,
        setSize(w, h) {
          if (canvas.width === w && canvas.height === h) return;
          canvas.width = w;
          canvas.height = h;
        },
        getTarget() {
          wrapped?.destroy();
          wrapped = ctx.wrapTarget({ color: canvasContext.getCurrentTexture() });
          return wrapped;
        },
        destroy() {
          wrapped?.destroy();
          wrapped = undefined;
          canvasContext.unconfigure();
        },
      };
    },
    getDrawingBufferSize: () =>
      options.canvas
        ? { width: options.canvas.width, height: options.canvas.height }
        : { width: drawingBufferWidth, height: drawingBufferHeight },
    getDisplayRange: () => displayRange,
    setDisplayRange: (range: DisplayRange) => {
      if (range === displayRange) return displayRange;
      // the frame's commands into the old drawing buffer first: its texture is released
      submit();
      useDisplayRange(range);
      // the canvas configured again now where it has a size (the range confirmed), else on its first frame
      if (canvasContext) configureCanvas();
      return displayRange;
    },
    setPreserveDrawingBuffer: (value: boolean) => {
      if (!canvasContext || value === preserveDrawingBuffer) return;
      preserveDrawingBuffer = value;
      if (value) return;
      preservedColor?.destroy();
      preservedColor = undefined;
    },
    setDrawingBufferSize: (width: number, height: number) => {
      // with a canvas the drawing buffer follows the canvas size
      if (canvasContext) return;
      if (width === drawingBufferWidth && height === drawingBufferHeight) return;
      if (drawingBuffer) {
        release(drawingBuffer.color);
        release(drawingBuffer.depth);
      }
      drawingBuffer = undefined;
      drawingBufferWidth = width;
      drawingBufferHeight = height;
    },

    describeTarget,
    prepareClear: (target: TargetDescriptor, values: ClearValues) =>
      clearDraw.prepare(target as WebGPUTargetDescriptor, values),
    beginRenderPass: (target: RenderPassTarget, options?: RenderPassOptions) => {
      endComputePass();
      endPassEncoder();
      timer.passBegin(target, options?.label);
      passTarget = getPassTarget(target);
      if (options?.depthReadOnly) passTarget = withDepthReadOnly(passTarget);
      passClear = NoClear;
      if (options?.clear) {
        checkReadOnlyClear(options.clear);
        passClear = { ...options.clear };
      }
    },
    endRenderPass: () => {
      endPassEncoder();
      if (passTarget) timer.passEnd();
      passTarget = undefined;
    },
    hostDraw: (target, options, draw) => {
      endComputePass();
      // the open pass ended, its clears done
      endPassEncoder();
      if (passTarget) timer.passEnd();
      passTarget = undefined;
      const t = getPassTarget(target);
      const depth = t.depthView ? options.depth : 'none';
      const encoder = getCommandEncoder();
      markCanvasDrawn(t);
      draw({
        backend: 'webgpu',
        device,
        encoder,
        colorView: t.colorViews[0],
        colorFormat: t.colorFormats[0],
        depthView: depth !== 'none' ? t.depthView : undefined,
        depthFormat: depth !== 'none' ? t.depthFormat : undefined,
        sampleCount: 1,
        viewport: options.viewport,
        width: t.width,
        height: t.height,
        depth,
      });
    },
    // no state shared but the encoder and the queue
    invalidateState: () => {},
    rawTexture: (texture) => asWebGPUTexture(texture).getGPUTexture(),
    getCanvas: () => options.canvas,
    depthRangeConversion: ReversedZeroToOne,
    getRenderPassTarget: () => {
      if (!passTarget) throw new Error('no render pass is open');
      return passTarget;
    },
    hasRenderPassStencil: () => !!passTarget?.hasStencil,

    setRenderState: (state: RenderState) => {
      renderState = state;
    },
    setBlendConstant: (r: number, g: number, b: number, a: number) => {
      blendConstant = { r, g, b, a };
      if (passEncoder) flushBundles();
      passEncoder?.setBlendConstant(blendConstant);
    },
    setViewport: (x: number, y: number, width: number, height: number) => {
      viewport = { x, y, width, height };
    },
    setScissor: (x: number, y: number, width: number, height: number) => {
      scissor = { x, y, width, height };
    },
    disableScissor: () => {
      scissor = undefined;
    },
    clear: (values: ClearValues) => {
      const target = passTarget;
      if (!target) throw new Error('clear outside of a render pass');
      checkReadOnlyClear(values);
      if (capturing) {
        capturing.encoder.draw(0, 0, 0, 0);
        return;
      }
      if (recording) {
        // a clear draw of the bundle covers the pass's viewport: the same as the pass's clear (the scissor) where the
        // scissor lies inside the viewport (as for the clears between solid interior caps)
        const recorded =
          isScissorInViewport(target) &&
          clearDraw.drawInBundle(recording.state.encoder as GPURenderBundleEncoder, target, values);
        if (recorded) recording.state.invalidate();
        else recording.failed ??= 'a clear';
        return;
      }
      if (!passEncoder && coversTarget(scissor, target)) {
        // before the first draw, whole-target clears are load operations of the pass
        passClear = { ...passClear, ...values };
      } else {
        const state = getPassState();
        clearDraw.draw(state.encoder as GPURenderPassEncoder, target, values);
        // the clear draws with pipelines and bind groups of its own
        state.invalidate();
      }
    },
    flush: submit,

    readDrawingBuffer: async () => {
      const { color } = getDrawingBuffer();
      const half = color.format === 'rgba16float';
      const data = half ? halfToRgba8(await readGPUTexture(color, 8)) : await readGPUTexture(color, 4);
      if (color.format === 'bgra8unorm') swapRedBlue(data);
      return new ImageData(new Uint8ClampedArray(data.buffer), color.width, color.height);
    },
    readDrawingBufferData: async () => {
      const { color } = getDrawingBuffer();
      const { width, height } = color;
      const array = new Float32Array(width * height * 4);
      if (color.format === 'rgba16float') {
        const data = await readGPUTexture(color, 8);
        const half = new Uint16Array(data.buffer, data.byteOffset, array.length);
        for (let i = 0; i < array.length; ++i) array[i] = fromHalfFloat(half[i]);
      } else {
        const data = await readGPUTexture(color, 4);
        if (color.format === 'bgra8unorm') swapRedBlue(data);
        for (let i = 0; i < array.length; ++i) array[i] = data[i] / 255;
      }
      return { array, width, height };
    },
    waitForGpuCommandsComplete,
    watchGpuCommands: waitForGpuCommandsComplete,
    readRenderTarget: async (target: RenderTarget, x: number, y: number, width: number, height: number) => {
      const texture = drawTargets.has(target)
        ? getDrawingBuffer().color
        : (outsideColors.get(target) ?? asWebGPUTexture(target.texture).getGPUTexture());
      if (!texture) throw new Error('render target without texture');
      // half-float: the drawing buffer in the extended range (`setDisplayRange`)
      const half = texture.format === 'rgba16float' && drawTargets.has(target);
      if (texture.format !== 'rgba8unorm' && texture.format !== 'bgra8unorm' && !half) {
        notSupported(`reading render targets of format '${texture.format}'`);
      }
      // a host's texture (`wrapTarget`) may lack it: the copy would read nothing
      if (!(texture.usage & TextureUsage.COPY_SRC)) {
        throw new Error('readRenderTarget: the texture has no COPY_SRC usage (a target wrapped without it)');
      }
      const rect = { x, y, width, height };
      const data = half ? halfToRgba8(await readGPUTexture(texture, 8, rect)) : await readGPUTexture(texture, 4, rect);
      if (texture.format === 'bgra8unorm') swapRedBlue(data);
      return data;
    },
    readTextureAsync: async (texture: Texture, x: number, y: number, width: number, height: number) => {
      const t = asWebGPUTexture(texture);
      const gpuTexture = t.getGPUTexture();
      if (!gpuTexture) throw new Error('texture without storage');
      if (t.format !== 'rgba8unorm') notSupported(`reading textures of format '${t.format}'`);
      return readGPUTexture(gpuTexture, 4, { x, y, width, height });
    },
    createTextureReader: (options) => createWebGPUTextureReader(textureReadContext, options),
    readTextureData: async (texture: Texture) => {
      const t = asWebGPUTexture(texture);
      const gpuTexture = t.getGPUTexture();
      const info = ReadableFormats[t.format];
      if (!gpuTexture || !info) notSupported(`reading textures of format '${t.format}'`);
      const { width, height } = gpuTexture;
      // rows in texture order, which is data order (as uploaded)
      const data = await readGPUTexture(gpuTexture, info.bytes);
      const count = width * height;
      const source =
        info.type === 'ubyte'
          ? data
          : info.type === 'float'
            ? new Float32Array(data.buffer, data.byteOffset, count * info.channels)
            : new Uint16Array(data.buffer, data.byteOffset, count * info.channels);
      const array = info.type === 'ubyte' ? new Uint8Array(count * 4) : new Float32Array(count * 4);
      // four values per texel, single-channel formats in `r`
      for (let i = 0; i < count; ++i) {
        for (let c = 0; c < info.channels; ++c) {
          const v = source[i * info.channels + c];
          array[i * 4 + c] = info.type === 'half' ? fromHalfFloat(v) : v;
        }
      }
      return { array, width, height };
    },
    present: () => {
      // rendering goes into the canvas texture, which the browser presents
      submit();
    },
    beginFrame: (options) => {
      if (frameScope) throw new Error('beginFrame: a frame scope is open');
      callerSubmitted();
      const encoder = options?.encoder;
      if (encoder) {
        // what was recorded before runs first
        submit();
        commandEncoder = encoder;
      }
      const scope = { encoder };
      frameScope = scope;
      if (isDebugMode) {
        queueMicrotask(() => {
          if (frameScope === scope)
            console.warn('a frame scope (beginFrame) is open across a task: end it on the same');
        });
      }
    },
    endFrame: () => {
      const scope = frameScope;
      if (!scope) throw new Error('endFrame: no frame scope is open');
      const { encoder } = scope;
      if (!encoder) {
        frameScope = undefined;
        submit();
        return;
      }
      endPassEncoder();
      endComputePassEncoder();
      if (passTarget) timer.passEnd();
      passTarget = undefined;
      frameScope = undefined;
      commandEncoder = undefined;
      savePreservedColor(encoder);
      // the frame's uniform snapshots land before the caller's submit, which follows; the next frame's after it
      ring.upload();
      globalRing.upload();
      ring.reset();
      globalRing.reset();
      submitCount += 1;
      awaitingCallerSubmit = true;
      // what the encoder may still use: destroyed, its pages reclaimed, after the caller's submit
      for (const r of pendingReleases.splice(0)) afterCallerSubmit.push(() => r.destroy());
      afterCallerSubmit.push(() => {
        reclaimPages(false);
        scheduleReclaim();
      });
    },
    takeErrors: () => errors.splice(0, errors.length),

    recreate: async () => {
      if (!isContextLost || destroyed || !options.requestDevice) return undefined;
      // right after a real loss there may be no device yet (the GPU process restarting): asked again a few times, about
      // 3 s in all (as long as `Canvas3D` waits for a restore before falling back)
      let next = await options.requestDevice();
      for (let delay = 100; !next && !destroyed && delay <= 1600; delay *= 2) {
        await new Promise((resolve) => setTimeout(resolve, delay));
        if (!destroyed) next = await options.requestDevice();
      }
      if (!next || destroyed) {
        next?.destroy();
        return undefined;
      }
      // on the same canvas, with the options of this one
      return createWebGPUContext(next, options);
    },

    destroy: (options?: GraphicsDestroyOptions) => {
      // what waited for a caller's submit: the mapped reads settled, the released resources destroyed
      callerSubmitted();
      preservedColor?.destroy();
      preservedColor = undefined;
      destroyed = true;
      removeRuntimePrograms();
      pending.clear();
      contextLost.complete();
      // the resources of a lost device are gone with it; its canvas is the one a restored context configures
      detachDevice?.();
      detachDevice = undefined;
      if (options?.lost) {
        if (contextOptions.ownsDevice) device.destroy();
        return;
      }
      submit();
      drawContext.sharedTextures.destroy();
      timer.destroy();
      timerSource?.destroy();
      ring.destroy();
      globalRing.destroy();
      geometryPages.destroy();
      dataPages.destroy();
      uniformPages.destroy();
      if (!canvasContext) drawingBuffer?.color.destroy();
      zeroSizeBuffer?.color.destroy();
      zeroSizeBuffer?.depth.destroy();
      drawingBuffer?.depth.destroy();
      if (canvasConfigured) canvasContext?.unconfigure();
      // the whole device's memory, which garbage collection would otherwise keep until it runs
      if (contextOptions.ownsDevice) device.destroy();
    },
  };
  logGraphicsContextInfo(ctx, {
    adapterInfo: toPlainObject(device.adapterInfo),
    limits: toPlainObject(device.limits),
    features: Array.from(device.features).sort(),
  });
  return ctx;
}
