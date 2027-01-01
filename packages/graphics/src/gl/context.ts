/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { TextureReadArray, TextureReader, TextureReaderOptions, TextureReadFormat } from './texture-reader.js';
import { isDebugMode } from '@molstar/core/util/debug';
import type { ComputeContext } from './compute.js';
import type { DepthRangeConversion } from './depth-range.js';
import type { Subject } from 'rxjs';
import type { Mat4 } from '@molstar/core/math/linear-algebra';
import type { Viewport } from '@molstar/core/util/viewport';
import type { ValueCell } from '@molstar/core/util';
import type { CompileJob } from './compile-job.js';
import type { PendingWork } from './pending-work.js';
import type { now } from '@molstar/core/util/now';
import type { GraphicsCapabilities } from './capabilities.js';
import type { RenderTarget } from './render-target.js';
import type {
  ComputeRenderItem,
  DrawMode,
  DrawList,
  GlobalBindings,
  GraphicsRenderItem,
  ProgramItem,
  ProgramVariant,
  Transparency,
} from './render-item.js';
import type { RenderableSchema, RenderableValues } from './renderable/schema.js';
import type { Renderbuffer, RenderbufferAttachment, RenderbufferFormat } from './renderbuffer.js';
import type { ClearValues, RenderState } from './render-state.js';
import type { DefineValues, ShaderCode } from './shader-code.js';
import type { ProgramStatus } from './runtime-program.js';
import type { GraphicsStats, ResourceByteCounts } from './stats.js';
import type {
  CubeFaces,
  CubeLevels,
  Texture,
  TextureFilter,
  TextureFormat,
  TextureKind,
  Textures,
  TextureType,
} from './texture.js';
import type { GraphicsTimer } from './timer.js';
import type { UniformBuffer, UniformsList } from './uniform.js';
import type { UniformBlockLayout } from './uniform-layout.js';
import type { RenderPassAttachments, RenderPassColorAttachment } from './render-pass-attachments.js';

export interface GraphicsLimits {
  readonly maxTextureSize: number;
  /** 0 without `texture3d` */
  readonly max3dTextureSize: number;
  readonly maxRenderbufferSize: number;
  /** 0 without `multipleRenderTargets` */
  readonly maxDrawBuffers: number;
  readonly maxTextureImageUnits: number;
  /** The most quad items a draw of the shared quad indices reaches (`quad-indices.ts`): past it quads draw unindexed */
  readonly maxQuadItemCount: number;
  /** The most line items a draw of the shared line indices reaches: past it they are not drawn */
  readonly maxLineItemCount: number;
}

export interface GraphicsResources {
  readonly limits: GraphicsLimits;

  texture: (kind: TextureKind, format: TextureFormat, type: TextureType, filter: TextureFilter) => Texture;
  /** Whether `texture` was created by `texture` of these resources (not by another context, e.g. before a backend switch) */
  ownsTexture: (texture: Texture) => boolean;
  /** Loads the faces, tracked in `pending`; `onload` reports when they are loaded or failed to */
  cubeTexture: (faces: CubeFaces, mipmaps: boolean, onload?: (errored?: boolean) => void) => Texture;
  /**
   * A cube texture (linear between texels and levels) of data: half floats, of all levels down to one texel, where
   * `hasCubeLevelsTexture`; or bytes
   */
  cubeLevelsTexture: (levels: CubeLevels) => Texture;
  /** The attachments a render pass draws into, named as a whole (see `RenderPassAttachments`) */
  renderPassAttachments: (
    color: readonly RenderPassColorAttachment[],
    depth?: Texture | Renderbuffer,
  ) => RenderPassAttachments;
  renderbuffer: (
    format: RenderbufferFormat,
    attachment: RenderbufferAttachment,
    width: number,
    height: number,
  ) => Renderbuffer;
  uniformBuffer: (layout: UniformBlockLayout) => UniformBuffer;
  /** writes a new snapshot on every change instead of updating in place */
  uniformRingBuffer: (layout: UniformBlockLayout) => UniformBuffer;
  /**
   * cached per `materialId` and shader, shared by render items with the same material: geometries of two kinds have
   * values of their own (a ball & stick's spheres and cylinders), their layouts the same or not
   */
  materialUniformBuffer: (materialId: number, shader: string, layout: UniformBlockLayout) => UniformBuffer;

  getByteCounts: () => ResourceByteCounts;

  linkPrograms: (variants?: ProgramVariant[]) => void;
  finalizePrograms: (variants?: ProgramVariant[], isSynchronous?: boolean) => boolean;
  /**
   * Makes the pipelines of `requests` ready without drawing (WebGPU: compiles them in the background; WebGL: links the
   * programs, state and target don't select programs there) and resolves when they and other pending work are ready.
   * The program of a request is the one its item selects at the call (its current defines and textures).
   */
  preparePipelines: (requests: Iterable<PipelineRequest>) => Promise<void>;
  /** Whether draws of `requests` have their pipelines, else they are skipped (WebGL: wait); asks for none */
  arePipelinesReady: (requests: Iterable<PipelineRequest>) => boolean;
  /**
   * What `plan` asks to compile (`preparePipelines`, `linkPrograms`, `ComputeContext.prepareKernels`) and is neither
   * compiled nor asked for yet: jobs for the caller to begin (in idle time) instead of begun at once. A frame asking for
   * one of them meanwhile has it compiled as ever, as pending work. None where `plan` throws
   */
  collectCompiles: (plan: () => void) => CompileJob[];
  /**
   * Whether a plan of `collectCompiles` runs: what a pass loads besides is no frame's yet, so not pending work until one
   * asks for it (a settling one draws, and starts an accumulated image over)
   */
  readonly isCollecting: boolean;

  /** Asynchronous work frames may depend on; `ImagePass` waits for it, `Canvas3D` redraws when it settles */
  readonly pending: PendingWork;
  /**
   * Work that did not get the GPU memory it needed, with what it left out (e.g. surfaces drawn incomplete, WebGPU
   * out-of-memory errors), for the user; `Canvas3D.outOfMemory` forwards it
   */
  readonly outOfMemory: Subject<string>;
  /**
   * Loads the image at `source` (a URL or data URL) into the rgba `ubyte` `texture` with the raw pixel values (no
   * color space conversion), then updates `cell`; tracked in `pending`
   */
  loadImage: (texture: Texture, source: string, cell?: ValueCell<Texture>, label?: string) => Promise<void>;
}

export type RenderTargetDepthStencil = 'none' | 'depth' | 'depth-stencil';
export type RenderTargetType = 'uint8' | 'float32' | 'fp16';
export type RenderTargetFormat = 'rgba' | 'r';

/**
 * Target of a render pass, `drawing-buffer` is the canvas or XR layer; render pass attachments name the textures a pass
 * draws into as a whole (`createRenderPassAttachments`)
 */
export type RenderPassTarget = RenderTarget | RenderPassAttachments | 'drawing-buffer';

/**
 * The range of the values the drawing buffer shows (the display transform): `standard`, 0..1 (white at
 * 1); `extended`, values above 1 shown brighter than white on an HDR screen (a half-float drawing buffer)
 */
export type DisplayRange = 'standard' | 'extended';

/**
 * An `OffscreenCanvas` on a context's device (`GraphicsContext.createCanvasOutput`): drawn into as a target, its image
 * taken without a readback (`new VideoFrame(canvas)`); opaque
 */
export interface CanvasOutput {
  readonly canvas: OffscreenCanvas;
  /** its size in pixels (its texture's, from the next `getTarget`) */
  setSize(width: number, height: number): void;
  /**
   * its target for this frame: the canvas's texture, taken anew a frame and valid until the task ends (what draws into
   * it, `flush`es and takes its image in one task, no `await` between)
   */
  getTarget(): RenderTarget;
  destroy(): void;
}

/**
 * A target from outside (the caller's, on this context or device) by its raw handles, see `GraphicsContext.wrapTarget`.
 * Raw WebGL handles carry no size or format, so the size is given and the stencil stated
 */
export type OutsideTarget =
  | {
      /** WebGL: a framebuffer of this context, complete as given */
      readonly framebuffer: WebGLFramebuffer;
      readonly width: number;
      readonly height: number;
      /** whether the framebuffer has a stencil attachment */
      readonly stencil?: boolean;
    }
  | {
      /**
       * WebGL: an rgba texture of this context, attached as color 0 of a framebuffer the wrapping makes; WebGPU: a 2d
       * texture of this device with `RENDER_ATTACHMENT` usage, single-sampled, of one mip level and one layer
       */
      readonly color: WebGLTexture | GPUTexture;
      /**
       * WebGL: a depth (or depth-stencil, `stencil`) renderbuffer or texture; WebGPU: a depth texture as `color` is, of
       * its size
       */
      readonly depth?: WebGLRenderbuffer | WebGLTexture | GPUTexture;
      /** WebGL: the textures' size (WebGPU takes the texture's own) */
      readonly width?: number;
      readonly height?: number;
      /** WebGL: whether `depth` is depth-stencil (WebGPU takes the texture's format) */
      readonly stencil?: boolean;
    };

/** Options of a frame scope (`GraphicsContext.beginFrame`) */
export interface FrameScopeOptions {
  /**
   * WebGPU: a command encoder of the caller's on this device. The frame's commands are recorded into it, none submitted
   * by the context; the caller submits it after `endFrame` and before the context is used again (a frame, a read,
   * an upload), which the context takes as the encoder submitted: reads started in the frame map their results then,
   * resources released in it are destroyed then. Inside the scope, reads awaited (`readRenderTarget`,
   * `waitForGpuCommandsComplete`) throw: they could not resolve before the caller's submit; queue writes (uploads)
   * land before the whole encoder; the GPU timer does not time the frame. Costs: the GPU starts the frame only at the
   * caller's submit, not a sample's work while the next is recorded (at 16 samples some 2-3 ms a frame); the uniform
   * ring holds the whole frame's uniforms (it grows, not shrinks); memory released and reads started in the frame
   * wait for the context's next use. A caller needing only the order of its commands and the frame's lets the context
   * submit (no encoder). Not on WebGL (an error)
   */
  readonly encoder?: GPUCommandEncoder;
}

/** How a host's draw may use a target's depth (`HostDrawOptions`) */
export type HostDrawDepth = 'none' | 'read-only' | 'read-write';

/** Where a host's draw goes (`GraphicsContext.hostDraw`) */
export interface HostDrawOptions {
  /** the rectangle drawn in, in pixels of the target with a top-left origin (`setViewport`) */
  readonly viewport: { readonly x: number; readonly y: number; readonly width: number; readonly height: number };
  /** the target's depth as the host may use it: none (absent or not to be used), tested only, tested and written */
  readonly depth: HostDrawDepth;
}

/**
 * A render pass target as a host's own WebGL code draws into it (`GraphicsContext.hostDraw`), the platform's handles
 * only. Handed over in this state: `framebuffer` bound; no program; no vertex array bound; viewport and scissor at
 * `viewport` (the scissor test off); blending, the depth and stencil tests and culling off; the colour mask all on;
 * the depth mask on with `depth` `'read-write'`, else off. Depth is reversed (near 1, far and cleared 0; test
 * `GREATER`); with `EXT_clip_control` the clip range is 0 to 1, which the host leaves as it is. The unpack pixel store
 * is as Mol*'s last upload left it (`UNPACK_ALIGNMENT` 1, the flips and premultiplication off; Mol* sets it before each
 * upload): a host sets what its uploads need. The host may change what Mol* sets (forgotten after the callback,
 * `invalidateState`) and what it never sets but depends on, put back at GL's defaults before Mol*'s next pass, read or
 * upload (`WebGLState.restoreUnowned`: rasterizer discard, polygon offset fill, alpha-to-coverage and sample coverage
 * off, dither on, the depth range 0 to 1, the pixel store, the pixel buffer bindings, sampler objects; the drawing
 * buffer's read buffer where Mol* reads it). The host ends its transform feedback
 */
export interface WebGLHostDrawTarget {
  readonly backend: 'webgl';
  readonly gl: WebGLRenderingContext | WebGL2RenderingContext;
  /** null: the drawing buffer */
  readonly framebuffer: WebGLFramebuffer | null;
  /** in GL's convention: pixels of the target with a bottom-left origin */
  readonly viewport: { readonly x: number; readonly y: number; readonly width: number; readonly height: number };
  readonly depth: HostDrawDepth;
}

/**
 * A render pass target as a host's own WebGPU code draws into it (`GraphicsContext.hostDraw`): no pass of Mol*'s is
 * open on `encoder`; the host records its passes on it (loading, not clearing, what is there) and ends them. Depth is
 * reversed (near 1, far and cleared 0; compare `'greater'`); with `depth` `'read-only'` the host's pass marks the
 * depth attachment read-only (`depthReadOnly`, and `stencilReadOnly` where its format has stencil). No state is shared
 * but the encoder (pipelines hold the render state, a pass its own): the host ends every pass it begins, pops every
 * debug group it pushes, does not finish or submit the encoder, and knows that its own submits and queue writes run
 * before the whole encoder, Mol*'s commands recorded before them included
 */
export interface WebGPUHostDrawTarget {
  readonly backend: 'webgpu';
  readonly device: GPUDevice;
  readonly encoder: GPUCommandEncoder;
  readonly colorView: GPUTextureView;
  readonly colorFormat: GPUTextureFormat;
  /** with `depth` other than `'none'` */
  readonly depthView: GPUTextureView | undefined;
  readonly depthFormat: GPUTextureFormat | undefined;
  readonly sampleCount: 1;
  /** in WebGPU's convention: pixels of the target with a top-left origin (`setViewport`, `setScissorRect`) */
  readonly viewport: { readonly x: number; readonly y: number; readonly width: number; readonly height: number };
  readonly width: number;
  readonly height: number;
  readonly depth: HostDrawDepth;
}

export type HostDrawTarget = WebGLHostDrawTarget | WebGPUHostDrawTarget;

/**
 * What pipelines depend on of a render pass target: the formats of its attachments (`GraphicsContext.describeTarget`);
 * targets with equal keys draw with the same pipelines
 */
export interface TargetDescriptor {
  readonly key: string;
  /** whether the target has a stencil attachment (solid interior caps draw only into those) */
  readonly hasStencil: boolean;
  /** depth and stencil only read in the pass (`RenderPassOptions.depthReadOnly`) */
  readonly depthReadOnly?: boolean;
}

/**
 * A pipeline a draw needs: the program of `item` for `variant`, drawn with `state` into a target like `target`; render
 * items of full-screen passes are compute items drawn with the `compute` variant
 */
export interface PipelineRequest {
  readonly item: GraphicsRenderItem | ComputeRenderItem | ProgramItem;
  readonly variant: ProgramVariant;
  readonly state: RenderState;
  readonly target: TargetDescriptor;
  /** the variant's program with this define on, as `RenderItem.renderFullscreen` draws it (WebGPU; WebGL ignores it) */
  readonly define?: string;
}

/** How `GraphicsContext.describeTarget` describes a target */
export interface DescribeTargetOptions extends Pick<RenderPassOptions, 'depthReadOnly'> {
  /**
   * colour textures by id described as of this type, not their own (`RenderTarget.setType`): what a plan preparing a
   * type switch draws into, before the switch is made (`PassBuilder.setType`)
   */
  readonly types?: ReadonlyMap<number, RenderTargetType>;
}

export interface RenderPassOptions {
  /** Clears the attachments at the start of the pass, like `clear` right after `beginRenderPass` (current scissor) */
  readonly clear?: ClearValues;
  /** Name of the pass in timer results, derived from the target if not given */
  readonly label?: string;
  /**
   * The depth (and stencil) attachment is only read in the pass: draws test against it but don't write it (their
   * render states' writes are masked) and it is not cleared; on WebGPU its texture can also be bound for reading in the
   * pass (a writable attachment can't), on WebGL it must not be (a feedback loop)
   */
  readonly depthReadOnly?: boolean;
}

/** How a view of an XR viewer pose is rendered, see `GraphicsXR.getView` */
export interface GraphicsXRView {
  /** the rectangle of the view in the drawing buffer, top-left origin */
  readonly viewport: Viewport;
  /** the projection of the view with GL's clip depth (`[-1, 1]`), as the camera builds its projections */
  readonly projection: Mat4;
}

/**
 * XR sessions rendered by the context into a layer of the session (WebGL: `XRWebGLLayer`; WebGPU: a projection layer
 * of `XRGPUBinding`), whose views share the drawing buffer
 */
export interface GraphicsXR {
  readonly session?: XRSession;
  readonly changed: Subject<void>;
  set: (session: XRSession | undefined, options?: { resolutionScale?: number }) => Promise<void>;
  end: () => Promise<void>;
  /** Whether the session has the layer the context renders into */
  isPresenting: () => boolean;
  /** The viewport and projection of `view` (of a pose of the session) into `out`, false without the layer */
  getView: (view: XRView, out: GraphicsXRView) => boolean;
}

/** Texture contents read back, four values per texel, see `GraphicsContext.readTextureData` */
export interface TextureData {
  readonly array: Uint8Array | Float32Array;
  readonly width: number;
  readonly height: number;
}

/**
 * Draw lists for replaying a pass's draws (WebGPU render bundles), with what deciding whether a recording is current
 * needs, see `GraphicsContext.drawLists`
 */
export interface DrawLists {
  /** False where the device loses draws replayed (or not known yet): passes are drawn directly, none recorded */
  readonly isEnabled: boolean;
  create: () => DrawList;
  /**
   * Advances with each submission of the queued commands, where the per-submission uniform rings restart: the n-th
   * global block written after a submission gets the same slot each time, what a draw list's recording binds
   */
  readonly submitCount: number;
  /**
   * Advances when a resource that recorded draws bind is replaced (the shared quad indices grown, a shared texture's
   * storage replaced by a grown image): recordings made before are not current
   */
  readonly resourcesVersion: number;
  /**
   * Runs `draw` in the open pass without encoding it, its data written as by drawing (uniform slots, vertex data), and
   * returns what its commands bind (pipelines, bind groups with offsets, buffers, draw arguments): equal for the
   * draws of a recording means the recording draws the current data
   */
  capture: (draw: () => void) => string;
}

/** Backend-neutral graphics context, implemented by `WebGLContext` and `WebGPUContext` */
export interface GraphicsContext {
  readonly capabilities: GraphicsCapabilities;
  readonly resources: GraphicsResources;
  readonly stats: GraphicsStats;
  readonly timer: GraphicsTimer;
  /** Compute shaders, where available (`capabilities.compute`) */
  readonly compute?: ComputeContext;

  readonly pixelRatio: number;
  setPixelScale: (value: number) => void;

  readonly isContextLost: boolean;
  /** Emits when the context is lost (`setContextLost`), e.g. on a WebGL context loss event or a lost WebGPU device */
  readonly contextLost: Subject<now.Timestamp>;
  setContextLost: () => void;
  /**
   * After a loss: a new context of the same backend and options on the same canvas, once one can be created (WebGL when
   * the platform restored the context of the canvas, WebGPU with a new device), to replace this one (then destroyed with
   * `lost`); undefined if none can be created or this one was destroyed meanwhile
   */
  recreate: () => Promise<GraphicsContext | undefined>;
  /**
   * Loses the context as the platform would, for debugging; replaced with `recreate` (on WebGL the context of the canvas
   * is restored after a second). Returns false where it can't (WebGL without `WEBGL_lose_context`, a lost context).
   */
  simulateContextLoss: () => boolean;
  /**
   * Loses the context on purpose, which frees its GPU resources (e.g. a canvas out of view), reported as a loss
   * (`contextLost`); `recreate` brings it back, not the platform (WebGL `WEBGL_lose_context`, WebGPU the device
   * destroyed). Returns false where it can't (WebGL without `WEBGL_lose_context`, a lost context).
   */
  release: () => boolean;

  readonly xr: GraphicsXR;

  /** Whether the backend implements `shaderCode`; passes whose programs it doesn't are unsupported and fall back */
  isProgramSupported: (shaderCode: ShaderCode) => boolean;
  /**
   * Where the programs of `shaderCode` made on this context are, without waiting: `unused` before a render item made
   * one, `compiling`, `ready`, or `error` with the compile errors (a failed program never draws). A runtime program's
   * errors are in the lines of its fragment source (`gl/runtime-program`); its draws are skipped while it compiles
   */
  getProgramStatus: (shaderCode: ShaderCode) => ProgramStatus;
  createGraphicsRenderItem: (
    drawMode: DrawMode,
    shaderCode: ShaderCode,
    schema: RenderableSchema,
    values: RenderableValues,
    materialId: number,
    transparency: Transparency,
  ) => GraphicsRenderItem;
  createComputeRenderItem: (
    drawMode: DrawMode,
    shaderCode: ShaderCode,
    schema: RenderableSchema,
    values: RenderableValues,
    materialId?: number,
  ) => ComputeRenderItem;
  /**
   * The programs of a render item of `shaderCode` and `schema` with `defineValues` (the item's, without the render
   * variant) and `linearTextures` (`RenderItem.getLinearTextures`), drawn with `transparency`, without its data
   */
  createProgramItem: (
    drawMode: DrawMode,
    shaderCode: ShaderCode,
    schema: RenderableSchema,
    defineValues: DefineValues,
    linearTextures: readonly string[],
    transparency: Transparency,
  ) => ProgramItem;
  /** Uniforms (`schema` and `uniforms`) and textures shared by the render items of a pass */
  createGlobalBindings: (schema: RenderableSchema, uniforms: UniformsList, textures: Textures) => GlobalBindings;
  /** Draw lists for replaying a pass's draws (WebGPU render bundles); none where draws can't be recorded (WebGL) */
  readonly drawLists?: DrawLists;

  createRenderTarget: (
    width: number,
    height: number,
    depthStencil?: RenderTargetDepthStencil,
    type?: RenderTargetType,
    filter?: TextureFilter,
    format?: RenderTargetFormat,
  ) => RenderTarget;
  /** Render target of the drawing buffer (canvas or XR layer) */
  createDrawTarget: () => RenderTarget;
  /**
   * Render target over a target from outside: drawn into as any target, a pass output (`RenderContext.output`); its
   * texture is not sampled (a null texture, as the drawing buffer's); `readRenderTarget` reads it (on WebGPU where the
   * color texture has `COPY_SRC` usage). The caller's objects are never released (`destroy`
   * drops what wrapping made, a framebuffer); `setSize` records a size the caller gave them. Throws for handles of the
   * other backend or of the wrong kind
   */
  wrapTarget: (target: OutsideTarget) => RenderTarget;
  /**
   * An `OffscreenCanvas` of `width` by `height` on this context's device, drawn as a target and its image taken without
   * a readback (`CanvasOutput`: a video's frames); opaque. WebGPU's (a canvas configured on the device); none on WebGL
   * (a context draws into its own canvas alone) or without `OffscreenCanvas`
   */
  createCanvasOutput?: (width: number, height: number) => CanvasOutput | undefined;
  getDrawingBufferSize: () => { width: number; height: number };

  /**
   * Starts a render pass on `target`, ending the open one. Draws and clears need an open pass.
   * Copies, readback and attachment changes end the open pass (WebGPU runs them outside of passes).
   */
  beginRenderPass: (target: RenderPassTarget, options?: RenderPassOptions) => void;
  /**
   * The attachment formats of `target` as currently attached, for `resources.preparePipelines`; the colour textures in
   * `options.types` as of that type instead (a switch a plan prepares and has not made, `PassBuilder.setType`)
   */
  describeTarget: (target: RenderPassTarget, options?: DescribeTargetOptions) => TargetDescriptor;
  /**
   * Prepares what a clear of `values` inside a pass on `target` (`describeTarget`) needs, ahead of it (WebGPU: the clear
   * draw's pipeline, else made at the clear); nothing where clears need nothing (WebGL)
   */
  prepareClear?: (target: TargetDescriptor, values: ClearValues) => void;
  endRenderPass: () => void;
  /** The attachment formats of the open render pass's target (`describeTarget`) */
  getRenderPassTarget: () => TargetDescriptor;
  /** Whether the target of the open render pass has a stencil buffer */
  hasRenderPassStencil: () => boolean;

  /** Fixed-function state for the following draws, unset fields are reset to their defaults */
  setRenderState: (state: RenderState) => void;
  /** Used by the `constant` blend factors */
  setBlendConstant: (red: number, green: number, blue: number, alpha: number) => void;
  /**
   * Rectangles of the context (viewport, scissor, readback) are in pixels of the target with a top-left origin (y down),
   * as in the browser; a viewport partly outside the target is cropped
   */
  setViewport: (x: number, y: number, width: number, height: number) => void;
  /** Limits draws and clears to the rectangle (top-left origin), until `disableScissor` */
  setScissor: (x: number, y: number, width: number, height: number) => void;
  /** Draws and clears cover the whole target */
  disableScissor: () => void;
  /**
   * Clears the attachments of the target of the open render pass, within the scissor rectangle and ignoring the
   * write masks. On WebGPU, clears of the whole target before the first draw of a pass are load operations, all
   * others are draws.
   */
  clear: (values: ClearValues) => void;
  /** Ends the open render pass and submits pending commands */
  flush: () => void;
  /**
   * Hands `target` to a host's own code (`draw`, called synchronously): ends the open render pass (its clears done)
   * and gives the platform's handles in a documented state (`WebGLHostDrawTarget`, `WebGPUHostDrawTarget`); after it,
   * the cached state is unknown (`invalidateState`). The next draws begin a pass again. The host draws nothing past
   * `draw`'s return on the given handles (WebGPU: no pass left open on the encoder)
   */
  hostDraw: (target: RenderPassTarget, options: HostDrawOptions, draw: (target: HostDrawTarget) => void) => void;
  /**
   * Forgets the cached state after calls of another's on this context (a host sharing it, between frames): the next
   * set of every value applies. WebGL: the render state, the bound program, vertex array, textures and uniform
   * buffers; the clip control set again. WebGPU: nothing (no state is shared but the encoder and the queue)
   */
  invalidateState: () => void;
  /**
   * The platform's texture of `texture` (WebGL: a `WebGLTexture` of this context; WebGPU: a `GPUTexture` of the device),
   * for a host reading it on the same context or device; undefined where it holds no storage. Valid while `texture`
   * keeps its storage (`PassTargets.generationOf`: a product's `generation`)
   */
  rawTexture: (texture: Texture) => WebGLTexture | GPUTexture | undefined;
  /**
   * How the camera's GL projections map to this context's clip depth (`DepthRangeTag`): reversed, `[0, 1]` on WebGPU and
   * on WebGL with `EXT_clip_control`, else `[-1, 1]`
   */
  readonly depthRangeConversion: DepthRangeConversion;
  /** The canvas the drawing buffer is presented in, none without one (a headless context) */
  getCanvas: () => HTMLCanvasElement | OffscreenCanvas | undefined;
  /**
   * Opens a frame scope, until `endFrame`, on the same task (a scope open across an `await` is the caller's error,
   * warned in debug). Flushes inside it stay where the passes put them (per multi-sample sample: the GPU starts on a
   * sample while the next is recorded); with a caller's encoder (WebGPU, `FrameScopeOptions.encoder`) they record
   * into it and submit nothing. Scopes do not nest. End it in a `finally`: a scope left open (an error thrown inside
   * it) makes every later `beginFrame` throw; `endFrame` after an error ends the passes left open
   */
  beginFrame: (options?: FrameScopeOptions) => void;
  /**
   * Ends the frame scope: submits the frame's commands, or leaves a caller's encoder to the caller. Completion:
   * `waitForGpuCommandsComplete` (after the caller's submit, with a caller's encoder)
   */
  endFrame: () => void;
  /** Resolves when the GPU finished the submitted commands */
  waitForGpuCommandsComplete: () => Promise<void>;
  /**
   * As `waitForGpuCommandsComplete`, for what asks after every frame: resolves up to some ms late where the GPU has to
   * be asked again and again (WebGL2). Undefined where only waiting for it tells (WebGL1)
   */
  watchGpuCommands?: () => Promise<void>;
  /**
   * Keeps the image of the canvas across frames, for several Canvas3D instances drawing parts of it: a frame of one
   * leaves those of the others. Only where presenting drops it: WebGL has `preserveDrawingBuffer`
   */
  setPreserveDrawingBuffer?: (value: boolean) => void;
  /**
   * The drawing buffer's range (`DisplayRange`), switched at runtime. Returns the range in effect: `extended` only where
   * the canvas confirms it (WebGPU: an `rgba16float` canvas with extended tone mapping, read back by
   * `getConfiguration`; without a canvas, a half-float drawing buffer), `standard` otherwise; a canvas without a size
   * confirms it once configured (`getDisplayRange`). None on WebGL (no
   * browser shows a WebGL canvas above white): standard
   */
  setDisplayRange?: (range: DisplayRange) => DisplayRange;
  /**
   * The drawing buffer's range in effect now: `setDisplayRange`'s, or standard where the canvas did not confirm it once
   * configured (a canvas without a size is configured on its first frame)
   */
  getDisplayRange?: () => DisplayRange;
  /**
   * Reads the color attachment of `target` as rgba8 in a rectangle with a top-left origin, rows top to bottom.
   * Ends the open render pass.
   */
  readRenderTarget: (target: RenderTarget, x: number, y: number, width: number, height: number) => Promise<Uint8Array>;
  /**
   * Reads an rgba8 2d texture in a rectangle with a top-left origin, rows top to bottom; the read is ordered after
   * the commands recorded so far. Ends the open render pass.
   */
  readTextureAsync: (texture: Texture, x: number, y: number, width: number, height: number) => Promise<Uint8Array>;
  /**
   * Reads a whole 2d color texture in data order (texel row 0 first, as `load` uploads), four values per texel
   * (single-channel formats in `r`): bytes for `ubyte` textures, floats for `float` and `fp16` textures. The read is
   * ordered after the commands recorded so far. Ends the open render pass. For data written by `load` or compute
   * kernels; rendered content is stored with the backend's framebuffer origin (rows flipped between WebGL and
   * WebGPU), read it with `readTextureAsync`.
   */
  readTextureData: (texture: Texture) => Promise<TextureData>;
  /** A reader for repeated reads of the same rectangle of textures (e.g. picking, Hi-Z), see `TextureReader` */
  createTextureReader: <F extends TextureReadFormat = 'rgba8'>(
    options?: TextureReaderOptions<F>,
  ) => TextureReader<TextureReadArray<F>>;

  destroy: (options?: GraphicsDestroyOptions) => void;
}

export interface GraphicsDestroyOptions {
  /** WebGL: keeps the context of the canvas usable instead of forcing its loss (which helps garbage collection) */
  readonly doNotForceWebGLContextLoss?: boolean;
  /**
   * The context was lost and is replaced by a new one on the same canvas: released without GPU calls (its objects
   * belong to the lost context) and the canvas kept usable
   */
  readonly lost?: boolean;
}

/**
 * In debug mode, logs what a new graphics context supports: the neutral part (backend, capabilities, limits) and the
 * backend's own (e.g. WebGL parameters and extensions, WebGPU adapter info and device limits)
 */
export function logGraphicsContextInfo(ctx: GraphicsContext, backendInfo: Record<string, unknown>) {
  if (!isDebugMode) return;
  const { capabilities } = ctx;
  console.log({
    graphics: { backend: capabilities.backend, capabilities, limits: ctx.resources.limits },
    [capabilities.backend]: backendInfo,
  });
}
