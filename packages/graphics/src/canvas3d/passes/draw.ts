/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Áron Samuel Kovács <aron.kovacs@mail.muni.cz>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { GraphicsContext, HostDrawDepth, RenderPassTarget, RenderTargetType } from '@molstar/graphics/gl/context';
import type { LayerPoint } from '../layers.js';
import { RenderState } from '@molstar/graphics/gl/render-state';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import {
  type ColorSpace,
  getDisplayLight,
  getTransformedLightDirection,
  type Renderer,
  type RendererProps,
} from '@molstar/graphics/gl/renderer';
import type { Color } from '@molstar/core/util/color';
import type { Scene } from '@molstar/graphics/gl/scene';
import type { Texture } from '@molstar/graphics/gl/texture';
import type { ICamera } from '../camera.js';
import { Viewport } from '../camera/util.js';
import { ValueCell } from '@molstar/core/util';
import { Mat4, Vec2 } from '@molstar/core/math/linear-algebra';

import { StereoCamera } from '../camera/stereo.js';
import type { WboitPass } from './wboit.js';
import type { DpoitPass } from './dpoit.js';
import type { PassRegistry } from './pass-set.js';
import { PostprocessingPass, type PostprocessingProps } from './postprocessing.js';
import { EffectChain } from '../effects/chain.js';
import type { ComposeProducer } from '../effects/compose.js';
import type { EffectLight, ScreenEffect } from '../effects/effect.js';
import type { EffectList } from '../effects/effect-list.js';
import type { EffectPhase } from '../effects/effect.js';
import type { EffectPriority } from '../effects/effect-order.js';
import type { ComposeIO } from '../effects/compose.js';
import { MarkingPass, type MarkingProps, type MarkingShading, SingleSample } from './marking.js';
import { type CopyRenderable, createCopyRenderable } from '@molstar/graphics/gl/compute/util';
import { isDebugMode, isTimingMode } from '@molstar/core/util/debug';
import type { AssetManager } from '@molstar/core/util/assets';
import type { VolumePass } from './volume.js';
import type { SplatLightPass } from './splat-light.js';
import { OverlayPass } from './overlay.js';
import type { ClipGhostOption, ClipGhostPass } from './clip-ghost.js';
import type { RenderContext } from '../util.js';
import { createPrepareBuilder, type PassBuilder } from './pass-builder.js';
import { ImageTiles } from './image-tiles.js';
import { FrameContext } from './frame-context.js';
import type { PassTargets } from './pass-targets.js';
import { colorEncoding, FrameProductTable, type FrameProducts } from './products.js';
import { getHdrColorType, isHdrRequired } from './hdr.js';
import { createRenderPassAttachments, type RenderPassAttachments } from '@molstar/graphics/gl/render-pass-attachments';

type Props = {
  postprocessing: PostprocessingProps;
  marking: MarkingProps;
  clipGhost: ClipGhostOption;
  transparentBackground: boolean;
  dpoitIterations: number;
  /** see `Canvas3DParams.volumeResolutionScale` */
  volumeResolutionScale: number;
};

export type TransparencyMode = 'wboit' | 'dpoit' | 'blended';

/** The depth a target draws with in the draw pass (`DrawPass.pass`) */
type TargetDepth = 'own' | 'none' | 'opaque-texture' | 'color-renderbuffer';

/**
 * What a frame of a view draws, decided before its parts (`DrawPass.planFrame`): what follows the scene (the output
 * chain, the helpers' overlay, marking, the output) decides where the scene draws
 */
export interface FrameSpec {
  /** the background left transparent (`Canvas3DProps.transparentBackground`, or composited by bloom) */
  transparentBackground: boolean;
  /** marking left to the caller (a multi-sampled frame's), or drawn as if objects were marked (preparing it) */
  skipMarking: boolean;
  asIfMarked: boolean;
  /** the scene has volumes (drawn by the volume pass, or in the transparency mode) */
  volumes: boolean;
  /** the helpers' overlay layer is on (its occlusion reads the opaque depth texture) */
  overlayLayer: boolean;
  /** the helpers' overlay draws (`OverlayPass.isEnabled`) */
  overlay: boolean;
  /** the clip ghost draws */
  clipGhost: boolean;
  /** splats add their light (`SplatLightPass`): summed apart, by the opaque depth's texture */
  splatLight: boolean;
  /** the post-processing pass composes the scene (SSAO, outlines, shadows, bloom, the background) */
  postprocessing: boolean;
  /** an effect of the output chain draws in the view's phase */
  chain: boolean;
  /**
   * an effect under the helpers draws (the image stages, DOF; one `belowHelpers`, pixelation): the chain draws the
   * overlay after it (`EffectChain.drawsHelpers`)
   */
  imageStage: boolean;
  /** marking is presented over the image */
  marking: boolean;
  /** the finished image is readable (not only in the drawing buffer): a target output, or marking over it */
  offscreen: boolean;
  /** the transparency mode drawn: WBOIT, DPOIT, else blended */
  wboit: boolean;
  dpoit: boolean;
  /** the scene blended straight into the drawing buffer: nothing that follows reads it */
  direct: boolean;
  /** the type of the scene's colour targets, switched to by `planScene` (`PassBuilder.setType`) */
  colorType: RenderTargetType;
}

/**
 * A host's frame of a view (`Canvas3D.renderView`'s `plan`): the draw pass's parts in its order, per eye, with its own
 * draws between them (`DrawPass.planFrame`)
 */
export type ViewPlan = (b: PassBuilder, view: RenderContext<ICamera>, props: Props, draw: DrawPass) => void;

/** a view without an effect list (`RenderContext.effects`) draws none */
const NoEffects: readonly ScreenEffect[] = [];
const NoProducers: readonly ComposeProducer[] = [];

export class DrawPass {
  /** the pyramid builder of the eye being planned (`RenderContext.occlusion`) where it can read the opaque depth */
  private occlusion: RenderContext['occlusion'];
  /** the skipped draws (`GraphicsStats.skippedDraws`) when the eye began: its opaque depth complete while unchanged */
  private skippedDraws = 0;
  /**
   * Whether the last eye drew its opaque depth into `depthTextureOpaque`: not where it drew straight to the drawing
   * buffer, which leaves the texture with an earlier frame's depth (the Hi-Z levels are built from it)
   */
  opaqueDepthDrawn = false;
  /** the opaque depth of the last eye drawn, for marking (`getMarkingOpaqueDepth`) */
  private markingOpaqueDepth: Texture | null = null;
  /** the camera jitter that depth was drawn with, in pixels */
  private readonly markingOpaqueDepthJitter = Vec2();
  private readonly graphics: GraphicsContext;
  private readonly drawTarget: RenderTarget;
  /** what the last frame drawn drew (`plan`); of stereo's eyes both, side by side in the same textures */
  private readonly _products = new FrameProductTable();
  /**
   * the products of the plan being made, drawing or preparing (what the chain's effects read); `products` gets them
   * when a frame was drawn
   */
  private readonly planned = new FrameProductTable();
  get products(): FrameProducts {
    return this._products;
  }
  /** the products of the last plan, drawing or preparing: what a caller's chain over its image reads (`planChain`) */
  get plannedProducts(): FrameProducts {
    return this.planned;
  }

  readonly colorTarget: RenderTarget;
  readonly transparentColorTarget: RenderTarget;
  /** the colour targets' type while HDR is required (`getHdrColorType`): `uint8` where the context has no half-float */
  private readonly hdrColorType: RenderTargetType;
  readonly depthTextureTransparent: Texture;
  readonly depthTextureOpaque: Texture;

  readonly packedDepth: boolean;

  readonly depthTargetTransparent: RenderTarget;
  private depthTargetOpaque: RenderTarget | null;

  private copyFbo: CopyRenderable;
  private readonly renderBuilder: PassBuilder;

  // the optional passes of the context's set (`passes`), made on first use (their programs linked only where they
  // draw), at the current size; read where the set has them (an absent one falls back: `resolveTransparency`,
  // `renderVolumes`, `isClipGhostEnabled`)
  private _wboit: WboitPass | undefined;
  private _dpoit: DpoitPass | undefined;
  private _volume: VolumePass | undefined;
  private _clipGhost: ClipGhostPass | undefined;
  private _splatLight: SplatLightPass | undefined;
  /** the pass of `kind` of the set, an error where absent: read only where the set has it */
  private passOf<K extends 'wboit' | 'dpoit' | 'volume' | 'clipGhost' | 'splatLight'>(kind: K) {
    const pass = this.passes.get(kind);
    if (!pass) throw new Error(`no ${kind} pass in the context's passes`);
    return pass as NonNullable<typeof pass>;
  }
  get wboit() {
    const Wboit = this.passOf('wboit');
    return (this._wboit ??= new Wboit(
      this.targets,
      this.colorTarget.getWidth(),
      this.colorTarget.getHeight(),
      this.depthTargetTransparent.depthRenderbuffer!,
    ));
  }
  get dpoit() {
    const Dpoit = this.passOf('dpoit');
    return (this._dpoit ??= new Dpoit(
      this.targets,
      this.colorTarget.getWidth(),
      this.colorTarget.getHeight(),
      this.depthTargetTransparent.depthRenderbuffer!,
    ));
  }
  get volume() {
    const Volume = this.passOf('volume');
    return (this._volume ??= new Volume(this.targets));
  }
  get clipGhost() {
    const ClipGhost = this.passOf('clipGhost');
    return (this._clipGhost ??= new ClipGhost(
      this.graphics,
      this.targets,
      this.colorTarget.getWidth(),
      this.colorTarget.getHeight(),
      this.depthTextureOpaque,
    ));
  }
  get splatLight() {
    const SplatLight = this.passOf('splatLight');
    return (this._splatLight ??= new SplatLight(
      this.targets,
      this.colorTarget.getWidth(),
      this.colorTarget.getHeight(),
    ));
  }
  readonly marking: MarkingPass;
  readonly postprocessing: PostprocessingPass;
  /** marking's shading with SSAO (`getMarkingShading`), made again where its textures changed (another producer's) */
  private ssaoShading: Extract<MarkingShading, { name: 'ssao' }> | undefined;
  /** the output chain's effects (`EffectChain`): DOF, antialiasing, sharpening */
  readonly chain: EffectChain;
  readonly overlay: OverlayPass;
  /**
   * The context of the tiled image this pass renders a tile of (`ImagePass.getPixels`): its passes read it where their
   * reads leave the tile (SSAO's samples, bloom's coarse levels); none but while a tiled image renders its tiles
   */
  frameContext: FrameContext | undefined = undefined;
  /**
   * Whether this render is a tiled image's gathering pass (`FrameContext.gathering`): the scene's passes and the
   * gathering producer only (`planEye`, `renderPostprocessing`), its image not read
   */
  private get gathering() {
    return !!this.frameContext?.gathering;
  }
  /** the target the last eye's finished image is in (`_renderOutput`), none where it was drawn into the drawing buffer */
  private imageTarget: RenderTarget | undefined;
  /** the eye the chain draws the helpers' overlay for (`drawOverlay`), while it plans */
  private overlayContext: RenderContext<ICamera> | undefined;
  /** the products the chain planned with reads (`planChain`), for the host's layer after its image stage */
  private overlayProducts: FrameProducts | undefined;
  /**
   * the helpers' overlay over the image stage's result (`EffectChain.plan`'s `afterImage`), then the host's
   * (`afterScene`, `Canvas3DLayers`); made once
   */
  private readonly drawOverlay = (b: PassBuilder, target: RenderTarget) => {
    const ctx = this.overlayContext!;
    // after the image stages: after the output step, in sRGB values whatever the colour space
    ctx.renderer.withDisplayColors(() => this.overlay.render(b, ctx, target, this.depthTextureOpaque));
    this.drawLayer(b, ctx, 'afterScene', target, 'read-only', this.overlayProducts, this.overlayIllumination);
  };
  /** whether the chain planned is illumination's (`planChain`): the layer drawn after its image stage told so */
  private overlayIllumination = false;
  /** the eye being planned (`planEye`), for the host's layer inside the scene (`drawOpaqueLayer`) */
  private layerContext: RenderContext<ICamera> | undefined;
  /** the frame's spec (`planFrame`): one object, filled per frame */
  private readonly spec: FrameSpec = {
    colorType: 'uint8',
    transparentBackground: false,
    skipMarking: false,
    asIfMarked: false,
    volumes: false,
    overlayLayer: false,
    overlay: false,
    clipGhost: false,
    splatLight: false,
    postprocessing: false,
    chain: false,
    imageStage: false,
    marking: false,
    offscreen: false,
    wboit: false,
    dpoit: false,
    direct: false,
  };
  /** whether the eye planned draws straight into the drawing buffer: its depth is the scene's */
  private direct = false;
  private _screenEffects: readonly ScreenEffect[] = NoEffects;
  /** the output chain's effects of the view planned (`useEffects`), in their order */
  get screenEffects() {
    return this._screenEffects;
  }

  /**
   * The host's draw at `point` (`Canvas3DLayers`) into `target`: with the opaque depth attached (`depth` other than
   * `'none'`; the drawing buffer with its own, the scene's only where the eye drew straight into it), or without;
   * per eye in stereo
   */
  drawLayer(
    b: PassBuilder,
    ctx: Pick<RenderContext<ICamera | StereoCamera>, 'helper' | 'camera'>,
    point: LayerPoint,
    target: RenderTarget | 'drawing-buffer',
    depth: HostDrawDepth,
    products?: FrameProducts,
    illumination = false,
    /** the target in linear light (`LayerDraw.linear`) */
    linear = false,
  ) {
    const { layers } = ctx.helper;
    if (!b.drawing || !layers.has(point)) return;
    const drawingBuffer = target === 'drawing-buffer' || target === this.drawTarget;
    if (drawingBuffer && !this.direct) depth = 'none';
    const pass = drawingBuffer
      ? 'drawing-buffer'
      : this.pass(target as RenderTarget, depth === 'none' ? 'none' : this.opaqueDepth);
    const { camera } = ctx;
    if (camera instanceof StereoCamera) {
      layers.draw(b, this.graphics, point, pass, camera.left, depth, illumination, products, linear);
      layers.draw(b, this.graphics, point, pass, camera.right, depth, illumination, products, linear);
    } else {
      layers.draw(b, this.graphics, point, pass, camera, depth, illumination, products, linear);
    }
  }

  /**
   * The host's draw inside the scene (`afterOpaque`) into `target` with the opaque depth written; not where that depth
   * is packed into colour (the drawing buffer aside). Returns whether it drew: the open pass ended
   */
  private drawOpaqueLayer(b: PassBuilder, target: RenderPassTarget) {
    const ctx = this.layerContext;
    if (!ctx || !b.drawing || !ctx.helper.layers.has('afterOpaque')) return false;
    if (this.packedDepth && target !== this.drawTarget) return false;
    const linear = ctx.renderer.props.colorSpace === 'linear';
    ctx.helper.layers.draw(b, this.graphics, 'afterOpaque', target, ctx.camera, 'read-write', false, undefined, linear);
    return true;
  }
  /** what the compose producers read (`ComposeIO`), set per plan: one object, no allocation per frame */
  private readonly composeIO: { -readonly [K in keyof ComposeIO]: ComposeIO[K] };
  /** whether this frame draws an overlay */
  private overlayEnabled = false;
  /** whether this frame draws the ghost of what clip objects remove (`ClipGhostPass`) */
  private clipGhostEnabled = false;
  /** `Props.volumeResolutionScale` of the eye planned */
  private volumeScale = 1;

  private transparencyMode: TransparencyMode = 'blended';
  /** `transparency` as this context draws it: blended where the mode is not supported */
  resolveTransparency(transparency: TransparencyMode): TransparencyMode {
    // the passes' support without making them
    // absent from the set: as unsupported
    const Wboit = this.passes.get('wboit');
    const Dpoit = this.passes.get('dpoit');
    if (transparency === 'wboit' && !Wboit?.isSupported(this.graphics)) return 'blended';
    if (transparency === 'dpoit' && !Dpoit?.isSupported(this.graphics)) return 'blended';
    return transparency;
  }
  /** the mode last set (`setTransparency`), resolved again where the set changed (`syncPasses`) */
  private requestedTransparency: TransparencyMode = 'blended';
  /** The mode last set (`setTransparency`), before it is resolved (`transparency`) */
  get requestedMode() {
    return this.requestedTransparency;
  }
  private passesVersion = -1;
  /** The transparency mode resolved again where the set of passes changed since (a mode's pass added or removed) */
  syncPasses() {
    if (this.passesVersion === this.passes.version) return;
    this.passesVersion = this.passes.version;
    // an instance of a class the set no longer has (removed, or replaced by another): made again on its next use
    const { passes } = this;
    const stale = (pass: object | undefined, kind: 'wboit' | 'dpoit' | 'volume' | 'clipGhost' | 'splatLight') => {
      const Pass = passes.get(kind);
      return !!pass && !(Pass && pass instanceof Pass);
    };
    if (stale(this._wboit, 'wboit')) {
      this._wboit!.dispose();
      this._wboit = undefined;
    }
    if (stale(this._dpoit, 'dpoit')) {
      this._dpoit!.dispose();
      this._dpoit = undefined;
    }
    if (stale(this._volume, 'volume')) {
      this._volume!.dispose();
      this._volume = undefined;
    }
    if (stale(this._clipGhost, 'clipGhost')) {
      this._clipGhost!.dispose();
      this._clipGhost = undefined;
    }
    if (stale(this._splatLight, 'splatLight')) {
      this._splatLight!.dispose();
      this._splatLight = undefined;
    }
    this.setTransparency(this.requestedTransparency);
  }
  /** Whether frames with `option` draw the clip ghost of `scene`: never where the set has no clip ghost pass */
  isClipGhostEnabled(option: ClipGhostOption, scene: Scene) {
    return this.passes.get('clipGhost')?.isEnabled(option, scene) ?? false;
  }
  setTransparency(transparency: TransparencyMode) {
    this.requestedTransparency = transparency;
    this.passesVersion = this.passes.version;
    this.transparencyMode = this.resolveTransparency(transparency);
    if (isDebugMode && this.transparencyMode !== transparency) {
      console.log(`Missing "${transparency}" support, falling back to "blended".`);
    }
    this.resetTransparencyAttachments();
  }
  /** the attachments of a target with a depth other than its own, by target and depth */
  private readonly depthPasses = new Map<RenderTarget, Map<TargetDepth, RenderPassAttachments>>();
  /**
   * The opaque depth as the passes after the opaque pass draw with it: the depth texture, or with packed depth the
   * color target's depth-stencil (the opaque pass's own)
   */
  private readonly opaqueDepth: TargetDepth;

  /**
   * `target` drawing with `depth`: its own (as created), none, the opaque depth texture, or the color target's
   * depth-stencil; itself where that is its own, else attachments naming it
   */
  private pass(target: RenderTarget, depth: TargetDepth): RenderPassTarget {
    // the color target's own depth is its depth-stencil, a target without depth draws without one
    if (depth === 'color-renderbuffer' && target === this.colorTarget) depth = 'own';
    if (depth === 'none' && !target.depthRenderbuffer) depth = 'own';
    // the drawing buffer takes no other attachment
    if (depth === 'own' || target === this.drawTarget) return target;
    let passes = this.depthPasses.get(target);
    if (!passes) this.depthPasses.set(target, (passes = new Map()));
    let pass = passes.get(depth);
    if (!pass) {
      const attachment =
        depth === 'opaque-texture'
          ? this.depthTextureOpaque
          : depth === 'color-renderbuffer'
            ? (this.colorTarget.depthRenderbuffer ?? undefined)
            : undefined;
      pass = createRenderPassAttachments(this.graphics.resources, [target.texture], attachment);
      passes.set(depth, pass);
    }
    return pass;
  }

  private resetTransparencyAttachments() {
    this.marking.invalidate();
  }
  /**
   * Runs `plan` with the passes planning for `transparency` (as this context draws it) instead of the current mode,
   * e.g. to prepare for props not set yet; the current mode is restored after
   */
  withTransparency<T>(transparency: TransparencyMode, plan: () => T): T {
    const mode = this.resolveTransparency(transparency);
    const current = this.transparencyMode;
    if (mode === current) return plan();
    this.transparencyMode = mode;
    this.resetTransparencyAttachments();
    try {
      return plan();
    } finally {
      this.transparencyMode = current;
      this.resetTransparencyAttachments();
    }
  }
  get transparency() {
    return this.transparencyMode;
  }

  constructor(
    /** the targets of this pass and of the passes drawn with it, see `PassTargets` */
    readonly targets: PassTargets,
    assetManager: AssetManager,
    width: number,
    height: number,
    transparency: 'wboit' | 'dpoit' | 'blended',
    /** the optional passes drawn with (the context's, `Canvas3DContext.Attribs.passes`) */
    readonly passes: PassRegistry,
  ) {
    const graphics = (this.graphics = targets.graphics);
    const { capabilities } = graphics;
    this.drawTarget = graphics.createDrawTarget();
    this.hdrColorType = getHdrColorType(graphics);
    this.colorTarget = targets.createRenderTarget(width, height, 'depth-stencil', 'uint8', 'linear');
    this.transparentColorTarget = targets.createRenderTarget(width, height, 'none', 'uint8', 'linear');

    this.packedDepth = !capabilities.depthTexture;
    this.opaqueDepth = this.packedDepth ? 'color-renderbuffer' : 'opaque-texture';

    this.depthTargetTransparent = targets.createRenderTarget(width, height, 'depth-stencil', 'uint8', 'nearest');
    this.depthTextureTransparent = this.depthTargetTransparent.texture;

    this.depthTargetOpaque = this.packedDepth ? targets.createRenderTarget(width, height, 'depth-stencil') : null;

    this.depthTextureOpaque = this.depthTargetOpaque
      ? this.depthTargetOpaque.texture
      : targets.texture('image-depth', 'depth-stencil', 'float-stencil', 'nearest');
    if (!this.packedDepth) {
      this.depthTextureOpaque.define(width, height);
    }

    // the transparency and marking passes draw with the depth-stencil buffer of the transparent depth target, used
    // before them in a frame: for the caps' stencil and the depth impostors write, not read across the passes
    const transparencyDepthStencil = this.depthTargetTransparent.depthRenderbuffer!;
    this.marking = new MarkingPass(targets, width, height, transparencyDepthStencil);
    this.postprocessing = new PostprocessingPass(graphics, assetManager, this);
    this.chain = new EffectChain(targets, [], width, height);
    this.overlay = new OverlayPass(targets, width, height, this.depthTextureTransparent);

    this.composeIO = {
      renderer: undefined as unknown as Renderer,
      camera: undefined as unknown as ICamera,
      scene: undefined as unknown as Scene,
      path: 'draw',
      phase: 'compose',
      input: 0,
      ignoreOutline: false,
      reuseOcclusion: false,
      color: this.colorTarget.texture,
      colorTarget: this.colorTarget,
      transparentColor: this.transparentColorTarget.texture,
      opaqueFogged: true,
      blendTransparency: false,
      clearTransparentDepth: false,
    };
    this.copyFbo = createCopyRenderable(graphics, this.colorTarget.texture);
    this.renderBuilder = targets.createRenderBuilder();

    this.setTransparency(transparency);
  }

  getByteCount() {
    return (
      this.drawTarget.getByteCount() +
      this.colorTarget.getByteCount() +
      this.transparentColorTarget.getByteCount() +
      this.depthTargetTransparent.getByteCount() +
      (this.depthTargetOpaque ? this.depthTargetOpaque.getByteCount() : this.depthTextureOpaque.getByteCount()) +
      (this._wboit?.getByteCount() ?? 0) +
      (this._dpoit?.getByteCount() ?? 0) +
      this.marking.getByteCount() +
      this.postprocessing.getByteCount() +
      this.chain.getByteCount() +
      (this._volume?.getByteCount() ?? 0) +
      this.overlay.getByteCount() +
      (this._clipGhost?.getByteCount() ?? 0) +
      (this._splatLight?.getByteCount() ?? 0)
    );
  }

  setSize(width: number, height: number) {
    const w = this.colorTarget.getWidth();
    const h = this.colorTarget.getHeight();

    if (width !== w || height !== h) {
      this.colorTarget.setSize(width, height);
      this.depthTargetTransparent.setSize(width, height);
      this.transparentColorTarget.setSize(width, height);

      if (this.depthTargetOpaque) {
        this.depthTargetOpaque.setSize(width, height);
      } else {
        this.depthTextureOpaque.define(width, height);
      }

      ValueCell.update(this.copyFbo.values.uTexSize, Vec2.set(this.copyFbo.values.uTexSize.ref.value, width, height));
    }

    if (this._wboit?.supported) this._wboit.setSize(width, height);
    if (this._dpoit?.supported) this._dpoit.setSize(width, height);

    this.marking.setSize(width, height);
    this.postprocessing.setSize(width, height);
    this.chain.setSize(width, height);
    this.overlay.setSize(width, height);
    this._clipGhost?.setSize(width, height);
    this._splatLight?.setSize(width, height);
  }

  /** The emissive objects into `target` (bloom's emissive mode), occluded by the opaque depth */
  renderEmissive(
    b: PassBuilder,
    renderer: Renderer,
    camera: ICamera,
    scene: Scene,
    target: RenderTarget,
    transparency: boolean,
  ): void {
    b.begin(target, { label: 'emissive' });
    // (0,0,0,0) clear so the MAX blend in renderEmissiveTransparent isn't polluted by a white clear
    if (b.drawing) renderer.clear(false, true, true);
    // occlude emitters against real opaque depth so glow can't bleed through opaque foreground; packed depth builds its own
    const occludeWithOpaqueDepth = !this.packedDepth;
    if (occludeWithOpaqueDepth) {
      b.begin(this.pass(target, 'opaque-texture'), { label: 'emissive' });
    }
    // an opaque scene writes no transparent depth: the target holds an earlier scene's, which would dim the emitters
    const blockers = scene.opacityAverage < 1 ? this.depthTextureTransparent : null;
    b.renderer({ name: 'emissiveOpaque', occludeWithOpaqueDepth }, scene.primitives, () =>
      renderer.renderEmissiveOpaque(scene.primitives, camera, blockers, occludeWithOpaqueDepth),
    );
    if (transparency && scene.opacityAverage < 1) {
      b.renderer({ name: 'emissiveTransparent' }, scene.primitives, () =>
        renderer.renderEmissiveTransparent(scene.primitives, camera, this.depthTextureTransparent),
      );
    }
  }

  /**
   * The transparent emitters alone into `target` (cleared to zero), behind the opaque scene's depth (attached): their
   * light dimmed behind a transparent surface in front of them, as in `renderEmissive`
   */
  renderEmissiveTransparentOnly(
    b: PassBuilder,
    renderer: Renderer,
    camera: ICamera,
    scene: Scene,
    target: RenderTarget,
  ): void {
    b.begin(target, { label: 'emissive transparent' });
    if (b.drawing) renderer.clear(false, true, true);
    b.begin(this.pass(target, this.opaqueDepth), { label: 'emissive transparent' });
    b.renderer({ name: 'emissiveTransparent' }, scene.primitives, () =>
      renderer.renderEmissiveTransparent(scene.primitives, camera, this.depthTextureTransparent),
    );
  }

  private renderPostprocessing(
    b: PassBuilder,
    renderer: Renderer,
    camera: ICamera,
    scene: Scene,
    transparentBackground: boolean,
    postprocessingProps: PostprocessingProps,
  ) {
    const { postprocessing } = this;
    const io = this.composeIO;
    io.renderer = renderer;
    io.camera = camera;
    io.scene = scene;
    // opaque only: the transparent targets are neither drawn nor read
    io.blendTransparency = scene.opacityAverage < 1;
    io.reuseOcclusion = postprocessing.reusesOcclusion;
    // a tiled image's gathering pass: the gathering producer alone, nothing composed (its image not read)
    if (this.gathering) {
      postprocessing.producers.plan(b, io, postprocessingProps, FrameContext.Gatherer);
      return;
    }
    postprocessing.producers.plan(b, io, postprocessingProps);
    const { backgroundColor, colorSpace } = renderer.props;
    postprocessing.render(b, camera, scene, transparentBackground, backgroundColor, colorSpace, postprocessingProps);
  }

  /**
   * Draws the volumes onto `target`: at the reduced resolution (`VolumePass`) composited without depth (the pass reads
   * the opaque depth), or as the transparency mode draws them at the full size, with `depth`
   */
  private renderVolumes(
    b: PassBuilder,
    renderer: Renderer,
    camera: ICamera,
    scene: Scene,
    target: RenderTarget,
    depth: TargetDepth,
  ) {
    // without the volume pass, at the full size
    if (this.passes.get('volume')?.isEnabled(this.volumeScale, this.packedDepth)) {
      this.volume.render(
        b,
        renderer,
        camera,
        scene,
        this.depthTextureOpaque,
        target,
        this.volumeScale,
        this.transparencyMode,
        this.pass(target, 'none'),
      );
    } else if (this.transparencyMode === 'wboit' && this.wboit.supported) {
      // a weighted blended layer of their own
      this.wboit.bind(b);
      b.renderer({ name: 'wboitTransparent' }, scene.volumes, () =>
        renderer.renderWboitTransparent(scene.volumes, camera, this.depthTextureOpaque),
      );
      b.begin(this.pass(target, depth), { label: 'wboit evaluate' });
      this.wboit.render(b);
    } else {
      b.begin(this.pass(target, depth), { label: 'volume' });
      b.renderer({ name: 'volume' }, scene.volumes, () =>
        renderer.renderVolume(scene.volumes, camera, this.depthTextureOpaque),
      );
    }
  }

  /**
   * Whether a pass of this frame reads the transparent depth: a post-processing pass, the overlay's occlusion, or the
   * ghost's composite
   */
  private isTransparentDepthRequired(scene: Scene, props: PostprocessingProps) {
    return (
      ((this.overlayEnabled || this.clipGhostEnabled) && scene.opacityAverage < 1) ||
      PostprocessingPass.isTransparentDepthRequired(scene, props, this._screenEffects)
    );
  }

  private _renderDpoit(
    b: PassBuilder,
    renderer: Renderer,
    camera: ICamera,
    scene: Scene,
    iterations: number,
    transparentBackground: boolean,
    postprocessingProps: PostprocessingProps,
  ) {
    if (!this.dpoit.supported) throw new Error('expected dpoit to be supported');

    b.begin(this.pass(this.colorTarget, 'opaque-texture'), { label: 'opaque' });
    if (b.drawing) renderer.clear(true);

    // render opaque primitives
    if (scene.hasOpaque) {
      b.renderer({ name: 'opaque' }, scene.primitives, () => renderer.renderOpaque(scene.primitives, camera));
      this.planOpaqueSecond(b, renderer, camera, scene, this.colorTarget, 'opaque-texture');
    }
    // the host's opaque content: the transparent passes begin their own
    this.drawOpaqueLayer(b, this.pass(this.colorTarget, 'opaque-texture'));

    if (this.isTransparentDepthRequired(scene, postprocessingProps)) {
      b.begin(this.depthTargetTransparent, { label: 'transparent depth' });
      if (b.drawing) renderer.clearDepth(true);
      if (scene.opacityAverage < 1) {
        b.renderer({ name: 'depthTransparent' }, scene.primitives, () =>
          renderer.renderDepthTransparent(scene.primitives, camera, this.depthTextureOpaque),
        );
      }
    }

    // render transparent primitives
    const isPostprocessingEnabled = PostprocessingPass.isEnabled(scene, postprocessingProps);
    const hasVolumes = scene.volumes.renderables.length > 0;
    const hasTransparent = scene.opacityAverage < 1;
    if (hasTransparent) {
      const target = isPostprocessingEnabled ? this.transparentColorTarget : this.colorTarget;
      if (isPostprocessingEnabled && b.drawing) {
        b.begin(this.pass(target, 'none'), { label: 'transparent clear' });
        renderer.clear(false, false, true);
      }

      // volumes under the transparent primitives (one layer, not split at their surfaces)
      if (hasVolumes) this.renderVolumes(b, renderer, camera, scene, target, 'none');

      const dpoitTextures = this.dpoit.bind(b);
      b.renderer({ name: 'dpoitTransparent' }, scene.primitives, () =>
        renderer.renderDpoitTransparent(scene.primitives, camera, this.depthTextureOpaque, dpoitTextures),
      );

      // preparing: one peeling layer draws as all of them
      const layers = b.drawing ? iterations : Math.min(iterations, 1);
      for (let i = 0; i < layers; i++) {
        if (isTimingMode && b.drawing) this.graphics.timer.group('DpoitPass.layer');
        const dpoitTextures = this.dpoit.bindDualDepthPeeling(b);
        b.renderer({ name: 'dpoitTransparent' }, scene.primitives, () =>
          renderer.renderDpoitTransparent(scene.primitives, camera, this.depthTextureOpaque, dpoitTextures),
        );

        if (iterations > 1) {
          b.begin(this.pass(target, 'none'), { label: 'dpoit blend back' });
          this.dpoit.renderBlendBack(b);
        }
        if (isTimingMode && b.drawing) this.graphics.timer.groupEnd('DpoitPass.layer');
      }

      // evaluate dpoit
      b.begin(this.pass(target, 'none'), { label: 'dpoit evaluate' });
      this.dpoit.render(b);
      this.renderGaussianSplats(b, renderer, camera, scene, target);
      this.renderSplatLight(b, renderer, camera, scene, this.pass(target, 'none'), transparentBackground);
    }

    if (PostprocessingPass.isEnabled(scene, postprocessingProps)) {
      this.renderPostprocessing(b, renderer, camera, scene, transparentBackground, postprocessingProps);
    }

    // without transparent primitives, volumes over the postprocessed image
    if (hasVolumes && !hasTransparent) {
      const target = isPostprocessingEnabled ? this.postprocessing.target : this.colorTarget;
      this.renderVolumes(b, renderer, camera, scene, target, 'none');
    }
  }

  private _renderWboit(
    b: PassBuilder,
    renderer: Renderer,
    camera: ICamera,
    scene: Scene,
    transparentBackground: boolean,
    postprocessingProps: PostprocessingProps,
  ) {
    if (!this.wboit.supported) throw new Error('expected wboit to be supported');

    b.begin(this.pass(this.colorTarget, 'opaque-texture'), { label: 'opaque' });
    if (b.drawing) renderer.clear(true);

    // render opaque primitives
    if (scene.hasOpaque) {
      b.renderer({ name: 'opaque' }, scene.primitives, () => renderer.renderOpaque(scene.primitives, camera));
      this.planOpaqueSecond(b, renderer, camera, scene, this.colorTarget, 'opaque-texture');
    }
    // the host's opaque content: the transparent passes begin their own
    this.drawOpaqueLayer(b, this.pass(this.colorTarget, 'opaque-texture'));

    if (this.isTransparentDepthRequired(scene, postprocessingProps)) {
      b.begin(this.depthTargetTransparent, { label: 'transparent depth' });
      if (b.drawing) renderer.clearDepth(true);
      if (scene.opacityAverage < 1) {
        b.renderer({ name: 'depthTransparent' }, scene.primitives, () =>
          renderer.renderDepthTransparent(scene.primitives, camera, this.depthTextureOpaque),
        );
      }
    }

    // render transparent primitives
    const isPostprocessingEnabled = PostprocessingPass.isEnabled(scene, postprocessingProps);
    const hasVolumes = scene.volumes.renderables.length > 0;
    const hasTransparent = scene.opacityAverage < 1;
    if (hasTransparent) {
      const target = isPostprocessingEnabled ? this.transparentColorTarget : this.colorTarget;
      const depth = target === this.colorTarget ? 'opaque-texture' : 'none';
      if (isPostprocessingEnabled && b.drawing) {
        b.begin(this.pass(target, 'none'), { label: 'transparent clear' });
        renderer.clear(false, false, true);
      }

      // volumes under the transparent primitives (one layer, not split at their surfaces)
      if (hasVolumes) this.renderVolumes(b, renderer, camera, scene, target, depth);

      this.wboit.bind(b);
      b.renderer({ name: 'wboitTransparent' }, scene.primitives, () =>
        renderer.renderWboitTransparent(scene.primitives, camera, this.depthTextureOpaque),
      );

      // evaluate wboit
      b.begin(this.pass(target, depth), { label: 'wboit evaluate' });
      this.wboit.render(b);
      this.renderGaussianSplats(b, renderer, camera, scene, target);
      this.renderSplatLight(b, renderer, camera, scene, this.pass(target, 'none'), transparentBackground);
    }

    if (PostprocessingPass.isEnabled(scene, postprocessingProps)) {
      this.renderPostprocessing(b, renderer, camera, scene, transparentBackground, postprocessingProps);
    }

    // without transparent primitives, volumes over the postprocessed image
    if (hasVolumes && !hasTransparent) {
      const target = isPostprocessingEnabled ? this.postprocessing.target : this.colorTarget;
      this.renderVolumes(b, renderer, camera, scene, target, target === this.colorTarget ? 'opaque-texture' : 'none');
    }
  }

  /**
   * After the opaque pass's first part (on `target`), where a second phase of GPU culling is pending: the pyramid of the
   * depth so far, the second phase, and the second part on `target` again (loaded), its pass open after as before. No
   * pyramid of a depth lacking skipped draws (pipelines compiling): it would hide what they hide. `depth`: the opaque
   * pass's
   */
  private planOpaqueSecond(
    b: PassBuilder,
    renderer: Renderer,
    camera: ICamera,
    scene: Scene,
    target: RenderTarget,
    depth: TargetDepth,
  ) {
    const { occlusion } = this;
    if (!occlusion || !b.drawing || renderer.cullSecondPending === 0) return;
    const complete = this.graphics.stats.skippedDraws === this.skippedDraws;
    const pyramid = occlusion(b, camera, complete);
    // compute passes: the opaque pass ends, where the pyramid's passes did not end it
    renderer.prepareCullSecond(scene.primitives, pyramid);
    b.begin(this.pass(target, depth), { label: 'opaque second' });
    renderer.renderOpaqueSecond(scene.primitives, camera);
  }

  private _renderBlended(
    b: PassBuilder,
    renderer: Renderer,
    camera: ICamera,
    scene: Scene,
    /** drawn straight into the drawing buffer (none of what reads the scene's targets is on) */
    direct: boolean,
    transparentBackground: boolean,
    postprocessingProps: PostprocessingProps,
  ) {
    if (direct) {
      b.begin(this.drawTarget, { label: 'opaque' });
    } else {
      b.begin(this.pass(this.colorTarget, this.opaqueDepth), { label: 'opaque' });
    }

    if (b.drawing) renderer.clear(true);
    if (scene.hasOpaque) {
      b.renderer({ name: 'opaque' }, scene.primitives, () => renderer.renderOpaque(scene.primitives, camera));
      if (!direct) this.planOpaqueSecond(b, renderer, camera, scene, this.colorTarget, this.opaqueDepth);
    }
    // the host's opaque content (its pass ended: the transparent pass begins again)
    const hostDrew = this.drawOpaqueLayer(b, direct ? this.drawTarget : this.pass(this.colorTarget, this.opaqueDepth));

    if (!direct) {
      // do a depth pass if not rendering to drawing buffer and
      // depthTexture is unsupported (i.e. depthTarget is set)
      if (this.depthTargetOpaque) {
        b.begin(this.depthTargetOpaque, { label: 'opaque depth' });
        if (b.drawing) renderer.clearDepth(true);
        b.renderer({ name: 'depthOpaque' }, scene.primitives, () =>
          renderer.renderDepthOpaque(scene.primitives, camera),
        );
        b.begin(this.pass(this.colorTarget, this.opaqueDepth), { label: 'transparent' });
      }

      const transparentDepth = this.isTransparentDepthRequired(scene, postprocessingProps);
      if (transparentDepth) {
        b.begin(this.depthTargetTransparent, { label: 'transparent depth' });
        if (b.drawing) renderer.clearDepth(true);
        if (scene.opacityAverage < 1) {
          b.renderer({ name: 'depthTransparent' }, scene.primitives, () =>
            renderer.renderDepthTransparent(scene.primitives, camera, this.depthTextureOpaque),
          );
        }
      }

      // render transparent primitives
      const isPostprocessingEnabled = PostprocessingPass.isEnabled(scene, postprocessingProps);
      const hasVolumes = scene.volumes.renderables.length > 0;
      const hasTransparent = scene.opacityAverage < 1;
      if (hasTransparent) {
        // volumes under the transparent primitives (one layer, not split at their surfaces)
        if (isPostprocessingEnabled) {
          b.begin(this.transparentColorTarget, { label: 'transparent' });
          if (b.drawing) renderer.clear(false, false, true);
          if (hasVolumes) this.renderVolumes(b, renderer, camera, scene, this.transparentColorTarget, 'none');
          b.begin(this.pass(this.transparentColorTarget, this.opaqueDepth), { label: 'transparent' });
        } else if (hasVolumes) {
          this.renderVolumes(b, renderer, camera, scene, this.colorTarget, 'none');
          b.begin(this.pass(this.colorTarget, this.opaqueDepth), { label: 'transparent' });
        } else if (transparentDepth || hostDrew) {
          // back from the transparent depth (an overlay's occlusion needs it without post-processing) or the host's
          b.begin(this.pass(this.colorTarget, this.opaqueDepth), { label: 'transparent' });
        }

        b.renderer({ name: 'blendedTransparent' }, scene.primitives, () =>
          renderer.renderBlendedTransparent(scene.primitives, camera),
        );
        // in the same pass, on the opaque depth
        if (scene.hasGaussianSplats) {
          b.renderer({ name: 'gaussianSplats' }, scene.primitives, () =>
            renderer.renderGaussianSplats(scene.primitives, camera),
          );
        }
        const target = isPostprocessingEnabled ? this.transparentColorTarget : this.colorTarget;
        this.renderSplatLight(b, renderer, camera, scene, this.pass(target, 'none'), transparentBackground);
      }

      if (isPostprocessingEnabled) {
        this.renderPostprocessing(b, renderer, camera, scene, transparentBackground, postprocessingProps);
      }

      // without transparent primitives, volumes over the postprocessed image
      if (hasVolumes && !hasTransparent) {
        const target = isPostprocessingEnabled ? this.postprocessing.target : this.colorTarget;
        this.renderVolumes(b, renderer, camera, scene, target, 'none');
      }
    } else if (scene.opacityAverage < 1) {
      if (hostDrew) b.begin(this.drawTarget, { label: 'transparent' });
      b.renderer({ name: 'blendedTransparent' }, scene.primitives, () =>
        renderer.renderBlendedTransparent(scene.primitives, camera),
      );
      if (scene.hasGaussianSplats) {
        b.renderer({ name: 'gaussianSplats' }, scene.primitives, () =>
          renderer.renderGaussianSplats(scene.primitives, camera),
        );
      }
    }
  }

  /**
   * Gaussian splats over the composite of the other transparency on `target` (OIT), tested against the opaque depth:
   * blended back to front, which the OIT modes can't do
   */
  private renderGaussianSplats(
    b: PassBuilder,
    renderer: Renderer,
    camera: ICamera,
    scene: Scene,
    target: RenderTarget,
  ) {
    if (!scene.hasGaussianSplats) return;
    b.begin(this.pass(target, 'opaque-texture'), { label: 'gaussian splats' });
    b.renderer({ name: 'gaussianSplats' }, scene.primitives, () =>
      renderer.renderGaussianSplats(scene.primitives, camera),
    );
  }

  /** Whether the scene has splats that add light and this context draws them (its passes have `SplatLightPass`) */
  private hasSplatLight(scene: Scene) {
    return scene.hasSplatLight && !!this.passes.get('splatLight')?.isSupported(this.graphics);
  }

  /**
   * The light of splats that add theirs onto `target` (without depth: the pass reads the opaque depth), after the other
   * transparency, which doesn't dim it
   */
  renderSplatLight(
    b: PassBuilder,
    renderer: Renderer,
    camera: ICamera,
    scene: Scene,
    target: RenderPassTarget,
    transparentBackground: boolean,
  ) {
    if (!this.hasSplatLight(scene)) return;
    this.splatLight.render(b, renderer, camera, scene, this.depthTextureOpaque, target, transparentBackground);
  }

  /**
   * What a frame of the eye `ctx` draws, decided before its parts (`planScene`, `planHelpers`, `planOutput`,
   * `presentMarking`): what follows the scene decides where it draws (straight into the drawing buffer where nothing
   * reads it after). The pass's own spec, filled per call: valid until the next
   */
  planFrame(
    ctx: RenderContext<ICamera>,
    props: Props,
    options: { skipMarking?: boolean; asIfMarked?: boolean } = {},
  ): FrameSpec {
    const { scene, output, helper } = ctx;
    const spec = this.spec;
    const skipMarking = !!options.skipMarking;
    const asIfMarked = !!options.asIfMarked;
    spec.transparentBackground = this.isTransparentBackground(scene, props);
    spec.skipMarking = skipMarking;
    spec.asIfMarked = asIfMarked;
    spec.volumes = scene.volumes.renderables.length > 0;
    // the overlay tests against the opaque depth texture, which drawing straight to the drawing buffer doesn't write
    spec.overlayLayer = helper.overlay.isEnabled;
    // the ghost's composite reads the opaque depth texture too
    spec.clipGhost = this.isClipGhostEnabled(props.clipGhost, scene);
    spec.splatLight = this.hasSplatLight(scene);
    spec.postprocessing = PostprocessingPass.isEnabled(scene, props.postprocessing);
    // the range (`colorTypeFor`), before the chain is asked: its output step draws where the light above 1 is kept
    const { colorSpace } = ctx.renderer.props;
    spec.colorType = this.colorTypeFor(props.postprocessing, scene, colorSpace);
    // the targets switched by the scene's plan (`planScene`), the chain told now: it decides what follows
    this.setChainType(spec.colorType, colorSpace);
    spec.overlay = OverlayPass.isEnabled(helper);
    spec.chain = this.chain.isEnabled(props.postprocessing, scene, undefined, ctx.phase, spec.overlay);
    // the effects under the helpers (the image stages, DOF; pixelation) draw before the overlay, drawn after them
    spec.imageStage = this.chain.drawsHelpers(props.postprocessing, scene, ctx.phase, spec.overlay);
    spec.marking = !skipMarking && (asIfMarked || MarkingPass.hasMarking(scene, props));
    // marking is composed onto the finished image, which therefore has to be readable; only the drawing buffer is drawn
    // into directly (`RenderContext.output`). The host's layer after the chain tests against the opaque depth, which a
    // chain ending in the drawing buffer leaves without: offscreen too, so that it is depth-tested marked or not
    spec.offscreen = output !== 'drawing-buffer' || spec.marking || helper.layers.has('afterChain');
    spec.wboit = this.transparencyMode === 'wboit' && this.wboit.supported;
    spec.dpoit = !spec.wboit && this.transparencyMode === 'dpoit' && this.dpoit.supported;
    spec.direct =
      !spec.volumes &&
      !spec.overlayLayer &&
      !spec.clipGhost &&
      !spec.splatLight &&
      !spec.postprocessing &&
      !spec.chain &&
      !spec.imageStage &&
      !spec.offscreen;
    return spec;
  }

  /**
   * The scene of the eye `ctx` as `spec` decided (`planFrame`): its passes in the transparency mode, composed by the
   * post-processing pass where on, the clip ghost; the frame's products set (`products`), all but the image's colour.
   * Returns the target holding the image so far (the drawing buffer's where drawn there directly)
   */
  planScene(b: PassBuilder, ctx: RenderContext<ICamera>, spec: FrameSpec, props: Props): RenderTarget {
    const { renderer, camera, scene, frame } = ctx;
    const { transparentBackground } = spec;
    // the colour type `planFrame` decided: switched where drawing, recorded where preparing (the live targets kept)
    this.setColorType(b, spec.colorType, renderer.props.colorSpace);
    this.volumeScale = ImageTiles.reducedScale(props.volumeResolutionScale);
    this.skippedDraws = this.graphics.stats.skippedDraws;
    this.overlayEnabled = spec.overlayLayer;
    this.clipGhostEnabled = spec.clipGhost;
    const { wboit, dpoit, direct } = spec;
    // two phases where the opaque depth is in the texture the pyramid reads
    const opaqueDepthTexture = wboit || dpoit || (!direct && !this.packedDepth);
    // packed: the depth pass after the opaque pass writes the texture's target
    this.opaqueDepthDrawn = wboit || dpoit || !direct;
    this.occlusion = opaqueDepthTexture && scene.hasOpaque ? ctx.occlusion : undefined;
    this.layerContext = ctx;
    this.direct = direct;
    // also preparing: marking reads it in place of its depth pass (`MarkingPass.getSceneDepth`), what it prepares;
    // not where the helpers draw into it (`_renderHelpers`): marking would take their depth for the scene's. TODO: the
    // pointer is a user option, its depth pass too costly: draw it without writing this texture
    const helpersInDepth = ctx.helper.debug.isEnabled || ctx.helper.pointer.isEnabled;
    this.markingOpaqueDepth =
      opaqueDepthTexture && !this.packedDepth && !helpersInDepth ? this.depthTextureOpaque : null;
    const { viewOffset } = camera;
    Vec2.set(
      this.markingOpaqueDepthJitter,
      viewOffset.enabled ? viewOffset.offsetX : 0,
      viewOffset.enabled ? viewOffset.offsetY : 0,
    );

    if (b.drawing) {
      const { x, y, width, height } = camera.viewport;
      renderer.setViewport(x, y, width, height);
      renderer.update(camera, scene, frame);
      if (!this.opaqueDepthDrawn || !scene.hasOpaque) {
        // what an earlier frame's levels hide and this one shows, no second phase nor a next frame would find: no levels
        // of its own depth where drawn straight to the drawing buffer, no second phase without an opaque object
        renderer.setOcclusionTest(null);
        renderer.setOcclusionPyramid(null);
      }
      // no pass open yet: GPU culling for the frame's passes with this camera (others draw the CPU culling's lists)
      renderer.prepareCull(scene.primitives, !!this.occlusion, spec.clipGhost);
      // and the gaussian splats' order for this view (compute on WebGPU)
      renderer.prepareGaussianSplats(scene, camera);
      // and the sphere raster of this view, resolved in its opaque pass
      renderer.prepareSphereRaster(scene.primitives, camera);
    }
    // the direct volumes' coarser levels, by the resolution they are drawn at
    const isScaled = this.passes.get('volume')?.isEnabled(this.volumeScale, this.packedDepth);
    renderer.prepareVolumes(scene, camera, isScaled ? this.volumeScale : 1, b.drawing);

    if (transparentBackground && !spec.chain && !spec.offscreen && !spec.postprocessing) {
      b.begin(this.drawTarget, { label: 'background clear' });
      if (b.drawing) renderer.clear(false);
    }

    if (wboit) {
      this._renderWboit(b, renderer, camera, scene, transparentBackground, props.postprocessing);
    } else if (dpoit) {
      this._renderDpoit(b, renderer, camera, scene, props.dpoitIterations, transparentBackground, props.postprocessing);
    } else {
      this._renderBlended(b, renderer, camera, scene, direct, transparentBackground, props.postprocessing);
    }

    // the image the chain reads where it draws (`_renderOutput`): the helpers and the host's `'afterScene'` layer into
    // it, not into the drawing buffer the chain then draws over
    const target = spec.postprocessing
      ? this.postprocessing.target
      : this.inColorTarget(spec) || spec.offscreen || spec.imageStage || spec.chain
        ? this.colorTarget
        : this.drawTarget;

    if (spec.clipGhost && props.clipGhost.name === 'on' && !this.gathering) {
      // after the scene's passes (its depths written), before the helpers and the overlay
      const ghost = props.clipGhost.params;
      this.clipGhost.render(b, renderer, camera, scene, ghost);
      this.clipGhost.composite(
        b,
        target,
        camera,
        this.depthTargetOpaque ? this.depthTargetOpaque.texture : this.depthTextureOpaque,
        !!this.depthTargetOpaque,
        scene.opacityAverage < 1 ? this.depthTextureTransparent : null,
        props.marking.transparentThreshold,
        ghost,
        renderer.props.colorSpace,
      );
    }

    // what the chain's effects and the host's layers read
    this.setProducts(scene, props.postprocessing);
    return target;
  }

  /**
   * The type of the scene's colour targets (the opaque and transparent colour, the compose target), switched in place
   * (`RenderTarget.setType`: the textures held by the other passes stay theirs, their storage made again by the next
   * pass)
   */
  setColorType(b: PassBuilder, type: RenderTargetType, colorSpace: ColorSpace = 'display') {
    b.setType(this.colorTarget, type);
    b.setType(this.transparentColorTarget, type);
    b.setType(this.postprocessing.target, type);
    this.setChainType(type, colorSpace);
  }

  /**
   * The type of the scene's colour targets for `props` and `scene` in `colorSpace`: half-float while
   * bloom or the glow light adds light above 1, or tone mapping maps it, so it is kept to the chain's output step; and
   * while linear (8-bit linear bands in the darks), the output step encoding to sRGB; and in the extended range, the
   * light above 1 shown as light. 8-bit otherwise
   */
  colorTypeFor(postprocessing: PostprocessingProps, scene: Scene, colorSpace: ColorSpace): RenderTargetType {
    const hdr = isHdrRequired(postprocessing, scene) || colorSpace === 'linear' || this._extended;
    return hdr ? this.hdrColorType : 'uint8';
  }

  /** the type of the scene's colour targets as the frame being planned has them (`setChainType`) */
  private plannedColorType: RenderTargetType = 'uint8';
  /** the colour space the chain was set for with it (`setChainType`) */
  private plannedColorSpace: ColorSpace = 'display';

  /** The chain set for the scene's colour type: its output step then draws (as a clamp where off), so that what follows sees display values */
  private setChainType(type: RenderTargetType, colorSpace: ColorSpace) {
    this.plannedColorType = type;
    this.plannedColorSpace = colorSpace;
    this.chain.setHdr(type !== 'uint8');
    this.chain.setColorSpace(colorSpace);
  }

  private _extended = false;
  /**
   * Whether the image is shown in the extended range (`DisplayRange`: the canvas's drawing buffer, set by
   * its passes; an image pass's never): the scene's colour targets half-float, the output step keeping the light above
   * 1 and the chain's targets after it half-float, to the drawing buffer
   */
  get extended() {
    return this._extended;
  }
  setExtended(extended: boolean) {
    this._extended = extended;
    this.chain.setExtended(extended);
  }

  private _chainLinear = false;
  /**
   * Whether the image the last `planChain` left is in linear light (the linear colour space, before the output step):
   * for its `color` product's encoding (`colorEncoding`)
   */
  get chainLinear() {
    return this._chainLinear;
  }

  /** the scene's colour targets' type (`setColorType`) */
  get colorType(): RenderTargetType {
    return this.colorTarget.getType();
  }

  /** without post-processing, whether the scene's image is in the colour target (volumes, OIT, the overlay, the ghost) */
  private inColorTarget(spec: FrameSpec) {
    return spec.volumes || spec.overlayLayer || spec.clipGhost || spec.splatLight || spec.wboit || spec.dpoit;
  }

  /**
   * The scene's helpers over `target` (the debug helpers, the pointer) and, where no effect of the image stage draws,
   * the helpers' overlay with the host's `'afterScene'` layer (else the output's chain draws them after that stage)
   */
  planHelpers(b: PassBuilder, ctx: RenderContext<ICamera>, spec: FrameSpec, target: RenderTarget) {
    b.begin(this.pass(target, this.opaqueDepth), { label: 'helpers' });
    this._renderHelpers(b, ctx, target, !spec.imageStage);
  }

  /**
   * The output of the scene's image (`planScene`): the chain's effects over it (`planChain`), into the drawing buffer
   * where that is the output and nothing follows. Returns the target holding the finished image, undefined where it is
   * in the drawing buffer (no marking, the drawing buffer the output). The image's colour is the frame's `color`
   * product
   */
  planOutput(b: PassBuilder, ctx: RenderContext<ICamera>, spec: FrameSpec, props: Props): RenderTarget | undefined {
    const image = this._renderOutput(b, ctx, props, {
      offscreen: spec.offscreen,
      postprocessingEnabled: spec.postprocessing,
      chainEnabled: spec.chain,
      colorTargetOutput: this.inColorTarget(spec),
    });
    if (this.imageTarget) {
      const { texture } = this.imageTarget;
      const encoding = colorEncoding(texture, this._chainLinear);
      this.planned.set('color', texture, 'color', encoding, this.targets.generationOf(texture));
    }
    return image;
  }

  /**
   * The host's `'afterChain'` layer over the finished `image` (`planOutput`; the drawing buffer where undefined), depth
   * read-only, before marking stores it; once on the average where accumulated (not per sample)
   */
  planAfterChain(b: PassBuilder, ctx: RenderContext<ICamera>, image: RenderTarget | undefined) {
    if (ctx.phase !== 'sample') {
      this.drawLayer(b, ctx, 'afterChain', image ?? 'drawing-buffer', 'read-only', this.planned);
    }
    this.layerContext = undefined;
  }

  /**
   * Marking over the finished `image` (`planOutput`) into the view's output, as `spec` decided (none: the image copied
   * where the output is a target; `image` undefined: in the drawing buffer, nothing to present over)
   */
  presentMarking(
    b: PassBuilder,
    ctx: RenderContext<ICamera>,
    spec: FrameSpec,
    props: Props,
    image: RenderTarget | undefined,
  ) {
    const { scene, output, camera } = ctx;
    if (!image) {
      if (b.drawing) this.marking.invalidate();
    } else if (spec.skipMarking) {
      // a target output, marking presented by the caller or not at all: the image copied as marking would; its base
      // is not this image (the caller's `present` sets one of its own), not redrawn over
      if (b.drawing) this.marking.invalidate();
      if (output) this.copyToOutput(b, image, output, camera.viewport);
    } else {
      this.marking.present(b, ctx, props, {
        base: image,
        output,
        offsets: SingleSample,
        restart: true,
        samples: 1,
        shading: this.getMarkingShading(scene, props.postprocessing),
        // composed as if transparent under an underlay, not only with a transparent background
        sceneTransparent: this.isSceneTransparent(scene, props),
        transparentDepth: this.getMarkingTransparentDepth(scene, props.postprocessing),
        opaqueDepth: this.markingOpaqueDepth,
        opaqueDepthJitter: this.markingOpaqueDepthJitter,
        asIfMarked: spec.asIfMarked,
      });
    }
  }

  /** A frame of the eye `ctx`: the default caller of the parts (`planFrame`) */
  private planEye(
    b: PassBuilder,
    ctx: RenderContext<ICamera>,
    props: Props,
    skipMarking: boolean,
    asIfMarked: boolean,
  ) {
    const spec = this.planFrame(ctx, props, { skipMarking, asIfMarked });
    const target = this.planScene(b, ctx, spec, props);
    // a tiled image's gathering pass: what the gathering producer reads, drawn with the scene (`planScene`); no image
    if (this.gathering) {
      this.layerContext = undefined;
      if (b.drawing) {
        this.marking.invalidate();
        this.graphics.flush();
      }
      return;
    }
    this.planHelpers(b, ctx, spec, target);
    const image = this.planOutput(b, ctx, spec, props);
    this.planAfterChain(b, ctx, image);
    this.presentMarking(b, ctx, spec, props, image);
    if (b.drawing) this.graphics.flush();
  }

  /** The products of the eye's scene, all but the image (`color`, set after the chain) */
  private setProducts(scene: Scene, postprocessingProps: PostprocessingProps) {
    const products = this.planned;
    const { targets } = this;
    if (this.opaqueDepthDrawn) {
      const texture = this.depthTextureOpaque;
      const encoding = this.packedDepth ? 'depth-packed-rgba8' : 'depth-float';
      products.set('depth', texture, 'depth', encoding, targets.generationOf(texture));
    }
    const transparentDepth = this.getMarkingTransparentDepth(scene, postprocessingProps);
    if (transparentDepth) {
      const generation = targets.generationOf(transparentDepth);
      products.set('transparentDepth', transparentDepth, 'depth', 'depth-alpha-packed-rgba8', generation);
    }
    const shading = this.getMarkingShading(scene, postprocessingProps);
    if (shading?.name === 'ssao') {
      products.set('ssao', shading.ssao, 'data', 'ssao-packed-rgba8', targets.generationOf(shading.ssao));
      if (shading.ssaoTransparent) {
        const generation = targets.generationOf(shading.ssaoTransparent);
        products.set('ssaoTransparent', shading.ssaoTransparent, 'data', 'ssao-packed-rgba8', generation);
      }
    }
  }

  private _renderHelpers(b: PassBuilder, ctx: RenderContext<ICamera>, target: RenderTarget, withOverlay: boolean) {
    const { renderer, camera, helper, frame } = ctx;
    if (helper.debug.isEnabled || helper.pointer.isEnabled) {
      // into the scene's image, before the output step: their colours in its space (decoded where linear)
      const linear = renderer.props.colorSpace === 'linear';
      if (helper.debug.isEnabled) {
        if (b.drawing) helper.debug.syncVisibility();
        for (const scene of helper.debug.scenes) {
          scene.setGlobals({ ...scene.globals, dLinearColor: linear });
          this.renderBlended(b, renderer, scene, camera);
        }
      }
      if (helper.pointer.isEnabled) {
        const { scene } = helper.pointer;
        scene.setGlobals({ ...scene.globals, dLinearColor: linear });
        if (b.drawing) {
          helper.pointer.setCamera(camera);
          renderer.update(helper.pointer.camera, scene, frame);
        }
        this.renderBlended(b, renderer, scene, helper.pointer.camera);
      }
    }

    if (withOverlay && OverlayPass.isEnabled(helper)) {
      this.overlay.render(b, ctx, target, this.depthTextureOpaque, target === this.drawTarget);
      this.drawLayer(b, ctx, 'afterScene', target, 'read-only', this.planned);
    }
  }

  /** `renderer.renderBlended` as renderer passes */
  renderBlended(b: PassBuilder, renderer: Renderer, scene: Scene, camera: ICamera) {
    if (b.drawing) {
      renderer.renderBlended(scene, camera);
      return;
    }
    if (scene.hasOpaque) b.renderer({ name: 'opaque' }, scene, () => {});
    if (scene.opacityAverage < 1) b.renderer({ name: 'blendedTransparent' }, scene, () => {});
  }

  /** Returns the target the finished image ended up in, or undefined when it went to the drawing buffer. */
  /**
   * DOF, the overlay where DOF is on (never blurred: drawn after it), then the chain's effects (antialiasing last but
   * sharpening: an edge DOF softened needs no smoothing, a gizmo's does), or a copy to the drawing buffer
   */
  private _renderOutput(
    b: PassBuilder,
    ctx: RenderContext<ICamera>,
    props: Props,
    flags: {
      offscreen: boolean;
      postprocessingEnabled: boolean;
      chainEnabled: boolean;
      /** without post-processing, the image is in the color target (volumes, OIT, the overlay) */
      colorTargetOutput: boolean;
    },
  ): RenderTarget | undefined {
    const { offscreen, postprocessingEnabled, chainEnabled, colorTargetOutput } = flags;
    const toBuffer = !offscreen;

    // the image so far; none: drawn straight to the drawing buffer (as `_renderBlended` was told)
    const image: RenderTarget | undefined = postprocessingEnabled
      ? this.postprocessing.target
      : colorTargetOutput || chainEnabled || offscreen
        ? this.colorTarget
        : undefined;
    this.imageTarget = image;
    if (image) {
      const output = toBuffer ? 'drawing-buffer' : undefined;
      this.imageTarget = this.planChain(b, ctx, image, this.planned, props.postprocessing, output);
    }

    return offscreen ? this.getColorTarget(ctx, props.postprocessing, ctx.phase) : undefined;
  }

  /**
   * The output chain over `image`, the scene's composed image (of this pass or of illumination): the chain's effects,
   * the helpers' overlay after its image stage (where no image effect draws, the caller's: with the scene's helpers),
   * the last effect into `output` (the chain's `target` where undefined); without effects, `image` copied into the
   * drawing buffer where that is the output. The effects of `phase` only (all where undefined). Returns the target
   * holding the finished image (also where it was copied into the drawing buffer), undefined where the last effect drew
   * it into the drawing buffer
   */
  planChain(
    b: PassBuilder,
    ctx: RenderContext<ICamera>,
    image: RenderTarget,
    products: FrameProducts,
    props: PostprocessingProps,
    output?: 'drawing-buffer' | RenderTarget,
    phase = ctx.phase,
    /** the image is illumination's (`LayerDraw.illumination` of the host's layer drawn after the image stage) */
    illumination = false,
  ): RenderTarget | undefined {
    this.setChainFor(b, ctx, image, phase);
    try {
      return this.planChainOver(b, ctx, image, products, props, output, phase, illumination);
    } finally {
      this.chain.setHdr(this.plannedColorType !== 'uint8');
    }
  }

  /**
   * The chain set for `image`: the output step draws where it keeps light above 1 (this pass's, illumination's): by its
   * type; not once on an accumulated image (the samples were mapped), but in linear light, where the output step runs
   * once on the accumulated image. The space set by every caller's frame: illumination plans none of this pass's
   * (`planFrame`). Reset to the scene's colour type by the caller after
   */
  private setChainFor(
    b: PassBuilder,
    ctx: RenderContext<ICamera>,
    image: RenderTarget,
    phase: EffectPhase | undefined,
  ) {
    const { colorSpace } = ctx.renderer.props;
    this.chain.setColorSpace(colorSpace);
    this.chain.setHdr((phase !== 'output' || colorSpace === 'linear') && b.typeOf(image) !== 'uint8');
  }

  /**
   * Whether the chain over `image` (`planChain`) draws the helpers' overlay (`EffectChain.drawsHelpers`): asked with the
   * chain set as for that image, which may not be of this pass's colour type (illumination's)
   */
  chainDrawsHelpers(
    b: PassBuilder,
    ctx: RenderContext<ICamera>,
    image: RenderTarget,
    props: PostprocessingProps,
    phase = ctx.phase,
  ): boolean {
    this.setChainFor(b, ctx, image, phase);
    try {
      return this.chain.drawsHelpers(props, ctx.scene, phase, OverlayPass.isEnabled(ctx.helper));
    } finally {
      this.chain.setHdr(this.plannedColorType !== 'uint8');
    }
  }

  /**
   * Whether the chain over `image` (`planChain`) has an effect that draws (`EffectChain.isEnabled`): asked with the
   * chain set as for that image, as `chainDrawsHelpers` (illumination's average: its output step draws in linear light)
   */
  chainEnabledFor(
    b: PassBuilder,
    ctx: RenderContext<ICamera>,
    image: RenderTarget,
    props: PostprocessingProps,
    phase = ctx.phase,
  ): boolean {
    this.setChainFor(b, ctx, image, phase);
    try {
      return this.chain.isEnabled(props, ctx.scene, undefined, phase, OverlayPass.isEnabled(ctx.helper));
    } finally {
      this.chain.setHdr(this.plannedColorType !== 'uint8');
    }
  }

  /** the effects' lights (`EffectIO.light`), of the renderer props they were made of: made again when these change */
  private effectLight:
    | { of: RendererProps['light']; color: Color; intensity: number; light: ReturnType<typeof getDisplayLight> }
    | undefined;
  /** `effectLight` turned by the inverse of a head's rotation (`headRotation`, XR), for the rotation it was made for */
  private rotatedLight: { of: EffectLight; head: Mat4; light: EffectLight } | undefined;

  /**
   * The renderer's lights in display values (`getDisplayLight`), for the effects; their directions as the renderer
   * shades with them under `camera`'s head rotation (XR: turned by its inverse)
   */
  private lightOf(renderer: Renderer, camera: ICamera): EffectLight {
    const { light, ambientColor, ambientIntensity } = renderer.props;
    let last = this.effectLight;
    if (!last || last.of !== light || last.color !== ambientColor || last.intensity !== ambientIntensity) {
      last = this.effectLight = {
        of: light,
        color: ambientColor,
        intensity: ambientIntensity,
        light: getDisplayLight(light, ambientColor, ambientIntensity),
      };
    }
    const head = camera.headRotation;
    if (!head || Mat4.isZero(head)) return last.light;
    const rotated = this.rotatedLight;
    if (rotated && rotated.of === last.light && Mat4.areEqual(rotated.head, head, 0)) return rotated.light;
    const direction = getTransformedLightDirection(last.light, Mat4.invert(Mat4(), head));
    this.rotatedLight = { of: last.light, head: Mat4.copy(Mat4(), head), light: { ...last.light, direction } };
    return this.rotatedLight.light;
  }

  private planChainOver(
    b: PassBuilder,
    ctx: RenderContext<ICamera>,
    image: RenderTarget,
    products: FrameProducts,
    props: PostprocessingProps,
    output: 'drawing-buffer' | RenderTarget | undefined,
    phase: EffectPhase | undefined,
    illumination: boolean,
  ): RenderTarget | undefined {
    const { camera, scene, helper } = ctx;
    const overlay = OverlayPass.isEnabled(helper);
    // the image as is: before the output step, in linear light where the colour space is
    this._chainLinear = ctx.renderer.props.colorSpace === 'linear' && b.typeOf(image) !== 'uint8';
    if (!this.chain.isEnabled(props, scene, undefined, phase, overlay)) {
      if (output === 'drawing-buffer') this.copyToOutput(b, image, this.drawTarget, camera.viewport);
      return image;
    }
    this.overlayContext = ctx;
    this.overlayProducts = products;
    this.overlayIllumination = illumination;
    const io = {
      input: image,
      output,
      products,
      camera,
      scene,
      phase,
      overlay,
      view: ctx.view,
      light: this.lightOf(ctx.renderer, camera),
      time: ctx.time,
    };
    const result = this.chain.plan(b, io, props, undefined, overlay ? this.drawOverlay : undefined);
    if (result) this._chainLinear = this.chain.resultLinear;
    this.overlayContext = undefined;
    this.overlayProducts = undefined;
    if (result === 'output' || !result) return output === 'drawing-buffer' ? undefined : (output ?? this.chain.target);
    // the overlay over the chain's last effect, kept from the drawing buffer
    this.copyToOutput(b, result, this.drawTarget, camera.viewport);
    return result;
  }

  private copyToOutput(b: PassBuilder, src: RenderTarget, output: 'drawing-buffer' | RenderTarget, viewport: Viewport) {
    if (this.copyFbo.values.tColor.ref.value !== src.texture) {
      ValueCell.update(this.copyFbo.values.tColor, src.texture);
      this.copyFbo.update();
    }

    b.begin(output, { label: 'copy' });
    if (b.drawing) {
      const { x, y, width, height } = viewport;
      this.graphics.setViewport(x, y, width, height);
      this.graphics.setScissor(x, y, width, height);
    }
    b.quad(this.copyFbo, RenderState.Default);
  }

  /** Draws a frame; returns its products (`plan`) */
  render(ctx: RenderContext, props: Props, skipMarking = false): FrameProducts {
    if (isTimingMode) this.graphics.timer.group('DrawPass.render');
    const products = this.plan(this.renderBuilder, ctx, props, skipMarking);
    if (isTimingMode) this.graphics.timer.groupEnd('DrawPass.render');
    return products;
  }

  /**
   * Makes the pipelines and resources of `render` with these arguments ready without drawing (see `PassBuilder`);
   * resolves when they are
   */
  prepare(ctx: RenderContext, props: Props, skipMarking = false): Promise<void> {
    const b = createPrepareBuilder(this.graphics, ctx.renderer);
    this.plan(b, ctx, props, skipMarking);
    return b.whenReady();
  }

  /**
   * What `render` draws, see `PassBuilder`; `asIfMarked` draws marking as if objects were marked (preparing marking,
   * which draws only marked objects, before the first hover). Returns the products of the frame drawn, or where not
   * drawing (preparing, collecting) those of the last frame drawn
   */
  /**
   * Draws the effects of `effects` from now on (a view's, `RenderContext.effects`; none where undefined), in their
   * order with `priority` (`EffectList.screenFor`): the chain's, the compose program's and marking's. Called by the
   * planning passes (this, multi-sampling, illumination)
   */
  useEffects(effects: EffectList | undefined, priority?: EffectPriority) {
    const screen = effects?.screenFor(priority) ?? NoEffects;
    this._screenEffects = screen;
    this.chain.use(screen);
    this.postprocessing.producers.use(effects?.producers ?? NoProducers);
    this.marking.useEffects(screen);
  }

  plan(b: PassBuilder, ctx: RenderContext, props: Props, skipMarking = false, asIfMarked = false): FrameProducts {
    return this.planEyes(b, ctx, props, (b, eye) => this.planEye(b, eye, props, skipMarking, asIfMarked));
  }

  /**
   * Draws a frame of `ctx` with `plan` in place of the default frame (`plan`): a host's frame composed of the parts
   * (`planFrame`, `planScene`, `planHelpers`, `planOutput`, `presentMarking`), called per eye; returns the frame's
   * products (those the parts set)
   */
  planWith(ctx: RenderContext, props: Props, plan: ViewPlan): FrameProducts {
    return this.planEyes(this.renderBuilder, ctx, props, (b, eye) => {
      plan(b, eye, props, this);
      this.layerContext = undefined;
      if (b.drawing) this.graphics.flush();
    });
  }

  /** The frame's state set (effects, products, transparency), then `planEye` per eye (stereo's both) */
  private planEyes(
    b: PassBuilder,
    ctx: RenderContext,
    props: Props,
    planEye: (b: PassBuilder, eye: RenderContext<ICamera>) => void,
  ): FrameProducts {
    const { renderer, camera, scene } = ctx;
    this.useEffects(ctx.effects, props.postprocessing.priority);
    this.planned.clear(ctx.frameId ?? 0);
    this.syncPasses();

    this.postprocessing.setTransparentBackground(this.isSceneTransparent(scene, props));
    const transparentBackground = this.isTransparentBackground(scene, props);

    renderer.setTransparentBackground(transparentBackground);
    if (b.drawing) {
      renderer.setDrawingBufferSize(this.colorTarget.getWidth(), this.colorTarget.getHeight());
      // an image larger than the canvas by its scale (`ScreenHelper.pixelScale`): sizes in CSS pixels (lines, points
      // without size attenuation, the levels of detail) take the share of it they take on the canvas
      renderer.setPixelRatio(ctx.helper.screen.pixelRatio);
    }

    if (StereoCamera.is(camera)) {
      const timing = isTimingMode && b.drawing;
      if (timing) this.graphics.timer.group('StereoCamera.left');
      if (!camera.left.disabled) planEye(b, { ...ctx, camera: camera.left });
      if (timing) this.graphics.timer.groupEnd('StereoCamera.left');
      if (!b.drawing) return this._products; // the right eye draws as the left one
      if (timing) this.graphics.timer.group('StereoCamera.right');
      if (!camera.right.disabled) planEye(b, { ...ctx, camera: camera.right });
      if (timing) this.graphics.timer.groupEnd('StereoCamera.right');
      // only the second eye is left in the target, which is not a valid recompose source
      this.marking.invalidate();
    } else {
      if (!camera.disabled) planEye(b, { ...ctx, camera });
    }
    if (b.drawing) this._products.copyFrom(this.planned);
    return this._products;
  }

  /**
   * Whether the scene is composed with a transparent background (premultiplied): asked for
   * (`Canvas3DProps.transparentBackground`), or an underlay draws beneath it (`ScreenEffect.underlay`: the effects of
   * the view, `useEffects`). The image the canvas shows is transparent only where asked for (marking, the image pass)
   */
  isSceneTransparent(scene: Scene, props: Pick<Props, 'transparentBackground' | 'postprocessing'>) {
    return props.transparentBackground || this.chain.hasUnderlay(props.postprocessing, scene);
  }

  private isTransparentBackground(scene: Scene, props: Props) {
    const pp = props.postprocessing;
    const sceneTransparent = this.isSceneTransparent(scene, props);
    const backgroundEnabled = this.postprocessing.background.isEnabled(pp);
    // premultiplied scene so bloom can composite the solid background last
    const bloomCompositesBackground =
      !sceneTransparent &&
      !backgroundEnabled &&
      this.postprocessing.producers.isCompositingBackground(pp, this.composeScope(scene));
    return sceneTransparent || backgroundEnabled || bloomCompositesBackground;
  }

  /** the compose producers' scope of this pass in `scene` (`composeIO`, no allocation) */
  private composeScope(scene: Scene) {
    this.composeIO.scene = scene;
    return this.composeIO;
  }

  /** shading of the last render that marking tint and dim keep, or null if there is none */
  getMarkingShading(scene: Scene, postprocessingProps: PostprocessingProps): MarkingShading | null {
    const { producers } = this.postprocessing;
    // the products of the view's occlusion producer, none where it doesn't draw them
    if (!producers.isProductDrawn('ssao', postprocessingProps, scene)) return null;
    const ssao = producers.product('ssao');
    if (!ssao) return null;
    const transparent = producers.isProductDrawn('ssaoTransparent', postprocessingProps, scene);
    const ssaoTransparent = (transparent && producers.product('ssaoTransparent')) || null;
    const shading = this.ssaoShading;
    if (shading?.ssao === ssao && shading.ssaoTransparent === ssaoTransparent) return shading;
    this.ssaoShading = {
      name: 'ssao',
      ssao,
      ssaoTransparent,
      depth: this.depthTextureOpaque,
      packedDepth: this.packedDepth,
    };
    return this.ssaoShading;
  }

  /** the opaque depth of the last render as a depth texture, null where it is not in one (packed, drawn directly) */
  getMarkingOpaqueDepth(): Texture | null {
    return this.markingOpaqueDepth;
  }

  /** the camera jitter `getMarkingOpaqueDepth` was drawn with, in pixels */
  getMarkingOpaqueDepthJitter(): Vec2 {
    return this.markingOpaqueDepthJitter;
  }

  /** the front transparent layer's depth and alpha marking reads, where a pass had it drawn in the last render */
  getMarkingTransparentDepth(scene: Scene, postprocessingProps: PostprocessingProps): Texture | null {
    return PostprocessingPass.isTransparentDepthRequired(scene, postprocessingProps, this._screenEffects)
      ? this.depthTextureTransparent
      : null;
  }

  /**
   * The target an offscreen image ends in: the last of the chain (its effects of `phase`, all where undefined: as
   * `RenderContext.phase`), post-processing (`_renderOutput`)
   */
  getColorTarget(
    ctx: Pick<RenderContext, 'scene' | 'helper' | 'renderer'>,
    postprocessingProps: PostprocessingProps,
    phase?: EffectPhase,
  ): RenderTarget {
    const { scene } = ctx;
    // the chain set as a frame of these props sets it (its output step draws where their light is kept above 1), not
    // as the last plan left it: on passes shared by several views, another view's (`setChainType`)
    const { plannedColorType, plannedColorSpace } = this;
    const { colorSpace } = ctx.renderer.props;
    this.setChainType(this.colorTypeFor(postprocessingProps, scene, colorSpace), colorSpace);
    try {
      if (this.chain.isEnabled(postprocessingProps, scene, undefined, phase, OverlayPass.isEnabled(ctx.helper))) {
        return this.chain.target;
      } else if (PostprocessingPass.isEnabled(scene, postprocessingProps)) {
        return this.postprocessing.target;
      }
      return this.colorTarget;
    } finally {
      this.setChainType(plannedColorType, plannedColorSpace);
    }
  }

  /** Frees its programs and those of its passes (transparency, volumes, clip ghost, marking, post-processing) on the context, which may outlive the pass (`Passes.destroy`); the pass is not drawn after */
  destroy() {
    this.copyFbo.dispose();
    this._wboit?.dispose();
    this._dpoit?.dispose();
    this._volume?.dispose();
    this._clipGhost?.dispose();
    this.marking.destroy();
    this.postprocessing.destroy();
  }
}
