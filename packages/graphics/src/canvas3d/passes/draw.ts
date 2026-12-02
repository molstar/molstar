/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Zuolin Cheng <zuolin8@vt.edu>
 * @author Áron Samuel Kovács <aron.kovacs@mail.muni.cz>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import type { GraphicsContext, RenderPassTarget } from '@molstar/graphics/gl/context';
import { RenderState } from '@molstar/graphics/gl/render-state';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import type { Renderer } from '@molstar/graphics/gl/renderer';
import type { Scene } from '@molstar/graphics/gl/scene';
import type { Texture } from '@molstar/graphics/gl/texture';
import type { ICamera } from '../camera.js';
import { Viewport } from '../camera/util.js';
import { ValueCell } from '@molstar/core/util';
import { Vec2 } from '@molstar/core/math/linear-algebra';

import { StereoCamera } from '../camera/stereo.js';
import { WboitPass } from './wboit.js';
import { DpoitPass } from './dpoit.js';
import { AntialiasingPass, PostprocessingPass, type PostprocessingProps } from './postprocessing.js';
import { MarkingPass, type MarkingProps, type MarkingShading, SingleSample } from './marking.js';
import { type CopyRenderable, createCopyRenderable } from '@molstar/graphics/gl/compute/util';
import { isDebugMode, isTimingMode } from '@molstar/core/util/debug';
import type { AssetManager } from '@molstar/core/util/assets';
import { DofPass } from './dof.js';
import { BloomPass } from './bloom.js';
import { SsaoPass } from './ssao.js';
import { VolumePass } from './volume.js';
import { OverlayPass } from './overlay.js';
import { type ClipGhostOption, ClipGhostPass } from './clip-ghost.js';
import type { RenderContext } from '../util.js';
import { createPrepareBuilder, type PassBuilder } from './pass-builder.js';
import type { PassTargets } from './pass-targets.js';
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

  readonly colorTarget: RenderTarget;
  readonly transparentColorTarget: RenderTarget;
  readonly depthTextureTransparent: Texture;
  readonly depthTextureOpaque: Texture;

  readonly packedDepth: boolean;

  readonly depthTargetTransparent: RenderTarget;
  private depthTargetOpaque: RenderTarget | null;

  private copyFbo: CopyRenderable;
  private readonly renderBuilder: PassBuilder;

  readonly wboit: WboitPass;
  readonly dpoit: DpoitPass;
  readonly marking: MarkingPass;
  readonly postprocessing: PostprocessingPass;
  private readonly ssaoShading: MarkingShading;
  private readonly ssaoShadingTransparent: MarkingShading;
  readonly antialiasing: AntialiasingPass;
  readonly dof: DofPass;
  readonly volume: VolumePass;
  readonly overlay: OverlayPass;
  readonly clipGhost: ClipGhostPass;
  /** whether this frame draws an overlay */
  private overlayEnabled = false;
  /** whether this frame draws the ghost of what clip objects remove (`ClipGhostPass`) */
  private clipGhostEnabled = false;
  /** `Props.volumeResolutionScale` of the eye planned */
  private volumeScale = 1;

  private transparencyMode: TransparencyMode = 'blended';
  /** `transparency` as this context draws it: blended where the mode is not supported */
  resolveTransparency(transparency: TransparencyMode): TransparencyMode {
    if (transparency === 'wboit' && !this.wboit.supported) return 'blended';
    if (transparency === 'dpoit' && !this.dpoit.supported) return 'blended';
    return transparency;
  }
  setTransparency(transparency: TransparencyMode) {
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
  ) {
    const graphics = (this.graphics = targets.graphics);
    const { capabilities } = graphics;
    this.drawTarget = graphics.createDrawTarget();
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
    this.wboit = new WboitPass(targets, width, height, transparencyDepthStencil);
    this.dpoit = new DpoitPass(targets, width, height, transparencyDepthStencil);
    this.marking = new MarkingPass(targets, width, height, transparencyDepthStencil);
    this.postprocessing = new PostprocessingPass(graphics, assetManager, this);
    this.ssaoShading = {
      name: 'ssao',
      ssao: this.postprocessing.ssao.ssaoDepthTexture,
      ssaoTransparent: null,
      depth: this.depthTextureOpaque,
      packedDepth: this.packedDepth,
    };
    this.ssaoShadingTransparent = {
      ...this.ssaoShading,
      ssaoTransparent: this.postprocessing.ssao.ssaoDepthTransparentTexture,
    };
    this.antialiasing = new AntialiasingPass(targets, width, height);
    this.dof = new DofPass(targets, width, height);
    this.volume = new VolumePass(targets);
    this.overlay = new OverlayPass(targets, width, height, this.depthTextureTransparent);
    this.clipGhost = new ClipGhostPass(graphics, targets, width, height, this.depthTextureOpaque);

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
      this.wboit.getByteCount() +
      this.dpoit.getByteCount() +
      this.marking.getByteCount() +
      this.postprocessing.getByteCount() +
      this.antialiasing.getByteCount() +
      this.dof.getByteCount() +
      this.volume.getByteCount() +
      this.overlay.getByteCount() +
      this.clipGhost.getByteCount()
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

    if (this.wboit.supported) {
      this.wboit.setSize(width, height);
    }

    if (this.dpoit.supported) {
      this.dpoit.setSize(width, height);
    }

    this.marking.setSize(width, height);
    this.postprocessing.setSize(width, height);
    this.antialiasing.setSize(width, height);
    this.dof.setSize(width, height);
    this.overlay.setSize(width, height);
    this.clipGhost.setSize(width, height);
  }

  renderEmissiveBloom(b: PassBuilder, renderer: Renderer, camera: ICamera, scene: Scene, transparency: boolean): void {
    const bloom = this.postprocessing.bloom;
    b.begin(bloom.emissiveTarget, { label: 'emissive' });
    // (0,0,0,0) clear so the MAX blend in renderEmissiveTransparent isn't polluted by a white clear
    if (b.drawing) renderer.clear(false, true, true);
    // occlude emitters against real opaque depth so glow can't bleed through opaque foreground; packed depth builds its own
    const occludeWithOpaqueDepth = !this.packedDepth;
    if (occludeWithOpaqueDepth) {
      b.begin(this.pass(bloom.emissiveTarget, 'opaque-texture'), { label: 'emissive' });
    }
    b.renderer({ name: 'emissiveOpaque', occludeWithOpaqueDepth }, scene.primitives, () =>
      renderer.renderEmissiveOpaque(scene.primitives, camera, this.depthTextureTransparent, occludeWithOpaqueDepth),
    );
    if (transparency && scene.opacityAverage < 1) {
      b.renderer({ name: 'emissiveTransparent' }, scene.primitives, () =>
        renderer.renderEmissiveTransparent(scene.primitives, camera, this.depthTextureTransparent),
      );
    }
  }

  private _renderBloom(
    b: PassBuilder,
    renderer: Renderer,
    camera: ICamera,
    scene: Scene,
    postprocessingProps: PostprocessingProps,
  ): boolean {
    if (!BloomPass.isActive(scene, postprocessingProps) || postprocessingProps.bloom.name !== 'on') return false;
    const bloom = this.postprocessing.bloom;
    const params = postprocessingProps.bloom.params;
    const emissiveBloom = params.mode === 'emissive';

    if (emissiveBloom) {
      this.renderEmissiveBloom(b, renderer, camera, scene, params.transparency);
    }

    bloom.update(
      this.colorTarget.texture,
      this.transparentColorTarget.texture,
      bloom.emissiveTarget.texture,
      this.depthTextureOpaque,
      this.depthTextureTransparent,
      params,
      camera,
      true,
      // opaque only: the transparent targets are neither drawn nor read
      scene.opacityAverage < 1,
    );
    bloom.render(b, camera.viewport);
    return true;
  }

  private renderPostprocessing(
    b: PassBuilder,
    renderer: Renderer,
    camera: ICamera,
    scene: Scene,
    transparentBackground: boolean,
    postprocessingProps: PostprocessingProps,
  ) {
    this.postprocessing.render(
      b,
      camera,
      scene,
      false,
      transparentBackground,
      renderer.props.backgroundColor,
      postprocessingProps,
      renderer.light,
      renderer.ambientColor,
      this._renderBloom(b, renderer, camera, scene, postprocessingProps),
    );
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
    if (VolumePass.isEnabled(this.volumeScale, this.packedDepth)) {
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
      PostprocessingPass.isTransparentDepthRequired(scene, props)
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
    toDrawingBuffer: boolean,
    transparentBackground: boolean,
    postprocessingProps: PostprocessingProps,
  ) {
    if (toDrawingBuffer) {
      b.begin(this.drawTarget, { label: 'opaque' });
    } else {
      b.begin(this.pass(this.colorTarget, this.opaqueDepth), { label: 'opaque' });
    }

    if (b.drawing) renderer.clear(true);
    if (scene.hasOpaque) {
      b.renderer({ name: 'opaque' }, scene.primitives, () => renderer.renderOpaque(scene.primitives, camera));
      if (!toDrawingBuffer) this.planOpaqueSecond(b, renderer, camera, scene, this.colorTarget, this.opaqueDepth);
    }

    if (!toDrawingBuffer) {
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
        } else if (transparentDepth) {
          // back from the transparent depth (an overlay's occlusion needs it without post-processing)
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

  private planEye(
    b: PassBuilder,
    ctx: RenderContext<ICamera>,
    toDrawingBuffer: boolean,
    transparentBackground: boolean,
    props: Props,
    skipMarking: boolean,
    asIfMarked: boolean,
  ) {
    const { renderer, camera, scene, frame } = ctx;
    if (camera.disabled) return;
    this.volumeScale = props.volumeResolutionScale;
    this.skippedDraws = this.graphics.stats.skippedDraws;

    const volumeRendering = scene.volumes.renderables.length > 0;
    // the overlay tests against the opaque depth texture, which drawing straight to the drawing buffer doesn't write
    const overlayEnabled = ctx.helper.overlay.isEnabled;
    this.overlayEnabled = overlayEnabled;
    // the ghost's composite reads the opaque depth texture too
    const clipGhostEnabled = ClipGhostPass.isEnabled(props.clipGhost, scene);
    this.clipGhostEnabled = clipGhostEnabled;
    const postprocessingEnabled = PostprocessingPass.isEnabled(scene, props.postprocessing);
    const antialiasingEnabled = AntialiasingPass.isEnabled(props.postprocessing);
    const dofEnabled = DofPass.isEnabled(props.postprocessing);
    const hasMarking = !skipMarking && (asIfMarked || MarkingPass.hasMarking(scene, props));
    // marking is composed onto the finished image, which therefore has to be readable
    const offscreen = !toDrawingBuffer || hasMarking;
    const wboit = this.transparencyMode === 'wboit' && this.wboit.supported;
    const dpoit = !wboit && this.transparencyMode === 'dpoit' && this.dpoit.supported;
    const blendedToDrawingBuffer =
      !volumeRendering &&
      !overlayEnabled &&
      !clipGhostEnabled &&
      !postprocessingEnabled &&
      !antialiasingEnabled &&
      !dofEnabled &&
      !offscreen;
    // two phases where the opaque depth is in the texture the pyramid reads
    const opaqueDepthTexture = wboit || dpoit || (!blendedToDrawingBuffer && !this.packedDepth);
    // packed: the depth pass after the opaque pass writes the texture's target
    this.opaqueDepthDrawn = wboit || dpoit || !blendedToDrawingBuffer;
    this.occlusion = opaqueDepthTexture ? ctx.occlusion : undefined;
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
      // no pass open yet: GPU culling for the frame's passes with this camera (others draw the CPU culling's lists)
      renderer.prepareCull(scene.primitives, !!this.occlusion, clipGhostEnabled);
      // and the gaussian splats' order for this view (compute on WebGPU)
      renderer.prepareGaussianSplats(scene, camera);
      // and the sphere raster of this view, resolved in its opaque pass
      renderer.prepareSphereRaster(scene.primitives, camera);
    }

    if (transparentBackground && !antialiasingEnabled && !dofEnabled && !offscreen && !postprocessingEnabled) {
      b.begin(this.drawTarget, { label: 'background clear' });
      if (b.drawing) renderer.clear(false);
    }

    let oitEnabled = false;
    if (wboit) {
      this._renderWboit(b, renderer, camera, scene, transparentBackground, props.postprocessing);
      oitEnabled = true;
    } else if (dpoit) {
      this._renderDpoit(b, renderer, camera, scene, props.dpoitIterations, transparentBackground, props.postprocessing);
      oitEnabled = true;
    } else {
      this._renderBlended(
        b,
        renderer,
        camera,
        scene,
        blendedToDrawingBuffer,
        transparentBackground,
        props.postprocessing,
      );
    }

    const target = postprocessingEnabled
      ? this.postprocessing.target
      : offscreen || volumeRendering || overlayEnabled || clipGhostEnabled || oitEnabled || dofEnabled
        ? this.colorTarget
        : this.drawTarget;

    if (clipGhostEnabled && props.clipGhost.name === 'on') {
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
      );
    }

    b.begin(this.pass(target, this.opaqueDepth), { label: 'helpers' });
    // with DOF, the overlay after it (`_renderOutput`)
    this._renderHelpers(b, ctx, target, !dofEnabled);

    const output = this._renderOutput(b, ctx, props, {
      offscreen,
      postprocessingEnabled,
      antialiasingEnabled,
      dofEnabled,
      colorTargetOutput: volumeRendering || overlayEnabled || clipGhostEnabled || oitEnabled,
    });

    if (!output) {
      if (b.drawing) this.marking.invalidate();
    } else if (!skipMarking) {
      this.marking.present(b, ctx, props, {
        base: output,
        toDrawingBuffer,
        offsets: SingleSample,
        restart: true,
        samples: 1,
        shading: this.getMarkingShading(scene, props.postprocessing),
        transparentDepth: this.getMarkingTransparentDepth(scene, props.postprocessing),
        opaqueDepth: this.markingOpaqueDepth,
        opaqueDepthJitter: this.markingOpaqueDepthJitter,
        asIfMarked,
      });
    }

    if (b.drawing) this.graphics.flush();
  }

  private _renderHelpers(b: PassBuilder, ctx: RenderContext<ICamera>, target: RenderTarget, withOverlay: boolean) {
    const { renderer, camera, helper, frame } = ctx;
    if (helper.debug.isEnabled || helper.pointer.isEnabled) {
      if (helper.debug.isEnabled) {
        if (b.drawing) helper.debug.syncVisibility();
        for (const scene of helper.debug.scenes) {
          this.renderBlended(b, renderer, scene, camera);
        }
      }
      if (helper.pointer.isEnabled) {
        if (b.drawing) {
          helper.pointer.setCamera(camera);
          renderer.update(helper.pointer.camera, helper.pointer.scene, frame);
        }
        this.renderBlended(b, renderer, helper.pointer.scene, helper.pointer.camera);
      }
    }

    if (withOverlay && (helper.overlay.isEnabled || helper.screen.isEnabled)) {
      this.overlay.render(b, ctx, target, this.depthTextureOpaque, target === this.drawTarget);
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
   * DOF, the overlay where DOF is on (never blurred: drawn after it), then antialiasing (last: an edge DOF softened
   * needs no smoothing, a gizmo's does), or a copy to the drawing buffer
   */
  private _renderOutput(
    b: PassBuilder,
    ctx: RenderContext<ICamera>,
    props: Props,
    flags: {
      offscreen: boolean;
      postprocessingEnabled: boolean;
      antialiasingEnabled: boolean;
      dofEnabled: boolean;
      /** without post-processing, the image is in the color target (volumes, OIT, the overlay) */
      colorTargetOutput: boolean;
    },
  ): RenderTarget | undefined {
    const { camera, scene, helper } = ctx;
    const { offscreen, postprocessingEnabled, antialiasingEnabled, dofEnabled, colorTargetOutput } = flags;
    const toBuffer = !offscreen;

    // the image so far; none: drawn straight to the drawing buffer (as `_renderBlended` was told)
    let image: RenderTarget | undefined = postprocessingEnabled
      ? this.postprocessing.target
      : colorTargetOutput || dofEnabled || antialiasingEnabled || offscreen
        ? this.colorTarget
        : undefined;

    const { dof } = props.postprocessing;
    if (dofEnabled && dof.name === 'on' && image) {
      const overlayEnabled = helper.overlay.isEnabled || helper.screen.isEnabled;
      this.dof.update(
        camera,
        image.texture,
        this.depthTargetOpaque?.texture || this.depthTextureOpaque,
        this.depthTextureTransparent,
        dof.params,
        scene.boundingSphereVisible,
        props.transparentBackground,
      );
      const last = toBuffer && !antialiasingEnabled && !overlayEnabled;
      this.dof.render(b, camera.viewport, last ? undefined : this.dof.target);
      image = last ? undefined : this.dof.target;
      if (overlayEnabled) this.overlay.render(b, ctx, this.dof.target, this.depthTextureOpaque);
    }

    if (antialiasingEnabled && image) {
      this.antialiasing.render(b, camera, image.texture, toBuffer, props.postprocessing);
    } else if (toBuffer && image) {
      this.copyToDrawingBuffer(b, image, camera.viewport);
    }

    return offscreen ? this.getColorTarget(scene, props.postprocessing) : undefined;
  }

  private copyToDrawingBuffer(b: PassBuilder, src: RenderTarget, viewport: Viewport) {
    if (this.copyFbo.values.tColor.ref.value !== src.texture) {
      ValueCell.update(this.copyFbo.values.tColor, src.texture);
      this.copyFbo.update();
    }

    b.begin(this.drawTarget, { label: 'copy' });
    if (b.drawing) {
      const { x, y, width, height } = viewport;
      this.graphics.setViewport(x, y, width, height);
      this.graphics.setScissor(x, y, width, height);
    }
    b.quad(this.copyFbo, RenderState.Default);
  }

  render(ctx: RenderContext, props: Props, toDrawingBuffer: boolean, skipMarking = false) {
    if (isTimingMode) this.graphics.timer.group('DrawPass.render');
    this.plan(this.renderBuilder, ctx, props, toDrawingBuffer, skipMarking);
    if (isTimingMode) this.graphics.timer.groupEnd('DrawPass.render');
  }

  /**
   * Makes the pipelines and resources of `render` with these arguments ready without drawing (see `PassBuilder`);
   * resolves when they are
   */
  prepare(ctx: RenderContext, props: Props, toDrawingBuffer: boolean, skipMarking = false): Promise<void> {
    const b = createPrepareBuilder(this.graphics, ctx.renderer);
    this.plan(b, ctx, props, toDrawingBuffer, skipMarking);
    return b.whenReady();
  }

  /**
   * What `render` draws, see `PassBuilder`; `asIfMarked` draws marking as if objects were marked (preparing marking,
   * which draws only marked objects, before the first hover)
   */
  plan(
    b: PassBuilder,
    ctx: RenderContext,
    props: Props,
    toDrawingBuffer: boolean,
    skipMarking = false,
    asIfMarked = false,
  ) {
    const { renderer, camera, scene } = ctx;

    this.postprocessing.setTransparentBackground(props.transparentBackground);
    const transparentBackground = this.isTransparentBackground(scene, props);

    renderer.setTransparentBackground(transparentBackground);
    if (b.drawing) {
      renderer.setDrawingBufferSize(this.colorTarget.getWidth(), this.colorTarget.getHeight());
      renderer.setPixelRatio(this.graphics.pixelRatio);
    }

    if (StereoCamera.is(camera)) {
      const timing = isTimingMode && b.drawing;
      if (timing) this.graphics.timer.group('StereoCamera.left');
      this.planEye(
        b,
        { ...ctx, camera: camera.left },
        toDrawingBuffer,
        transparentBackground,
        props,
        skipMarking,
        asIfMarked,
      );
      if (timing) this.graphics.timer.groupEnd('StereoCamera.left');
      if (!b.drawing) return; // the right eye draws as the left one
      if (timing) this.graphics.timer.group('StereoCamera.right');
      this.planEye(
        b,
        { ...ctx, camera: camera.right },
        toDrawingBuffer,
        transparentBackground,
        props,
        skipMarking,
        asIfMarked,
      );
      if (timing) this.graphics.timer.groupEnd('StereoCamera.right');
      // only the second eye is left in the target, which is not a valid recompose source
      this.marking.invalidate();
    } else {
      this.planEye(b, { ...ctx, camera }, toDrawingBuffer, transparentBackground, props, skipMarking, asIfMarked);
    }
  }

  private isTransparentBackground(scene: Scene, props: Props) {
    const pp = props.postprocessing;
    const backgroundEnabled = this.postprocessing.background.isEnabled(pp);
    // premultiplied scene so bloom can composite the solid background last
    const bloomCompositesBackground =
      !props.transparentBackground && !backgroundEnabled && BloomPass.isActive(scene, pp);
    return props.transparentBackground || backgroundEnabled || bloomCompositesBackground;
  }

  /** shading of the last render that marking tint and dim keep, or null if there is none */
  getMarkingShading(scene: Scene, postprocessingProps: PostprocessingProps): MarkingShading | null {
    if (!SsaoPass.isEnabled(postprocessingProps)) return null;
    return PostprocessingPass.isTransparentSsaoEnabled(scene, postprocessingProps)
      ? this.ssaoShadingTransparent
      : this.ssaoShading;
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
    return PostprocessingPass.isTransparentDepthRequired(scene, postprocessingProps)
      ? this.depthTextureTransparent
      : null;
  }

  /** The target an offscreen image ends in: the last of antialiasing, DOF, post-processing (`_renderOutput`) */
  getColorTarget(scene: Scene, postprocessingProps: PostprocessingProps): RenderTarget {
    if (AntialiasingPass.isEnabled(postprocessingProps)) {
      return this.antialiasing.target;
    } else if (DofPass.isEnabled(postprocessingProps)) {
      return this.dof.target;
    } else if (PostprocessingPass.isEnabled(scene, postprocessingProps)) {
      return this.postprocessing.target;
    }
    return this.colorTarget;
  }
}
