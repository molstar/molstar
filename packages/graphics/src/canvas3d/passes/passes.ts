/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { DrawPass } from './draw.js';
import { PickPass } from './pick.js';
import type { MultiSamplePass } from './multi-sample.js';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { AssetManager } from '@molstar/core/util/assets';
import type { IlluminationPass } from './illumination.js';
import { PassTargets } from './pass-targets.js';
import type { PassRegistry } from './pass-set.js';

export class Passes {
  /** the targets of the passes, see `PassTargets` */
  readonly targets: PassTargets;
  readonly draw: DrawPass;
  readonly pick: PickPass;
  /**
   * the accumulating passes, where the set has them (`PassRegistry`; made on first use, kept where removed from the
   * set): what they keep of a view across frames is the view's (`RenderContext.history`)
   */
  get multiSample(): MultiSamplePass | undefined {
    const MultiSample = this.set.get('multiSample');
    if (!MultiSample) return undefined;
    if (this._multiSample?.constructor !== MultiSample) this._multiSample = new MultiSample(this.graphics, this.draw);
    return this._multiSample;
  }
  get illumination(): IlluminationPass | undefined {
    const Illumination = this.set.get('illumination');
    if (!Illumination) return undefined;
    if (this._illumination?.constructor !== Illumination) {
      this._illumination = new Illumination(this.graphics, this.draw);
    }
    return this._illumination;
  }
  private _multiSample: MultiSamplePass | undefined;
  private _illumination: IlluminationPass | undefined;
  /**
   * the view that drew the passes' targets last (its `ViewHistory`): another view reading them in a later frame
   * (marking's base, multi-sampling's first frame, illumination's input) draws them again first
   */
  lastView: object | undefined = undefined;
  /** what the last view left to do on the passes' targets (its marking's samples to add): done before another draws */
  private lastViewFinish: (() => void) | undefined = undefined;

  /**
   * Before `view` (its `ViewHistory`) draws with the passes' targets: where another view drew them last, what it left
   * to do on them done first (`finish`, given with its frame: its marking's samples to add, at once), while they still
   * hold its state (the marking layer, its base and output); then `view` the last, with its own `finish`. Why: a view
   * whose accumulation another view's frame interrupts would find the shared state the other's, and never finish
   */
  claim(view: object, finish?: () => void) {
    if (this.lastView !== view) {
      const previous = this.lastViewFinish;
      this.lastViewFinish = undefined;
      // drawing its own (it claims the passes as their last view again, and leaves nothing)
      previous?.();
    }
    this.lastView = view;
    this.lastViewFinish = finish;
  }

  /** `view` goes: nothing of it done later */
  release(view: object) {
    if (this.lastView !== view) return;
    this.lastView = undefined;
    this.lastViewFinish = undefined;
  }

  constructor(
    private graphics: GraphicsContext,
    assetManager: AssetManager,
    /** the optional passes (the context's, `Canvas3DContext.Attribs.passes`) */
    readonly set: PassRegistry,
    attribs: Partial<{ pickScale: number; transparency: 'wboit' | 'dpoit' | 'blended' }> = {},
  ) {
    const drs = this.graphics.getDrawingBufferSize();
    this.targets = new PassTargets(graphics);
    const transparency = attribs.transparency || 'blended';
    this.draw = new DrawPass(this.targets, assetManager, drs.width, drs.height, transparency, set);
    this.pick = new PickPass(graphics, drs.width, drs.height, attribs.pickScale || 0.25);
  }

  /**
   * What the passes hold beyond the context's lifetime: the background's assets (a skybox's, an image's) in the asset
   * manager; their GPU resources go with the context
   */
  dispose() {
    this.draw.postprocessing.background.dispose();
  }

  /**
   * `dispose`, and frees the passes' targets and pick buffers on the context, which outlives them (a caller's,
   * `Canvas3DContext.fromGraphicsWithoutCanvas` not owning it); the passes are not drawn after
   */
  destroy() {
    this.dispose();
    // the effects' instances: their programs and the targets they made, and their listening for unlisted effects
    this.draw.postprocessing.producers.dispose();
    this.draw.chain.dispose();
    // the passes' own programs (the compose, DOF, SMAA, CAS and the like go with the effects' instances above)
    this.draw.destroy();
    this._multiSample?.destroy();
    this._illumination?.destroy();
    this.pick.dispose();
    this.targets.destroyAll();
  }

  getByteCount() {
    return (
      this.draw.getByteCount() +
      this.pick.getByteCount() +
      (this._multiSample?.getByteCount() ?? 0) +
      (this._illumination?.getByteCount() ?? 0)
    );
  }

  setPickScale(pickScale: number) {
    this.pick.setPickScale(pickScale);
  }

  setTransparency(transparency: 'wboit' | 'dpoit' | 'blended') {
    this.draw.setTransparency(transparency);
  }

  /** The size the targets take from the drawing buffer */
  private targetSize() {
    const drs = this.graphics.getDrawingBufferSize();
    // Avoid setting dimensions to 0x0 because it causes "empty textures are not allowed" error.
    return { width: Math.max(drs.width, 2), height: Math.max(drs.height, 2) };
  }

  /**
   * `updateSize` only where the drawing buffer no longer has the targets' size, or its pixel ratio is not the one the
   * pick's were sized at (no work otherwise)
   */
  syncSize() {
    const { width, height } = this.targetSize();
    const { colorTarget } = this.draw;
    const isSized = width === colorTarget.getWidth() && height === colorTarget.getHeight();
    if (!isSized || !this.pick.isSizedFor(width, height)) this.updateSize();
  }

  updateSize() {
    const { width, height } = this.targetSize();
    this.draw.setSize(width, height);
    this.pick.setSize(width, height);
    this._multiSample?.syncSize();
    this._illumination?.setSize(width, height);
  }
}
