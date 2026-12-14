/**
 * Copyright (c) 2025-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Scene } from '@molstar/graphics/gl/scene';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { GraphicsRenderVariant } from '@molstar/graphics/gl/render-item';
import type { EffectList } from '../effects/effect-list.js';
import { isBloomEnabled, isGlowLightActive } from '../effects/params.js';
import type { ClipGhostOption } from '../passes/clip-ghost.js';
import type { IlluminationProps } from '../passes/illumination.js';
import type { PassRegistry } from '../passes/pass-set.js';
import { MarkingPass, type MarkingProps } from '../passes/marking.js';
import { PostprocessingPass, type PostprocessingProps } from '../passes/postprocessing.js';

/**
 * The overlay layer: where drawn its occlusion reads the transparent depth of the scene (`apply_occlusion`); asked for
 * while it holds objects, a state alone shows one
 */
type OverlayState = { readonly hasObjects: boolean };

export type ShaderManagerProps = {
  marking: MarkingProps;
  postprocessing: PostprocessingProps;
  illumination: IlluminationProps;
  clipGhost: ClipGhostOption;
};

export class ShaderManager {
  static ensureRequired(
    graphics: GraphicsContext,
    scene: Scene,
    overlay: OverlayState,
    passes: PassRegistry,
    effects: EffectList | undefined,
    p: ShaderManagerProps,
  ) {
    const sm = new ShaderManager(graphics, scene, overlay, passes, effects);
    sm.updateRequired(p);
    sm.finalizeRequired(true);
  }

  private readonly required: GraphicsRenderVariant[] = [];

  constructor(
    private readonly graphics: GraphicsContext,
    private readonly scene: Scene,
    private readonly overlay: OverlayState,
    /** the context's optional passes: no variant for an absent one (illumination's tracing, the clip ghost's depth) */
    private readonly passes: PassRegistry,
    /** the view's effects (`Canvas3D.effects`): what of the chain reads the transparent depth */
    private readonly effects: EffectList | undefined,
  ) {}

  /** The variants frames with `p` draw the scene with (marking only while something is marked) */
  static getRequired(
    graphics: GraphicsContext,
    scene: Scene,
    overlay: OverlayState,
    passes: PassRegistry,
    effects: EffectList | undefined,
    p: ShaderManagerProps,
  ): GraphicsRenderVariant[] {
    const required: GraphicsRenderVariant[] = ['color'];
    const illumination = passes.get('illumination')?.isEnabled(graphics, p.illumination) ?? false;
    if (illumination) {
      required.push('tracing');
    }
    if (MarkingPass.isEnabled(p.marking) && scene.markerAverage > 0) {
      required.push('marking');
    }
    // bloom's and the glow light's emissive render (the glow light's on the draw path only: not under illumination)
    if (
      (isBloomEnabled(p.postprocessing) && scene.emissiveAverage > 0) ||
      (!illumination && isGlowLightActive(scene, p.postprocessing))
    ) {
      required.push('emissive');
    }
    if (
      ((overlay.hasObjects ||
        PostprocessingPass.isTransparentDepthRequired(scene, p.postprocessing, effects?.screen ?? [])) &&
        scene.opacityAverage < 1) ||
      !graphics.capabilities.multipleRenderTargets ||
      !graphics.capabilities.depthTexture ||
      illumination ||
      // the ghost of what clip objects remove
      (passes.get('clipGhost')?.isEnabled(p.clipGhost, scene) ?? false)
    ) {
      required.push('depth');
    }
    return required;
  }

  updateRequired(p: ShaderManagerProps) {
    this.required.length = 0;
    this.required.push(
      ...ShaderManager.getRequired(this.graphics, this.scene, this.overlay, this.passes, this.effects, p),
    );
    this.graphics.resources.linkPrograms(this.required);
  }

  finalizeRequired(isSynchronous?: boolean) {
    return this.finalize(this.required, isSynchronous);
  }

  finalize(variants?: GraphicsRenderVariant[], isSynchronous?: boolean) {
    return this.graphics.resources.finalizePrograms(variants, isSynchronous);
  }
}
