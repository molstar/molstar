/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { RenderTargetType } from '@molstar/graphics/gl/context';
import type { ColorSpace } from '@molstar/graphics/gl/renderer';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import type { Scene } from '@molstar/graphics/gl/scene';
import type { TextureFilter } from '@molstar/graphics/gl/texture';
import type { ICamera } from '../camera.js';
import type { PassBuilder } from '../passes/pass-builder.js';
import { getHdrColorType } from '../passes/hdr.js';
import type { PassTargets } from '../passes/pass-targets.js';
import type { FrameProducts } from '../passes/products.js';
import {
  type EffectContext,
  type EffectInstance,
  type EffectIO,
  type EffectLight,
  type EffectView,
  type EffectPhase,
  type EffectStage,
  PassEffectBuilder,
  type ScreenEffect,
  EffectStages,
  underHelpers,
} from './effect.js';
import { type CanvasEffect, type EffectHolder, listenUnlisted, unlisten } from './effect-list.js';
import { ToneMappingEffect } from './tone-mapping.js';

/** The output step's value where it draws though off: a clamp (`EffectChain.setHdr`) */
const OutputStepOff = { name: 'off', params: {} } as const;

/** The post-processing props the chain reads: `enabled`, and each effect's value by its id */
export type EffectChainProps = { readonly enabled: boolean } & { readonly [id: string]: any };

/** What the chain draws over: the image so far and the frame's */
export interface EffectChainIO {
  readonly input: RenderTarget;
  /** where the last effect draws; the chain's `target` where undefined */
  readonly output?: 'drawing-buffer' | RenderTarget;
  readonly products: FrameProducts;
  readonly camera: ICamera;
  readonly scene: Scene;
  /** the effects of this phase only (`ScreenEffect.phase`); all where undefined: the image is not accumulated */
  readonly phase?: EffectPhase;
  /** whether the helpers' overlay is drawn (`afterImage`): the effects under it then per sample (`phaseOf`) */
  readonly overlay?: boolean;
  /** the view's frames (`EffectIO.view`) */
  readonly view?: EffectView;
  /** the scene's lights (`EffectIO.light`) */
  readonly light?: EffectLight;
  /** the time of an image without a view (`EffectIO.time`) */
  readonly time?: number;
}

/**
 * The phase `effect` runs in. Where the helpers' overlay is drawn, the effects up to the last under it (`underHelpers`:
 * the image stages, `ScreenEffect.belowHelpers`) run per sample, whatever they declare (`perSample`): the overlay is
 * drawn after them, and drawn per sample it is antialiased as the scene (jittered, averaged); drawn once on the average
 * it would be aliased
 */
function phaseOf(effect: ScreenEffect, perSample: boolean): EffectPhase {
  return perSample ? 'sample' : (effect.phase ?? 'sample');
}

/**
 * The stage `effect` runs in: an underlay's the first, whatever it declares (it runs first of the chain, beneath the
 * scene: `ScreenEffect.underlay`), its declared one else
 */
function stageOf(effect: ScreenEffect): EffectStage {
  return effect.underlay ? EffectStages[0] : effect.stage;
}

/** whether `a` declares a class constraint putting it before `b` (`ScreenEffect.after`, `before`, as `orderEffects`) */
function precedes(a: ScreenEffect, b: ScreenEffect) {
  return !!(
    (b.after && a.classes?.some((c) => b.after!.includes(c))) ||
    (a.before && b.classes?.some((c) => a.before!.includes(c)))
  );
}

/**
 * `effects` (in stage order) with the output step where they lack it: at its stage, after the underlays, by the class
 * constraints of the effects of its stage (`orderEffects`), what they leave open by its order
 */
function withOutputStep(effects: readonly ScreenEffect[]): readonly ScreenEffect[] {
  if (effects.includes(ToneMappingEffect)) return effects;
  const stage = EffectStages.indexOf(ToneMappingEffect.stage);
  let at = 0;
  while (at < effects.length) {
    const e = effects[at];
    if (e.underlay) {
      at++;
      continue;
    }
    const s = EffectStages.indexOf(e.stage);
    if (s > stage || (s === stage && e.order > ToneMappingEffect.order)) break;
    at++;
  }
  // after the last effect of its stage to precede it, before the first to follow it (the former where they contradict)
  let lower = 0;
  let upper = effects.length;
  for (let i = 0; i < effects.length; ++i) {
    const e = effects[i];
    if (e.underlay || EffectStages.indexOf(e.stage) !== stage) continue;
    if (precedes(e, ToneMappingEffect)) lower = i + 1;
    if (upper === effects.length && precedes(ToneMappingEffect, e)) upper = i;
  }
  at = Math.max(lower, Math.min(at, upper));
  return [...effects.slice(0, at), ToneMappingEffect, ...effects.slice(at)];
}

/** Whether `effects` list another descriptor of the output step's id (`ToneMappingEffect` replaced) */
function isOutputStepReplaced(effects: readonly ScreenEffect[]) {
  return effects.some((e) => e.id === ToneMappingEffect.id && e !== ToneMappingEffect);
}

/** A mutable `EffectIO`: one per chain, no allocation per frame */
type MutableIO = { -readonly [K in keyof EffectIO]: EffectIO[K] };

/**
 * The output chain: the enabled effects in stage order (`EffectStage`, then `order`, then id) over an image, each
 * reading the last one's result; the last draws into the output, the others into the chain's targets (alternating).
 * The effects are the view's (`use`: its `EffectList.screen`), the instances the chain's, one per descriptor
 */
export class EffectChain implements EffectHolder {
  /** the result where no output is given */
  readonly target: RenderTarget;
  /**
   * the results before the last, alternating; linear, as the composed image the first effect reads (the draw pass's
   * color target): an effect sampling between texels (FXAA, SMAA) reads the same after another effect as first
   */
  private readonly internal: [RenderTarget, RenderTarget];
  /**
   * the results before the output step (`ToneMappingEffect`) while the input keeps light above 1 (`setHdr`): of the
   * HDR colour type (half-float where the context has it), so the `optics` effects keep the light; made on first use
   */
  private readonly internalHdr: [RenderTarget, RenderTarget];
  /** whether the input keeps light above 1 (`setHdr`): the output step then draws, as a clamp where off */
  private hdr = false;
  /** whether the last plan's result is in linear light (`resultLinear`) */
  private _resultLinear = false;
  /** the type of the half-float targets (`getHdrColorType`) */
  private readonly hdrType: RenderTargetType;
  /** the space of the input (`setColorSpace`): linear light up to the output step, which encodes it to sRGB */
  private colorSpace: ColorSpace = 'display';
  /** whether the image is shown in the extended range (`setExtended`) */
  private extended = false;
  /** the effects drawn (`use`), in stage order */
  private effects: readonly ScreenEffect[];
  /**
   * `effects` with the output step (`ToneMappingEffect`) where they lack it, at its stage: drawn where the input keeps
   * light above 1 whatever the view lists (`setHdr`), the encode to sRGB of linear light
   */
  private withOutputStep: readonly ScreenEffect[];
  /**
   * whether another descriptor of the output step's id is listed (a replacement, `EffectList.replace`): the value of
   * that id its, the output step drawn as a clamp (`OutputStepOff`)
   */
  private outputStepReplaced = false;
  /**
   * made when an effect first draws or is checked for support (`collect`), kept after: its programs then linked
   * only for effects that draw, its targets' storage released by `PassTargets` when unused
   */
  private readonly instances = new Map<ScreenEffect, EffectInstance>();
  private readonly builder: PassEffectBuilder;
  /** the effects of the plan being made (`collect`) */
  private readonly active: ScreenEffect[] = [];
  /** the effects that draw, of all stages and phases (`collect`): where the overlay goes */
  private readonly drawing: ScreenEffect[] = [];
  private readonly io: MutableIO;
  private readonly ctx: EffectContext;

  constructor(
    targets: PassTargets,
    /** in stage order (`EffectList.screen`) */
    effects: readonly ScreenEffect[],
    width: number,
    height: number,
    /** of `target` */
    filter: TextureFilter = 'nearest',
  ) {
    const { graphics } = targets;
    this.target = targets.createRenderTarget(width, height, 'none', 'uint8', filter);
    this.internal = [
      targets.createRenderTarget(width, height, 'none', 'uint8', 'linear'),
      targets.createRenderTarget(width, height, 'none', 'uint8', 'linear'),
    ];
    const hdrType: RenderTargetType = getHdrColorType(graphics);
    this.hdrType = hdrType;
    this.internalHdr = [
      targets.createRenderTarget(width, height, 'none', hdrType, 'linear'),
      targets.createRenderTarget(width, height, 'none', hdrType, 'linear'),
    ];
    const target = this.target;
    // the size read when an instance is made, after resizes
    this.ctx = {
      graphics,
      targets,
      get width() {
        return target.getWidth();
      },
      get height() {
        return target.getHeight();
      },
      input: target.texture,
    };
    this.effects = effects;
    this.withOutputStep = withOutputStep(effects);
    this.outputStepReplaced = isOutputStepReplaced(effects);
    this.builder = new PassEffectBuilder(graphics);
    this.ref = listenUnlisted(this);
    this.io = {
      input: this.target.texture,
      output: this.target,
      products: undefined as unknown as FrameProducts,
      viewport: undefined as unknown as EffectIO['viewport'],
      camera: undefined as unknown as ICamera,
      scene: undefined as unknown as Scene,
    };
  }

  /**
   * Whether the images the chain draws over keep light above 1 (the draw pass's colour type): the output
   * step (`ToneMappingEffect`, per sample) then draws whatever its value, as a clamp where off, so that the effects after
   * it, and an accumulation of the samples, see display values; the effects before it draw into half-float targets
   */
  setHdr(hdr: boolean) {
    this.hdr = hdr;
  }

  /**
   * The space the images the chain draws over are in (`RendererProps.colorSpace`): linear light, the effects up to the
   * output step see it (`EffectIO.linear`), which encodes to sRGB; display values after it
   */
  setColorSpace(colorSpace: ColorSpace) {
    this.colorSpace = colorSpace;
  }

  /**
   * Whether the image is shown in the extended range (`DisplayRange`: a canvas's): the output step keeps
   * the light above 1 (`EffectIO.extended`), and the targets after it are half-float as those before it
   */
  setExtended(extended: boolean) {
    this.extended = extended;
  }

  /**
   * The phase `effect` runs in (`phaseOf`); the output step in linear light once on the accumulated image: the samples
   * averaged in linear light (antialiased as light mixes), encoded once. Per sample where the helpers' overlay is drawn
   */
  private phaseOf(effect: ScreenEffect, overlay: boolean, perSample: boolean): EffectPhase {
    if (effect === ToneMappingEffect && this.colorSpace === 'linear' && !overlay) return 'output';
    return phaseOf(effect, perSample);
  }

  /**
   * Whether the result of the last plan that drew is in linear light: the samples' before the output step (it runs on
   * their accumulation); after the output step, sRGB values
   */
  get resultLinear() {
    return this._resultLinear;
  }

  /** Draws `effects` (in stage order, `EffectList.screen`) from now on: the view's */
  use(effects: readonly ScreenEffect[]) {
    this.effects = effects;
    this.withOutputStep = withOutputStep(effects);
    this.outputStepReplaced = isOutputStepReplaced(effects);
  }

  /** the value `effect` draws with in `props` (enabled): its id's, but the output step's where its id is another's */
  private valueOf(effect: ScreenEffect, props: EffectChainProps) {
    return effect === ToneMappingEffect && this.outputStepReplaced ? OutputStepOff : props[effect.id];
  }

  /**
   * the instance of `effect`, made on first use; undefined where making it threw (said once, the effect then skipped as
   * unsupported until its descriptor is replaced: a frame never throws for it)
   */
  private instanceOf(effect: ScreenEffect) {
    let instance = this.instances.get(effect);
    if (!instance) {
      if (this.failed.has(effect)) return undefined;
      try {
        instance = effect.create(this.ctx);
      } catch (e) {
        this.failed.add(effect);
        console.error(`Screen effect '${effect.id}' could not be made; it is skipped`, e);
        return undefined;
      }
      this.instances.set(effect, instance);
    }
    return instance;
  }

  /** the descriptors whose instance could not be made (`instanceOf`) */
  private readonly failed = new WeakSet<ScreenEffect>();

  /**
   * the effects drawing with `props`, of `stages` and `phase` (all where undefined; `overlay`: as `EffectChainIO`),
   * into `active`
   */
  private collect(
    props: EffectChainProps,
    scene: Scene,
    stages?: readonly EffectStage[],
    phase?: EffectPhase,
    overlay = false,
  ) {
    const { active, drawing } = this;
    active.length = 0;
    drawing.length = 0;
    // where the input keeps light above 1 the output step draws, as a clamp where off: also where the effects are off
    // or the view lists none (what is shown is never linear light, nor clipped by an 8-bit target unmapped)
    if (!props.enabled && !this.hdr) return active;
    for (const effect of this.hdr ? this.withOutputStep : this.effects) {
      const value = this.valueOf(effect, props);
      const outputStep = this.hdr && effect === ToneMappingEffect;
      if (!props.enabled && !outputStep) continue;
      if (!outputStep && (value === undefined || !effect.isEnabled(value, scene))) continue;
      // without the overlay the stages and phase decide alone (where the overlay goes needs every effect that draws):
      // no instance made of an effect not planned (a chain of the antialias stage, the marking pass's; on WebGL an
      // instance compiles its programs)
      if (!overlay && stages && !stages.includes(stageOf(effect))) continue;
      if (!overlay && phase && this.phaseOf(effect, false, false) !== phase) continue;
      const instance = this.instanceOf(effect);
      if (!instance || (instance.isSupported && !instance.isSupported(value))) continue;
      drawing.push(effect);
    }
    // where the overlay is drawn: after the last effect under it, those up to it per sample; an underlay in its own
    // phase (beneath the scene and its helpers, drawn once on an accumulated image where it says so)
    let cut = -1;
    if (overlay) for (let i = 0; i < drawing.length; ++i) if (underHelpers(drawing[i])) cut = i;
    for (let i = 0; i < drawing.length; ++i) {
      const effect = drawing[i];
      if (stages && !stages.includes(stageOf(effect))) continue;
      if (phase && this.phaseOf(effect, overlay, i <= cut && !effect.underlay) !== phase) continue;
      active.push(effect);
    }
    return active;
  }

  /**
   * Whether an effect of `stages` and `phase` (all where undefined) draws with `props`; `overlay`: whether the helpers'
   * overlay is drawn (`EffectChainIO.overlay`)
   */
  isEnabled(
    props: EffectChainProps,
    scene: Scene,
    stages?: readonly EffectStage[],
    phase?: EffectPhase,
    overlay = false,
  ) {
    return this.collect(props, scene, stages, phase, overlay).length > 0;
  }

  /**
   * Whether an underlay (`ScreenEffect.underlay`) draws with `props`, in any phase: the scene then composed with a
   * transparent background (`DrawPass.isSceneTransparent`)
   */
  hasUnderlay(props: EffectChainProps, scene: Scene) {
    if (!props.enabled) return false;
    for (const effect of this.effects) {
      if (!effect.underlay) continue;
      const value = props[effect.id];
      if (value === undefined || !effect.isEnabled(value, scene)) continue;
      const instance = this.instanceOf(effect);
      if (!instance || (instance.isSupported && !instance.isSupported(value))) continue;
      return true;
    }
    return false;
  }

  /**
   * Whether the chain draws the helpers' overlay with `props` in `phase` (`overlay`: whether there is one): after an
   * effect under it that draws (`underHelpers`); else the caller draws it with the scene's helpers
   */
  drawsHelpers(props: EffectChainProps, scene: Scene, phase?: EffectPhase, overlay = false) {
    const active = this.collect(props, scene, undefined, phase, overlay);
    for (let i = 0; i < active.length; ++i) if (underHelpers(active[i])) return true;
    return false;
  }

  /**
   * Draws the effects of `stages` (all where undefined) and `io.phase` enabled with `props` over `io.input`, the last into
   * `io.output` (the chain's `target` where undefined). `afterImage` draws over the result of the image's stages where
   * an effect of it drew (the helpers' overlay, not blurred by them). Returns where the result is: `'output'`, a
   * chain target where `afterImage` drew last and the output is the drawing buffer (for the caller to copy), or
   * undefined where nothing drew (the output not written)
   */
  plan(
    b: PassBuilder,
    io: EffectChainIO,
    props: EffectChainProps,
    stages?: readonly EffectStage[],
    afterImage?: (b: PassBuilder, target: RenderTarget) => void,
  ): 'output' | RenderTarget | undefined {
    const active = this.collect(props, io.scene, stages, io.phase, io.overlay);
    if (active.length === 0) return undefined;
    const builder = this.builder.use(b);
    const effectIO = this.io;
    effectIO.products = io.products;
    effectIO.camera = io.camera;
    effectIO.viewport = io.camera.viewport;
    effectIO.scene = io.scene;
    effectIO.view = io.view;
    effectIO.light = io.light;
    effectIO.time = io.time;
    const output = io.output ?? this.target;
    let lastImage = -1;
    if (afterImage) {
      for (let i = 0; i < active.length; ++i) if (underHelpers(active[i])) lastImage = i;
    }
    // the effects before the output step keep the light above 1 (half-float targets) where the input does
    const outputStep = this.hdr ? active.indexOf(ToneMappingEffect) : -1;
    // the samples in linear light with the output step after their accumulation (`phaseOf`): all of them keep the
    // light, into half-float targets, the chain's own too (what is accumulated)
    const keepLight = this.hdr && outputStep < 0 && io.phase === 'sample' && this.colorSpace === 'linear';
    // extended: the light above 1 kept after the output step too, to the drawing buffer (also on an accumulated image,
    // the output step run per sample)
    const { extended } = this;
    if (io.output === undefined) b.setType(this.target, keepLight || extended ? this.hdrType : 'uint8');
    this._resultLinear = keepLight;
    effectIO.extended = extended;
    let input = io.input.texture;
    for (let i = 0, n = active.length; i < n; ++i) {
      const effect = active[i];
      const instance = this.instances.get(effect)!;
      const last = i === n - 1;
      // the overlay needs a target to draw over: not the drawing buffer
      const overlay = i === lastImage;
      const internal = keepLight || extended || i < outputStep ? this.internalHdr : this.internal;
      const target = last && !(overlay && output === 'drawing-buffer') ? output : internal[i % 2];
      effectIO.input = input;
      // linear light up to and into the output step (a chain without it: the samples' already encoded)
      effectIO.linear = this.colorSpace === 'linear' && (keepLight || i <= outputStep);
      effectIO.output = target;
      const value = props.enabled ? this.valueOf(effect, props) : undefined;
      instance.plan(builder, effectIO, value ?? (effect === ToneMappingEffect ? OutputStepOff : undefined));
      if (overlay) afterImage!(b, target as RenderTarget);
      if (last) return target === output ? 'output' : (target as RenderTarget);
      input = (target as RenderTarget).texture;
    }
    return 'output';
  }

  setSize(width: number, height: number) {
    if (width === this.target.getWidth() && height === this.target.getHeight()) return;
    this.target.setSize(width, height);
    this.internal[0].setSize(width, height);
    this.internal[1].setSize(width, height);
    this.internalHdr[0].setSize(width, height);
    this.internalHdr[1].setSize(width, height);
    for (const instance of this.instances.values()) instance.setSize(width, height);
  }

  getByteCount() {
    let count = this.target.getByteCount() + this.internal[0].getByteCount() + this.internal[1].getByteCount();
    count += this.internalHdr[0].getByteCount() + this.internalHdr[1].getByteCount();
    for (const instance of this.instances.values()) count += instance.getByteCount();
    return count;
  }

  /** listening for descriptors no list holds any more (`listenUnlisted`), until disposed */
  private readonly ref: WeakRef<EffectHolder>;

  /** Drops the instance of `effect` (no list holds it any more, `EffectUnlisted`): made again on its next use */
  drop(effect: CanvasEffect) {
    const instance = this.instances.get(effect as ScreenEffect);
    if (!instance) return;
    instance.dispose();
    this.instances.delete(effect as ScreenEffect);
  }

  dispose() {
    unlisten(this.ref);
    for (const instance of this.instances.values()) instance.dispose();
    this.instances.clear();
    // the chain's own targets, made through the passes' targets: freed with it, not kept registered there
    this.target.destroy();
    for (const target of this.internal) target.destroy();
    for (const target of this.internalHdr) target.destroy();
  }
}
