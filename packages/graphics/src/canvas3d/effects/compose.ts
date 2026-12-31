/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { ValueCell } from '@molstar/core/util';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Renderer } from '@molstar/graphics/gl/renderer';
import type { Scene } from '@molstar/graphics/gl/scene';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import type { ShaderCode } from '@molstar/graphics/gl/shader-code';
import { createNullTexture, type Texture } from '@molstar/graphics/gl/texture';
import type { ICamera } from '../camera.js';
import type { DrawPass } from '../passes/draw.js';
import type { PassBuilder } from '../passes/pass-builder.js';
import { createTargetCollector, recordTargets, type TargetResource } from '../passes/pass-targets.js';
import type { PostprocessingProps } from '../passes/postprocessing.js';
import type { FrameProductKey } from '../passes/products.js';
import { type CanvasEffect, type EffectHolder, listenUnlisted, unlisten } from './effect-list.js';
import type { ReachView } from './reach.js';

/**
 * A producer of the compose program (internal, not a `ScreenEffect`): its result is folded into the scene colour by
 * the compose program of the path drawing (the draw pass's post-processing, illumination's compose), whose slot for it
 * is closed (SSAO before fog, outlines over transparency, bloom over the background). `id` is its key in
 * `Canvas3DProps.postprocessing`, `param` the definition of its value there
 */
export interface ComposeProducer<V = any> {
  readonly id: string;
  readonly param: PD.Base<V>;
  readonly programs: readonly ShaderCode[];
  /** whether it draws with `props` in the scope (the scene, the path) */
  isActive(props: PostprocessingProps, scope: ComposeScope): boolean;
  /** whether the compose program blends the scene over the background when it is active (bloom) */
  readonly compositesBackground?: boolean;
  /** the products its instance draws (`ComposeProducerInstance.products`): asked for, the instance is made */
  readonly products?: readonly FrameProductKey[];
  /** whether its product `key` is drawn with `props` in `scene` (marking's shading reads it); else where listed */
  isProductDrawn?(key: FrameProductKey, props: PostprocessingProps, scene: Scene): boolean;
  /**
   * how far it reads past a pixel with `props` (on), in frame pixels: what a tile of an image renders past its own part
   * for it (`chainReach`); none where it reads only its own pixel, infinite where it reads the whole frame
   */
  reach?(props: V, view: ReachView): number;
  /**
   * where it reads a tiled frame's context past a tile (`FrameContext`): its reach with `props` (on) that stays in the
   * tile, its reads beyond go to the context; none where it reads no context
   */
  contextReach?(props: V, view: ReachView): number;
  /**
   * whether the context it reads is gathered from the tiles (bloom's frame levels: a first render of every tile) rather
   * than the context's one render: it reads it only past `chainReach`'s `gatherBudget`, then keeping in the tile what
   * its budget does
   */
  readonly contextGathers?: boolean;
  /**
   * how far past the frame it reads the context's depths with `props` (on), in frame pixels: the guard band an image
   * renders its context with (`FrameContext.guard`, at most `ImageTiles.maxGuard`); none where it reads none there
   */
  guardReach?(props: V, view: ReachView): number;
  create(ctx: ComposeContext): ComposeProducerInstance<V>;
}

export interface ComposeContext {
  /** the draw pass the producer draws for: its targets, depths and renderer passes */
  readonly drawPass: DrawPass;
  readonly width: number;
  readonly height: number;
  /** the emitters drawn once a compose for every producer reading them (bloom, the glow light) */
  readonly emissive: EmissiveRenders;
  /**
   * what a producer binds in its texture slots while it does not draw (`bind`, `active` false), as the compose programs
   * are made: none of its own targets, so that a slot never holds a target its instance destroyed when disposed
   */
  readonly placeholder: Texture;
}

/**
 * The emissive renders of a compose, shared by the producers that read them: each drawn at most once a compose (the
 * emitters are a second draw of the scene's geometry, about as costly as the opaque pass), one with the opaque emitters
 * only and one with the transparent emitters too (the same where the scene is opaque), and the transparent emitters
 * alone (the glow light's, which places them at the transparent depth). Their targets made when first asked for (their
 * storage released by `PassTargets` when unused)
 */
export class EmissiveRenders {
  /** [opaque emitters only, with the transparent emitters, the transparent emitters alone] */
  private readonly targets: (RenderTarget | undefined)[] = [undefined, undefined, undefined];
  private readonly drawn = [false, false, false];

  constructor(
    private readonly drawPass: DrawPass,
    private width: number,
    private height: number,
  ) {}

  /** Before a compose's producers plan: nothing drawn yet */
  reset() {
    this.drawn[0] = this.drawn[1] = this.drawn[2] = false;
  }

  /**
   * The emissive render of `io`'s scene, with its transparent emitters if `transparency`, against the opaque depth
   * (`DrawPass.renderEmissive`); drawn by the first producer asking for it in a compose
   */
  texture(b: PassBuilder, io: ComposeIO, transparency: boolean): Texture {
    const i = transparency && io.scene.opacityAverage < 1 ? 1 : 0;
    const target = this.target(b, io, i);
    if (!this.drawn[i]) {
      this.drawPass.renderEmissive(b, io.renderer, io.camera, io.scene, target, i === 1);
      this.drawn[i] = true;
    }
    return target.texture;
  }

  /** The emissive render of the transparent emitters of `io`'s scene alone (`DrawPass.renderEmissiveTransparentOnly`) */
  transparentTexture(b: PassBuilder, io: ComposeIO): Texture {
    const target = this.target(b, io, 2);
    if (!this.drawn[2]) {
      this.drawPass.renderEmissiveTransparentOnly(b, io.renderer, io.camera, io.scene, target);
      this.drawn[2] = true;
    }
    return target.texture;
  }

  /** of the path's colour type (`ComposeIO.colorTarget`): the emitters in linear light or above 1 as the scene (8-bit linear bands) */
  private target(b: PassBuilder, io: ComposeIO, i: number) {
    const target = (this.targets[i] ??= this.drawPass.targets.createRenderTarget(
      this.width,
      this.height,
      'depth-stencil',
      'uint8',
      'linear',
    ));
    b.setType(target, b.typeOf(io.colorTarget));
    return target;
  }

  setSize(width: number, height: number) {
    this.width = width;
    this.height = height;
    for (const target of this.targets) target?.setSize(width, height);
  }

  getByteCount() {
    let count = 0;
    for (const target of this.targets) if (target) count += target.getByteCount();
    return count;
  }

  /** Destroys its targets (made again when next asked for) */
  dispose() {
    for (let i = 0; i < this.targets.length; ++i) {
      this.targets[i]?.destroy();
      this.targets[i] = undefined;
    }
  }
}

/**
 * The path drawing: the draw pass (its post-processing compose) or illumination (its compose over the trace: the
 * opaque layer's occlusion and shadows traced, the producers of the transparent layer and the outlines left)
 */
export type ComposePath = 'draw' | 'illumination';

/** What decides which producers draw, besides the props */
export interface ComposeScope {
  readonly scene: Scene;
  readonly path: ComposePath;
  /** whether outlines are left out (illumination's `ignoreOutline`) */
  readonly ignoreOutline: boolean;
}

/** What a path gives its producers: the scene as it drew it */
export interface ComposeIO extends ComposeScope {
  /**
   * `input`: with the scene's passes, once per input drawn (illumination's input: its iterations reuse it);
   * `compose`: before the compose program. The draw pass plans `compose` only
   */
  readonly phase: 'input' | 'compose';
  /**
   * which drawing of what the producers read (colours, depths, emitters) this is, a number of its own each: planned
   * again for the same one, `compose` keeps what they drew (illumination's iterations). 0: drawn by every plan (the
   * draw pass, which draws the scene each time)
   */
  readonly input: number;
  /** whether the occlusion of the last sample is reused (multi-sampling's `reuseOcclusion`, after its first sample) */
  readonly reuseOcclusion: boolean;
  readonly renderer: Renderer;
  readonly camera: ICamera;
  /** the opaque colour (the draw pass's, or illumination's lit colour) */
  readonly color: Texture;
  /**
   * the path's colour target, whose type the emitters are drawn in (`EmissiveRenders`): the draw pass's, or
   * illumination's compose target (its own type, the draw pass's not set while it runs)
   */
  readonly colorTarget: RenderTarget;
  /** the transparent layer's colour */
  readonly transparentColor: Texture;
  /** whether the opaque colour is fogged (the draw pass's) */
  readonly opaqueFogged: boolean;
  /** whether the transparent colour and depth are read (composited in) */
  readonly blendTransparency: boolean;
  /** whether the transparent depth is cleared before the producer reads it (illumination, opaque scenes) */
  readonly clearTransparentDepth: boolean;
}

/** A compose program's values (the producers' slots among them) */
export type ComposeValues = { readonly [name: string]: ValueCell<any> };

export interface ComposeProducerInstance<V = any> {
  /** draws its result for the compose program, where it draws in `io.phase` */
  plan(b: PassBuilder, io: ComposeIO, props: V): void;
  /** the products it draws (`FrameProducts`: SSAO's) */
  readonly products?: { readonly [K in FrameProductKey]?: Texture };
  /**
   * binds its result into the compose program's `values`, `active` whether it drew this frame; returns whether the
   * program must be updated (a define or a texture changed: a render item reads its textures on update)
   */
  bind(values: ComposeValues, active: boolean): boolean;
  setSize(width: number, height: number): void;
  getByteCount(): number;
  dispose(): void;
}

interface ComposeEntry {
  readonly producer: ComposeProducer;
  /**
   * made when the producer first draws or a product of it is asked for (`product`), kept after: its programs then
   * linked only for producers that draw, its targets' storage released by `PassTargets` when unused. Without one its
   * slots in a compose program stay as made, off
   */
  instance?: ComposeProducerInstance;
  /** whether it drew in the last plan (`plan`) */
  active: boolean;
  /** whether no list holds its producer any more (`ComposeProducers.drop`): its instance disposed, bound off only */
  dropped?: boolean;
}

/**
 * The compose producers of a draw pass: planned per path, bound into the path's compose program. The producers are
 * the view's (`use`: its `EffectList.producers`), the instances the draw pass's, one per descriptor
 */
export class ComposeProducers implements EffectHolder {
  /** the producers drawn (`use`), in the order listed */
  private producers: readonly ComposeProducer[];
  /** every producer used so far: an instance of one no longer listed has its slots bound off */
  private readonly entries = new Map<ComposeProducer, ComposeEntry>();
  /**
   * `entries`' values, iterated per frame without an iterator allocated; and the entries of descriptors no list holds
   * any more (`drop`: their instances disposed, kept to bind their slots off)
   */
  private readonly all: ComposeEntry[] = [];
  /** listening for descriptors no list holds any more (`listenUnlisted`), until disposed */
  private readonly ref: WeakRef<EffectHolder>;

  /** the context instances are made with, its size kept by `setSize` */
  private readonly ctx: { -readonly [K in keyof ComposeContext]: ComposeContext[K] };

  constructor(producers: readonly ComposeProducer[], ctx: Omit<ComposeContext, 'emissive' | 'placeholder'>) {
    this.producers = producers;
    this.ctx = {
      ...ctx,
      emissive: new EmissiveRenders(ctx.drawPass, ctx.width, ctx.height),
      placeholder: createNullTexture(),
    };
    this.ref = listenUnlisted(this);
  }

  /** the input (`ComposeIO.input`) and props the producers' results are of, 0 where another plan drew after */
  private drawnInput = 0;
  private drawnProps: PostprocessingProps | undefined;
  /** the targets those results were drawn with, and the newest generation of their storage then */
  private readonly drawnTargets = new Set<TargetResource>();
  private drawnGeneration = 0;
  /** whether a preparing plan came after: what the producers bind is of its props and scene */
  private isPrepared = false;

  /** Draws `producers` (`EffectList.producers`) from now on: the view's */
  use(producers: readonly ComposeProducer[]) {
    if (producers === this.producers) return;
    this.producers = producers;
    this.drawnInput = 0;
  }

  private entryOf(producer: ComposeProducer) {
    let entry = this.entries.get(producer);
    if (!entry) {
      entry = { producer, active: false };
      this.entries.set(producer, entry);
      this.all.push(entry);
    }
    return entry;
  }

  /** the entry's instance, made where none; undefined where it could not be made (said once, the producer skipped) */
  private instanceOf(entry: ComposeEntry): ComposeProducerInstance | undefined {
    if (!entry.instance) {
      if (this.failed.has(entry.producer)) return undefined;
      try {
        entry.instance = entry.producer.create(this.ctx);
      } catch (e) {
        this.failed.add(entry.producer);
        console.error(`Compose producer '${entry.producer.id}' could not be made; it is skipped`, e);
        return undefined;
      }
      // a dropped entry of its id no longer needed: the new instance binds its slots
      const { id } = entry.producer;
      for (let i = this.all.length - 1; i >= 0; --i) {
        const e = this.all[i];
        if (e.dropped && e.producer.id === id) this.all.splice(i, 1);
      }
    }
    return entry.instance;
  }

  /** the producers whose instance could not be made (`instanceOf`) */
  private readonly failed = new WeakSet<ComposeProducer>();

  /** Whether a producer draws with `props` in `scope` */
  isActive(props: PostprocessingProps, scope: ComposeScope) {
    for (const producer of this.producers) if (producer.isActive(props, scope)) return true;
    return false;
  }

  /** The texture of product `key` a producer draws, undefined where none does */
  product(key: FrameProductKey): Texture | undefined {
    for (const producer of this.producers) {
      if (!producer.products?.includes(key)) continue;
      const texture = this.instanceOf(this.entryOf(producer))?.products?.[key];
      if (texture) return texture;
    }
    return undefined;
  }

  /** Whether the producer of product `key` (the first listed with it) draws it with `props` in `scene` */
  isProductDrawn(key: FrameProductKey, props: PostprocessingProps, scene: Scene) {
    for (const producer of this.producers) {
      if (!producer.products?.includes(key)) continue;
      return producer.isProductDrawn ? producer.isProductDrawn(key, props, scene) : true;
    }
    return false;
  }

  /** Whether the results drawn are there, of `input` and `props`: another view's release may have freed their storage */
  private isDrawn(input: number, props: PostprocessingProps) {
    if (input === 0 || input !== this.drawnInput || props !== this.drawnProps) return false;
    return this.getDrawnGeneration() === this.drawnGeneration;
  }

  private getDrawnGeneration() {
    return this.drawnTargets.size > 0 ? this.ctx.drawPass.targets.newestGenerationOf(this.drawnTargets) : 0;
  }

  /**
   * Draws the producers active with `props` (in order), those of `io.phase`; the active ones bound after (`bind`).
   * `only`: the producer of that id alone (a tiled image's gathering pass, `FrameContext.gathering`). Nothing is drawn
   * where the last plan that drew did the same for the same `io.input`. A preparing one between, which comes at any
   * time (the canvas idle), sets what the producers bind: they bind their results again
   */
  plan(b: PassBuilder, io: ComposeIO, props: PostprocessingProps, only?: string) {
    if (!b.drawing) {
      this.isPrepared = true;
      this.planActive(b, io, props, only);
      return;
    }
    const input = io.phase === 'compose' && only === undefined ? io.input : 0;
    if (this.isDrawn(input, props)) {
      // planned without drawing
      if (this.isPrepared) this.planActive(createTargetCollector(), io, props);
    } else {
      this.drawnInput = 0;
      this.drawnTargets.clear();
      this.planActive(input === 0 ? b : recordTargets(b, (r) => this.drawnTargets.add(r)), io, props, only);
      this.drawnInput = input;
      this.drawnProps = props;
      this.drawnGeneration = this.getDrawnGeneration();
    }
    this.isPrepared = false;
  }

  private planActive(b: PassBuilder, io: ComposeIO, props: PostprocessingProps, only?: string) {
    for (const entry of this.all) entry.active = false;
    this.ctx.emissive.reset();
    for (const producer of this.producers) {
      if (only !== undefined && producer.id !== only) continue;
      const entry = this.entryOf(producer);
      entry.active = producer.isActive(props, io);
      if (!entry.active) continue;
      const instance = this.instanceOf(entry);
      if (instance) instance.plan(b, io, (props as Record<string, any>)[producer.id]);
      else entry.active = false;
    }
  }

  /** Whether a listed producer (`use`) of `id` has an instance: it binds the slots of that id */
  private bindsId(id: string) {
    for (const producer of this.producers) if (producer.id === id && this.entries.get(producer)?.instance) return true;
    return false;
  }

  /**
   * Binds the results of the last plan into `values`; returns whether the program must be updated. A slot is bound by
   * the listed producer of its id (`ComposeProducer.id`) where it has an instance: an instance of another descriptor of
   * that id (replaced, or another view's) is left out, not binding it off in turn; else by that other instance (a
   * dropped one binding its slots off, not left on its destroyed targets)
   */
  bind(values: ComposeValues) {
    let needsUpdate = false;
    for (const { producer, instance, active, dropped } of this.all) {
      if (!instance || ((dropped || !this.producers.includes(producer)) && this.bindsId(producer.id))) continue;
      if (instance.bind(values, active)) needsUpdate = true;
    }
    return needsUpdate;
  }

  /**
   * Drops the instance of producer `effect` (no list holds it any more, `EffectUnlisted`): disposed, made again on its
   * next use. Its entry is kept to bind its slots off (`bind`: the compose programs are bound as they draw, after this),
   * where no other producer of its id binds them
   */
  drop(effect: CanvasEffect) {
    const entry = this.entries.get(effect as ComposeProducer);
    if (!entry) return;
    this.entries.delete(entry.producer);
    entry.active = false;
    entry.dropped = true;
    this.drawnInput = 0;
    if (!entry.instance) {
      this.all.splice(this.all.indexOf(entry), 1);
      return;
    }
    entry.instance.dispose();
  }

  /** Whether a producer compositing the background (`ComposeProducer.compositesBackground`) draws with `props` */
  isCompositingBackground(props: PostprocessingProps, scope: ComposeScope) {
    for (const producer of this.producers) {
      if (producer.compositesBackground && producer.isActive(props, scope)) return true;
    }
    return false;
  }

  /** Whether an active producer of the last plan composites the background (`ComposeProducer.compositesBackground`) */
  get compositesBackground() {
    for (const { producer, active } of this.all) if (active && producer.compositesBackground) return true;
    return false;
  }

  setSize(width: number, height: number) {
    // called every frame
    if (width !== this.ctx.width || height !== this.ctx.height) this.drawnInput = 0;
    this.ctx.width = width;
    this.ctx.height = height;
    this.ctx.emissive.setSize(width, height);
    for (const { instance, dropped } of this.all) if (!dropped) instance?.setSize(width, height);
  }

  getByteCount() {
    let count = this.ctx.emissive.getByteCount();
    for (const { instance, dropped } of this.all) if (instance && !dropped) count += instance.getByteCount();
    return count;
  }

  dispose() {
    unlisten(this.ref);
    this.drawnInput = 0;
    this.drawnProps = undefined;
    this.drawnTargets.clear();
    // the dropped ones disposed already
    for (const entry of this.entries.values()) entry.instance?.dispose();
    this.entries.clear();
    this.all.length = 0;
    this.ctx.emissive.dispose();
  }
}
