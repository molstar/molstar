/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { type Mat4, Vec4 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { KernelRequest } from '@molstar/graphics/gl/compute';
import type { GraphicsContext, RenderPassTarget } from '@molstar/graphics/gl/context';
import type { ComputeRenderable } from '@molstar/graphics/gl/renderable';
import { type ClearValues, RenderState } from '@molstar/graphics/gl/render-state';
import type { Scene } from '@molstar/graphics/gl/scene';
import type { ShaderCode } from '@molstar/graphics/gl/shader-code';
import type { Texture } from '@molstar/graphics/gl/texture';
import type { ICamera } from '../camera.js';
import type { Viewport } from '../camera/util.js';
import type { PassBuilder } from '../passes/pass-builder.js';
import type { PassTargets } from '../passes/pass-targets.js';
import type { FrameProductKey, FrameProducts } from '../passes/products.js';
import type { ReachView } from './reach.js';

/**
 * Where in the output chain an effect runs, its group, in this order (as the standard chains: camera optics, colour,
 * the lens and film look, antialiasing, sharpening and grain): on the composed image `optics` (DOF, motion blur),
 * `color` (exposure, tone, grading), `look` (chromatic aberration, vignette, distortion), then the helpers' overlay
 * (not blurred by them), `antialias` (FXAA or SMAA: one), `final` (CAS, grain, dither)
 */
export type EffectStage = 'optics' | 'color' | 'look' | 'antialias' | 'final';
export const EffectStages: readonly EffectStage[] = ['optics', 'color', 'look', 'antialias', 'final'];

/**
 * What an effect is, for the order within its group (`ScreenEffect.classes`, `after`, `before`): not unique, an open
 * vocabulary, the standard classes named here so that effects of different authors refer to the same ones
 */
export type EffectClass =
  | 'focus' // depth of field
  | 'motion' // motion blur
  | 'glow' // bloom, glare
  | 'tone' // exposure, tone mapping
  | 'grade' // colour grading
  | 'fringe' // chromatic aberration
  | 'distortion' // lens distortion
  | 'vignette'
  | 'grain' // film grain, noise
  | 'antialias'
  | 'sharpen'
  | (string & {});

/** The groups on the composed image, before the helpers' overlay and antialiasing */
export const ImageStages: readonly EffectStage[] = ['optics', 'color', 'look'];

/** Whether `stage` is on the composed image (`ImageStages`) */
export function isImageStage(stage: EffectStage) {
  return stage === 'optics' || stage === 'color' || stage === 'look';
}

/**
 * Whether the helpers are drawn over `effect`'s result (`ScreenEffect.belowHelpers`, the image stages); not an
 * underlay's: the helpers are drawn with the scene, the underlay beneath both
 */
export function underHelpers(effect: ScreenEffect) {
  return !effect.underlay && (isImageStage(effect.stage) || !!effect.belowHelpers);
}

/**
 * When an effect runs under accumulation (`ScreenEffect.phase`): `sample` per accumulation sample (multi-sampling's
 * samples, illumination's iterations; under both, a sample's image of its iterations), `output` once on the accumulated
 * image
 */
export type EffectPhase = 'sample' | 'output';

/**
 * Whether an effect of `effects` draws with `props` (the post-processing props: `enabled`, each effect's value by its
 * id) and reads the product `key` (`ScreenEffect.reads`): what decides whether a frame draws it (the transparent depth)
 */
export function readsProduct(
  effects: readonly ScreenEffect[],
  key: FrameProductKey,
  props: { readonly enabled: boolean },
  scene: Scene,
) {
  if (!props.enabled) return false;
  for (const effect of effects) {
    if (!effect.reads.includes(key)) continue;
    const value = (props as unknown as Record<string, unknown>)[effect.id];
    if (value !== undefined && effect.isEnabled(value, scene)) return true;
  }
  return false;
}

/** Where an effect is on a context, for the settings (`ScreenEffect.status`) */
export interface EffectStatus {
  readonly state: 'pending' | 'error';
  /** what it waits for or why it fails, a sentence */
  readonly message: string;
  /** the errors of the user's code (a shader's), `line` and `column` 1-based in it where known */
  readonly errors?: readonly { readonly message: string; readonly line?: number; readonly column?: number }[];
}

/**
 * A full-screen effect of the output chain (`EffectChain`): a descriptor, its instances made per chain (`create`).
 * `id` is its key in `Canvas3DProps.postprocessing`, `param` the definition of its value there (`V`)
 */
export interface ScreenEffect<V = any> {
  readonly id: string;
  readonly param: PD.Base<V>;
  readonly stage: EffectStage;
  /** within the stage, what the class constraints (`after`, `before`) leave open; ties broken by id */
  readonly order: number;
  /** what it is (`EffectClass`), for the constraints of the other effects of its stage */
  readonly classes?: readonly EffectClass[];
  /** runs after the effects of these classes in its stage, where listed (a class no effect has constrains nothing) */
  readonly after?: readonly EffectClass[];
  /** runs before the effects of these classes in its stage, where listed */
  readonly before?: readonly EffectClass[];
  /**
   * per accumulation sample or once on the accumulated image (`EffectPhase`); default `sample`. An effect on the
   * composed image (`ImageStages`) runs per sample where the helpers' overlay is drawn (after it, and antialiased as
   * the scene only per sample)
   */
  readonly phase?: EffectPhase;
  /**
   * the helpers (the overlay's gizmos, the corner axes, the scale line) drawn over its result, not under it: as the
   * effects on the composed image (`ImageStages`), for an effect of a later stage that should not change them
   * (pixelation). The helpers are drawn after the last such effect that draws (`underHelpers`), and where they are, every
   * effect up to it runs per sample
   */
  readonly belowHelpers?: boolean;
  /**
   * it draws beneath the scene (a background): while it draws, the scene is composed with a transparent background
   * (premultiplied, `DrawPass.isSceneTransparent`), which it composites over what it draws. The underlays run first of
   * the chain whatever their stage (`orderEffects`), so that every other effect sees the scene over them; the
   * background of the post-processing props (`BackgroundParams`) is the scene's, drawn over them. The image the canvas
   * shows is then theirs (`Canvas3DProps.transparentBackground` asks for an image without it: not where one draws)
   */
  readonly underlay?: boolean;
  /**
   * the products it reads besides its input (`EffectIO.products`); a product drawn only where read (the transparent
   * depth) is drawn for it (`readsProduct`)
   */
  readonly reads: readonly FrameProductKey[];
  /**
   * whether it reads the pointer with `props` (`EffectView.pointer`): a move of the pointer then draws the view again
   * while it draws (its output-phase effects only where all effects reading it are output-phase, `readsPointer`)
   */
  readsPointer?(props: V): boolean;
  /**
   * where it is on `graphics` with `props`, for the settings: what keeps it from drawing for now (`pending`: a load, a
   * compile) or why it can't (`error`, with the lines of the user's code where it has one); undefined where it draws,
   * is off or has nothing to tell. Asked after a frame: it may change without the props (a compile settles)
   */
  status?(graphics: GraphicsContext, props: V): EffectStatus | undefined;
  /**
   * the luminance (0–1) of what it draws with `props`, where known: an underlay's, for what follows the background's
   * look (a UI's chrome over the canvas)
   */
  luminance?(props: V): number | undefined;
  /** its programs: unsupported where the backend lacks one */
  readonly programs: readonly ShaderCode[];
  /** the programs it draws `props` with, where not all of `programs` (FXAA's or SMAA's) */
  programsFor?(props: V): readonly ShaderCode[];
  /** whether it draws with `props`, its value in the post-processing props */
  isEnabled(props: V, scene: Scene): boolean;
  /**
   * how far it reads past a pixel with `props` (on), in frame pixels: what a tile of an image renders past its own part
   * for it (`chainReach`); none where it reads only its own pixel, infinite where it reads the whole frame
   */
  reach?(props: V, view: ReachView): number;
  create(ctx: EffectContext): EffectInstance<V>;
}

export interface EffectContext {
  readonly graphics: GraphicsContext;
  /** for targets of its own (lazy storage, released when unused) */
  readonly targets: PassTargets;
  readonly width: number;
  readonly height: number;
  /** a texture of the chain's size for programs to bind until planned (`EffectIO.input` replaces it) */
  readonly input: Texture;
}

export interface EffectInstance<V = any> {
  /** whether it can draw with `props` here (e.g. SMAA without its lookup images); else the chain skips it */
  isSupported?(props: V): boolean;
  /** draws `io.input` into `io.output` */
  plan(b: EffectBuilder, io: EffectIO, props: V): void;
  setSize(width: number, height: number): void;
  getByteCount(): number;
  dispose(): void;
}

/**
 * The scene's lights (`RendererProps.light`, `ambientColor`): `count` key lights, their directions in view space as
 * the renderer's (the way the light travels: from the spherical angles of `RendererProps.light`) and colours
 * (intensity included) as flat xyz triples, and the ambient colour; colours in display values (sRGB, as set), whatever
 * the colour space the renderer shades in (`getDisplayLight`)
 */
export interface EffectLight {
  readonly count: number;
  readonly direction: ArrayLike<number>;
  readonly color: ArrayLike<number>;
  readonly ambient: ArrayLike<number>;
}

export interface EffectIO {
  readonly input: Texture;
  readonly output: RenderPassTarget;
  /** what the frame drew (`FrameProducts`): what the effect declared it reads */
  readonly products: FrameProducts;
  readonly viewport: Viewport;
  /** the sample's or eye's camera, jittered under multi-sampling */
  readonly camera: ICamera;
  readonly scene: Scene;
  /** the view's frames (a `Canvas3D`'s); undefined where the image has no view (an image pass's) */
  readonly view?: EffectView;
  /** the scene's lights (`EffectLight`), for effects shading what they draw as the scene; undefined where not known */
  readonly light?: EffectLight;
  /**
   * the time of an image without a view, in ms (`ImagePass.time`: set by its user for a frame of an animation, e.g. a
   * video's, from its start); undefined where none was set or the image has a view (`view.time` then)
   */
  readonly time?: number;
  /**
   * whether `input` is linear light (`RendererProps.colorSpace` linear): the effects before the output
   * step and the step itself; display (sRGB) values after it and where undefined
   */
  readonly linear?: boolean;
  /**
   * whether the image is shown in the extended range (`DisplayRange`: a canvas's on an HDR screen): the
   * output step keeps the light above 1 (no curve, no clamp), the effects after it see values above 1
   */
  readonly extended?: boolean;
}

/** What an effect reads of the frames of its view (`EffectIO.view`), for effects over time (motion blur) */
export interface EffectView {
  /** the frame's time, in ms of the view's clock (`Canvas3D.tick`) */
  readonly time: number;
  /**
   * The frame's view-projection, unjittered: the camera's as the frame began. `EffectIO.camera` may be a sample's,
   * jittered (multi-sampling): compare this one with `previous`'s to tell a move of the camera
   */
  readonly viewProjection: Mat4;
  /**
   * The last frame drawn of the view: its view-projection, unjittered, and its time. Undefined before the first, and
   * in stereo and XR (the eyes have none of their own)
   */
  readonly previous: { readonly viewProjection: Mat4; readonly time: number } | undefined;
  /** the pointer over the view's canvas (`ScreenEffect.readsPointer`) */
  readonly pointer: EffectPointer;
  /**
   * Asks for another frame of the view after this one, though nothing else changed: an image that settles over frames
   * (motion blur once the camera stops)
   */
  requestFrame(): void;
  /**
   * Asks for a frame of the output-phase effects only (`ScreenEffect.phase` `'output'`), the scene not drawn again: an
   * effect changing on its own (a live background). Over the kept image where the view keeps one (multi-sampling's or
   * illumination's average: their accumulation goes on, not restarted), else a whole frame. Wakes an idle canvas: may be
   * called outside a frame (a timer)
   */
  requestOutputFrame(): void;
}

/**
 * The pointer over a canvas (`EffectView.pointer`), in device pixels of its drawing buffer from the top-left, as the
 * views' rectangles (`ICamera.viewport`): an effect relates it to its view's rectangle (`EffectIO.viewport`)
 */
export interface EffectPointer {
  /** whether it is over the canvas; where not, the position is where it left */
  readonly inside: boolean;
  readonly x: number;
  readonly y: number;
  /** the buttons held (`ButtonsType` flags), 0 where none */
  readonly buttons: number;
  /** where the last press began (the buttons from none to some), as `x` and `y`; the position where none yet */
  readonly pressX: number;
  readonly pressY: number;
}

/** A pointer state to update in place (`updatePointer`) */
export type MutableEffectPointer = { -readonly [K in keyof EffectPointer]: EffectPointer[K] };

export function createEffectPointer(): MutableEffectPointer {
  return { inside: false, x: 0, y: 0, buttons: 0, pressX: 0, pressY: 0 };
}

/**
 * Sets `pointer` to a move of the pointer at `x`, `y` (CSS pixels from the canvas's top-left, as `InputObserver`'s)
 * with `buttons` held, `pixelRatio` the device pixels per CSS pixel of the drawing buffer; returns whether it changed.
 * Moves outside the canvas after the one that left are not its (`InputObserver` reports the window's): it keeps where
 * it left
 */
export function updatePointer(
  pointer: MutableEffectPointer,
  x: number,
  y: number,
  buttons: number,
  inside: boolean,
  pixelRatio: number,
) {
  if (!inside && !pointer.inside) return false;
  const px = x * pixelRatio;
  const py = y * pixelRatio;
  const pressed = pointer.buttons === 0 && buttons !== 0;
  if (px === pointer.x && py === pointer.y && buttons === pointer.buttons && inside === pointer.inside) return false;
  pointer.x = px;
  pointer.y = py;
  pointer.inside = inside;
  if (pressed) {
    pointer.pressX = px;
    pointer.pressY = py;
  }
  pointer.buttons = buttons;
  return true;
}

/**
 * The buttons of `pointer` released (a mouse button up, a touch's end: `InputObserver.interactionEnd`, which has no
 * position and comes without a move); returns whether it changed
 */
export function releasePointer(pointer: MutableEffectPointer) {
  if (pointer.buttons === 0) return false;
  pointer.buttons = 0;
  return true;
}

/**
 * The frame a move of the pointer asks for with `props`: none where no effect of `effects` (in the chain's order)
 * reading it (`ScreenEffect.readsPointer`) draws, `'output'` where only output-phase ones do
 * (`EffectView.requestOutputFrame`), else `'frame'`. `overlay`: whether the helpers' overlay is drawn, the effects up to
 * the last under it then per sample whatever they declare (`EffectChain`)
 */
export function readsPointer(
  effects: readonly ScreenEffect[],
  props: { readonly enabled: boolean },
  scene: Scene,
  overlay = false,
): false | 'output' | 'frame' {
  if (!props.enabled) return false;
  const values = props as unknown as Record<string, unknown>;
  const isOn = (effect: ScreenEffect) => {
    const value = values[effect.id];
    return value !== undefined && effect.isEnabled(value, scene);
  };
  let cut = -1;
  if (overlay) for (let i = 0; i < effects.length; ++i) if (underHelpers(effects[i]) && isOn(effects[i])) cut = i;
  let reads: false | 'output' | 'frame' = false;
  for (let i = 0; i < effects.length; ++i) {
    const effect = effects[i];
    if (!effect.readsPointer || !isOn(effect) || !effect.readsPointer(values[effect.id])) continue;
    const perSample = i <= cut && !effect.underlay;
    if (perSample || effect.phase !== 'output') return 'frame';
    reads = 'output';
  }
  return reads;
}

/** The effects' face of the pass builder (`PassBuilder`) */
export interface EffectBuilder {
  /** true when drawing, false when preparing */
  readonly drawing: boolean;
  readonly graphics: GraphicsContext;
  /** starts a render pass on `target` */
  begin(target: RenderPassTarget, label: string): void;
  /** a full-screen renderable drawn with `state` */
  quad(renderable: ComputeRenderable<any>, state: RenderState): void;
  /**
   * A render pass on `target` drawing `renderable` over `viewport` (viewport and scissor set, cleared to `clear` where
   * given), with `state` (default `RenderState.Default`)
   */
  fullscreen(
    renderable: ComputeRenderable<any>,
    target: RenderPassTarget,
    viewport: Viewport,
    options: { label: string; clear?: ClearValues; state?: RenderState },
  ): void;
  /** compute work outside render passes (`PassBuilder.compute`): `run` dispatches kernels of `kernels` when drawing */
  compute(kernels: readonly KernelRequest[], run: () => void): void;
}

/**
 * Sets `cell` (a `uBounds` uniform, `windowRect: 'bounds'`) to `viewport` in uv of a texture of `width` × `height`: the
 * rectangle a full-screen pass reads its input within, so that views sharing a target (stereo's eyes) do not bleed
 */
export function updateBounds(cell: ValueCell<Vec4>, viewport: Viewport, width: number, height: number) {
  const { x, y } = viewport;
  Vec4.set(cell.ref.value, x / width, y / height, (x + viewport.width) / width, (y + viewport.height) / height);
  ValueCell.update(cell, cell.ref.value);
}

/** An effect builder over `PassBuilder`s, set per plan (`use`): one object, no allocation per frame */
export class PassEffectBuilder implements EffectBuilder {
  private b!: PassBuilder;
  constructor(readonly graphics: GraphicsContext) {}

  use(b: PassBuilder) {
    this.b = b;
    return this;
  }

  get drawing() {
    return this.b.drawing;
  }

  begin(target: RenderPassTarget, label: string) {
    this.b.begin(target, { label });
  }

  quad(renderable: ComputeRenderable<any>, state: RenderState) {
    this.b.quad(renderable, state);
  }

  compute(kernels: readonly KernelRequest[], run: () => void) {
    this.b.compute(kernels, run);
  }

  fullscreen(
    renderable: ComputeRenderable<any>,
    target: RenderPassTarget,
    viewport: Viewport,
    options: { label: string; clear?: ClearValues; state?: RenderState },
  ) {
    const { b, graphics } = this;
    const state = options.state ?? RenderState.Default;
    b.begin(target, { label: options.label });
    if (b.drawing) {
      const { x, y, width, height } = viewport;
      graphics.setRenderState(state);
      graphics.setViewport(x, y, width, height);
      graphics.setScissor(x, y, width, height);
    }
    const { clear } = options;
    if (clear) b.clear(clear, () => graphics.clear(clear));
    b.quad(renderable, state);
  }
}
