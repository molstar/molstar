/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// A view with no GPU for tests (the plugin's and a host's, the viewer's): a canvas host whose canvas keeps its props and
// camera as Canvas3D would, and the engine's image pass as the export path drives it, its pixels a function of their
// position. The native GL tests draw for real.

import { BehaviorSubject, State, Subject } from '@molstar/core/reactive';
import { Sphere3D } from '@molstar/core/math/geometry';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Asset, type AssetManager } from '@molstar/core/util/assets';
import { InputObserver } from '@molstar/core/util/input/input-observer';
import { deepEqual } from '@molstar/core/util/object';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import {
  type Canvas3D,
  type Canvas3DContext,
  Canvas3DParams,
  type Canvas3DProps,
} from '@molstar/graphics/canvas3d/canvas3d';
import { type CanvasEffect, EffectList } from '@molstar/graphics/canvas3d/effects/effect-list';
import { ImageTiles } from '@molstar/graphics/canvas3d/passes/image-tiles';
import { PassKinds, PassRegistry, type PassSet } from '@molstar/graphics/canvas3d/passes/pass-set';
import type { ImagePixelsOptions } from '@molstar/graphics/canvas3d/passes/image';
import type { CanvasHost } from '@molstar/engine-headless/canvas-host';
import { applyProps } from './features/canvas/view-props.js';

/** What the stand-in canvas draws, as a real one is composed (`Canvas3DOptions.effects`, the context's passes). */
export interface StandInComposition {
  /**
   * The effects its canvas lists (`Canvas3D.effects`): a value of an effect not listed is kept aside and read back as
   * given, as Canvas3D's (`EffectList.apply`). None given: no list (an older canvas's shape).
   */
  readonly effects?: Iterable<CanvasEffect> | EffectList;
  /** The optional passes its context composes (`context.passes.set`). */
  readonly passes?: PassSet | PassRegistry;
  /**
   * A graphics context's backend and the programs it cannot run (by the program's shader code): what the device cannot
   * draw (`getUnsupportedReasons`); the effects it cannot draw read off once set, as Canvas3D turns them off.
   */
  readonly graphics?: {
    readonly backend: string;
    readonly unsupported?: (code: unknown) => boolean;
    /** Why illumination cannot be drawn here (the pass's own check), none: it can. */
    readonly illumination?: string;
  };
}

/**
 * A canvas host whose canvas keeps its props and camera as Canvas3D would, with no GPU: what the look and the camera
 * write to an attached view is read back from it (the native GL tests draw for real). A camera reset applies at once;
 * with `deferredReset`, as Canvas3D's does: requested (the canvas woken), resolved at the next tick's commit (`commited`
 * fires), then the camera's transition ticked at the frame's time (`isIdle` until it ends).
 */
export function standInCanvasHost(
  size: readonly [number, number] = [640, 480],
  options: { readonly deferredReset?: boolean } & StandInComposition = {},
) {
  const sizeState = new State<readonly [number, number]>(size);
  const subject = () => new Subject<never>();
  const resize = { pipe: () => ({ subscribe: () => ({ unsubscribe() {} }) }) };
  let props: Canvas3DProps = PD.getDefaultValues(Canvas3DParams);
  const home = () => ({ position: Vec3.create(0, 0, 100), target: Vec3.create(0, 0, 0), radius: 50 });
  const camera = new Camera({ ...Camera.createDefaultSnapshot(), ...home() });
  const contextProps: Record<string, unknown> = {};
  const moves: { durationMs?: number; easing?: unknown }[] = [];
  type Provider = (scene: unknown, camera: Camera) => Partial<Camera.Snapshot>;
  type Reset = { snapshot?: Partial<Camera.Snapshot> | Provider; durationMs?: number; easing?: unknown };
  // a snapshot provider resolved as Canvas3D's: given the scene (its visible sphere) and the camera when it resolves
  const snapshotOf = (o: Reset) =>
    typeof o.snapshot === 'function'
      ? o.snapshot(
          { boundingSphereVisible: (canvas3d as unknown as { boundingSphereVisible: Sphere3D }).boundingSphereVisible },
          camera,
        )
      : o.snapshot;
  const resetTo = (o: Reset, durationMs = 0) =>
    camera.setState({ ...camera.getSnapshot(), ...(snapshotOf(o) ?? home()) }, durationMs, {
      easing: o.easing as never,
    });
  // deferred, as Canvas3D's: the visible scene's focus under the request's snapshot; an empty scene, nothing
  const visible = Sphere3D.create(Vec3.create(0, 0, 0), 50);
  const resolveReset = (o: Reset) => {
    const sphere = (canvas3d as unknown as { boundingSphereVisible: Sphere3D }).boundingSphereVisible;
    if (sphere.radius <= 0) return;
    const focus = camera.getFocus(sphere.center, sphere.radius);
    camera.setState({ ...focus, ...snapshotOf(o) }, o.durationMs ?? 0, { easing: o.easing as never });
  };
  let pendingReset: Reset | undefined;
  // as Canvas3D's: the effects listed, the values of those not listed kept aside and read back, the unsupported off
  const effects =
    options.effects instanceof EffectList
      ? options.effects
      : options.effects
        ? new EffectList(options.effects)
        : undefined;
  const kept: Record<string, any> = {};
  const g = options.graphics;
  const graphics = g
    ? {
        capabilities: { backend: g.backend },
        isProgramSupported: (code: unknown) => !g.unsupported?.(code),
      }
    : undefined;
  // the illumination pass's own check of the device, as this graphics context answers it
  // a registry (the engine's, as a host is given it) read as the set it holds
  const given: PassSet | undefined =
    options.passes instanceof PassRegistry
      ? Object.fromEntries(PassKinds.map((k) => [k, (options.passes as PassRegistry).get(k)]).filter(([, p]) => p))
      : options.passes;
  const Illumination = given?.illumination;
  const passSet: PassSet | undefined =
    given && Illumination && g
      ? {
          ...given,
          illumination: Object.assign(class extends Illumination {}, { getUnsupportedReason: () => g.illumination }),
        }
      : given;
  // a registry given with no device to answer for is the context's own: a pass added to it later is drawn
  const registry =
    options.passes instanceof PassRegistry && !g ? options.passes : passSet ? new PassRegistry(passSet) : undefined;
  const limit = (next: Canvas3DProps) => {
    if (!effects) return next;
    const pp = { ...next.postprocessing } as Record<string, any>;
    effects.apply(pp, kept);
    for (const e of effects.all) {
      const v = pp[e.id];
      if (!v || v.name === 'off' || !graphics) continue;
      if (e.programs.some((c) => !graphics.isProgramSupported(c))) pp[e.id] = { name: 'off', params: {} };
    }
    return { ...next, postprocessing: pp as Canvas3DProps['postprocessing'] };
  };
  // as Canvas3D's: an image named by an address is read as soon as the props name another, by the host's manager
  const images: { url: string; read: Promise<boolean> }[] = [];
  let manager: AssetManager | undefined;
  const last: Record<string, string | undefined> = {};
  type Source = { readonly name: string; readonly params: unknown } | undefined;
  const readImages = () => {
    const { name, params } = props.postprocessing.background.variant;
    const isOne = name === 'image' || name === 'panorama';
    readFrom('background', isOne ? params.source : name === 'skybox' ? params.faces : undefined);
    const light = props.renderer.environment;
    readFrom('light', light.name === 'image' ? light.params.source : undefined);
  };
  const readFrom = (what: string, from: Source) => {
    const named = JSON.stringify(from);
    if (last[what] === named) return;
    last[what] = named;
    if (!from || !manager || (from.name !== 'url' && from.name !== 'urls')) return;
    for (const url of typeof from.params === 'string' ? [from.params] : Object.values(from.params as object)) {
      if (!url) continue;
      const read = manager.resolve(Asset.getUrlAsset(manager, url as string), 'binary').run();
      images.push({ url: url as string, read: read.then(() => true).catch(() => false) });
    }
  };
  const wake = new Subject<void>();
  const commited = new BehaviorSubject(0);
  let idle = true;
  const canvas3d = {
    interaction: { click: subject(), drag: subject(), hover: subject() },
    input: { resize, keyDown: subject(), keyUp: subject() },
    xr: { isPresenting: new BehaviorSubject(false), requestFailed: subject() },
    contextChanged: subject(),
    outOfMemory: subject(),
    representationFailed: subject(),
    wake,
    didDraw: new BehaviorSubject(0),
    // Canvas3D's: a test resizes the drawing buffer by `next`
    resized: new BehaviorSubject(0),
    commited,
    // a plain property: a test may give it the scene's own sphere
    boundingSphereVisible: visible,
    get isIdle() {
      return idle;
    },
    camera,
    ...(effects ? { effects } : {}),
    ...(graphics ? { graphics } : {}),
    get props() {
      return effects ? { ...props, postprocessing: { ...props.postprocessing, ...kept } } : props;
    },
    setProps(p: Partial<Canvas3DProps>) {
      const { environment } = props.renderer;
      props = limit(applyProps(props, p));
      // as the renderer, which keeps its object where it is given an equal one
      if (deepEqual(props.renderer.environment, environment))
        props = { ...props, renderer: { ...props.renderer, environment } };
      readImages();
      if (p.camera) camera.setState({ mode: props.camera.mode, fov: (props.camera.fov * Math.PI) / 180 });
    },
    requestCameraReset(o: Reset = {}) {
      moves.push({ durationMs: o.durationMs, easing: o.easing });
      if (!options.deferredReset) {
        resetTo(o);
        return;
      }
      pendingReset = { ...pendingReset, ...o };
      if (idle) {
        idle = false;
        wake.next();
      }
    },
    add: () => {},
    remove: () => {},
    update: () => {},
    // a reset waiting is resolved by the commit, a tick's or one asked for now
    commit() {
      if (!pendingReset) return;
      const o = pendingReset;
      pendingReset = undefined;
      resolveReset(o);
      commited.next(commited.value);
    },
    tick(t: number) {
      if (pendingReset) {
        const o = pendingReset;
        pendingReset = undefined;
        resolveReset(o);
      }
      commited.next(t);
      camera.transition.tick(t);
      idle = !pendingReset && !camera.transition.inTransition;
    },
    syncVisibility: () => {},
    // what the engine's marking and a MolViewSpec load's precompile call
    mark: () => {},
    precompile: () => {},
    requestDraw: () => {},
    cancelAnimationFrame: () => {},
    dispose: () => commited.complete(),
  } as unknown as Canvas3D;
  // the context's input: no element, its settings only (the click slop the bridge gives it)
  const input = InputObserver.create();
  const context = {
    input,
    // the context's loss and restore, as Canvas3DContext reports them: a test sends them
    contextLost: new Subject<number>(),
    contextRestored: new Subject<number>(),
    setProps: (p: Record<string, unknown>) => Object.assign(contextProps, p),
    ...(registry ? { passes: { set: registry } } : {}),
    dispose: () => {},
  } as unknown as Canvas3DContext;
  const host: CanvasHost = {
    kind: 'headless',
    size: sizeState.asReadonly,
    async create(o) {
      manager = o?.assets;
      return { canvas3d, context, dispose: () => {} };
    },
  };
  return {
    host,
    /** The canvas's size: a test resizes the view by setting it. */
    size: sizeState,
    canvas3d,
    context,
    get props() {
      return canvas3d.props;
    },
    contextProps,
    /** The addresses of a background and of an environment light the canvas read, and whether it was let. */
    images,
    moves,
    input,
    /** The visible scene's bounds a deferred reset frames (a radius of 0: an empty scene). */
    visible,
  };
}

/** A frame pixel's color: a function of its position, so a region or a stitched frame is checkable. */
export const pixelAt = (x: number, y: number) => [(x * 7) & 255, (y * 13) & 255, (x ^ y) & 255, 255] as const;

/**
 * The engine's image pass as the export path drives it, with no GPU: the tile grid is the engine's own
 * (`ImageTiles`), each tile reported before it "renders"; pixels by `pixelAt`, a disc of "content" in the middle.
 */
export function fakeImagePass(
  options: {
    maxRenderbufferSize?: number;
    hold?: Promise<void>;
    /** The HDR image's content (`getHdrImagePixels`), a multiple of its standard color; none: no half-float images. */
    hdr?: number;
  } = {},
) {
  const calls: { width: number; height: number; options?: ImagePixelsOptions; tiles: number }[] = [];
  const props: Record<string, unknown>[] = [];
  // the canvas's renderer's background, as the engine's pass draws with it (`withImagePass` gives it); else the props'
  const drawnOn: { background?: () => number } = {};
  const pass = {
    setProps: (p: Record<string, unknown>) => props.push(p),
    updateBackground: async () => {},
    async getPixels(_runtime: unknown, width: number, height: number, o?: ImagePixelsOptions) {
      if (options.hold) await options.hold;
      const region = o?.region ?? { x: 0, y: 0, width, height };
      const grid = ImageTiles.grid(width, height, o?.maxTargetSize ?? Number.POSITIVE_INFINITY, o?.overlap ?? 0);
      const tiles = grid.tiles.filter((t) => ImageTiles.intersect(t.inner, region));
      for (let i = 0; i < tiles.length; ++i) await o?.onTile?.(i, tiles.length);
      calls.push({ width, height, ...(o ? { options: o } : {}), tiles: tiles.length });
      const data = new Uint8Array(region.width * region.height * 4);
      const bg =
        drawnOn.background?.() ??
        (((props.at(-1)?.renderer as { backgroundColor?: number } | undefined)?.backgroundColor ?? 0) as number);
      const cx = width / 2;
      const cy = height / 2;
      const r = Math.min(width, height) / 4;
      for (let j = 0; j < region.height; ++j)
        for (let i = 0; i < region.width; ++i) {
          const x = region.x + i;
          const y = region.y + j;
          const inside = (x - cx) ** 2 + (y - cy) ** 2 < r * r;
          // the background the props give; the content its position's color
          const c = inside ? pixelAt(x, y) : [(bg >> 16) & 255, (bg >> 8) & 255, bg & 255, 255];
          data.set(c, (j * region.width + i) * 4);
        }
      return { data, width: region.width, height: region.height, grid };
    },
    async getHdrImagePixels(
      runtime: unknown,
      width: number,
      height: number,
      viewport?: { x: number; y: number; width: number; height: number },
      o?: Omit<ImagePixelsOptions, 'region'>,
    ) {
      if (options.hdr === undefined) return undefined;
      const { data, width: w, height: h } = await pass.getPixels(runtime, width, height, { ...o, region: viewport });
      hdrCalls.push({ width, height });
      // the standard image as floats, the content `hdr` times as bright (above white where `hdr` > 1)
      const array = new Float32Array(data.length);
      const cx = width / 2;
      const cy = height / 2;
      const r = Math.min(width, height) / 4;
      const x0 = viewport?.x ?? 0;
      const y0 = viewport?.y ?? 0;
      for (let j = 0; j < h; ++j)
        for (let i = 0; i < w; ++i) {
          const inside = (x0 + i - cx) ** 2 + (y0 + j - cy) ** 2 < r * r;
          const k = inside ? options.hdr : 1;
          const o4 = (j * w + i) * 4;
          for (let c = 0; c < 3; ++c) array[o4 + c] = (data[o4 + c] / 255) * k;
          array[o4 + 3] = data[o4 + 3] / 255;
        }
      return { array, width: w, height: h };
    },
  };
  const hdrCalls: { width: number; height: number }[] = [];
  return { pass, calls, props, drawnOn, hdrCalls };
}

/** The stand-in canvas given the fake image pass and the device's limits. */
export function withImagePass(
  standIn: ReturnType<typeof standInCanvasHost>,
  fake: ReturnType<typeof fakeImagePass>,
  maxTarget = 8192,
) {
  Object.assign(standIn.canvas3d, {
    getImagePass: () => fake.pass,
    graphics: {
      capabilities: {},
      isProgramSupported: () => false,
      resources: {
        ownsTexture: () => true,
        limits: { maxRenderbufferSize: maxTarget, maxTextureSize: maxTarget },
        pending: { track: () => {} },
      },
    },
  });
  fake.drawnOn.background = () => standIn.canvas3d.props.renderer.backgroundColor as number;
  return standIn;
}
