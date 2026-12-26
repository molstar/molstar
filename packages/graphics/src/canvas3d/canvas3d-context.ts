/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 * @author Herman Bergwerf <post@hbergwerf.nl>
 * @author Adam Midlik <midlik@gmail.com>
 * @author Tadej Satler <tadej.satler@gmail.com>
 */

// What a canvas draws with, shared by the Canvas3D objects made on it: the graphics context, its canvas, input and
// passes; its loss and its restore, and the change of its backend.

import { BehaviorSubject, Subject } from 'rxjs';
import {
  createGraphicsContext,
  type GraphicsBackendDescriptor,
  type GraphicsContextAttribs,
} from '@molstar/graphics/gl/backend';
import type { DisplayRange, GraphicsContext, GraphicsDestroyOptions } from '@molstar/graphics/gl/context';
import type { AssetManager } from '@molstar/core/util/assets';
import { isMobileBrowser } from '@molstar/core/util/browser';
import { isDebugMode } from '@molstar/core/util/debug';
import { InputObserver } from '@molstar/core/util/input/input-observer';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';

import { type DisplayRangeSetting, isHdrScreen, DisplayRangeOptions } from './canvas3d-params.js';
import { Passes } from './passes/passes.js';
import { PassRegistry, type PassSet } from './passes/pass-set.js';

export { Canvas3DContext };

/** Can be used to create multiple Canvas3D objects */
interface Canvas3DContext {
  /** replaced by `setBackend` */
  readonly canvas?: HTMLCanvasElement;
  /** replaced by `setBackend` */
  readonly graphics: GraphicsContext;
  readonly input: InputObserver;
  /** replaced by `setBackend` */
  readonly passes: Passes;
  readonly attribs: Readonly<Canvas3DContext.Attribs>;
  readonly props: Readonly<Canvas3DContext.Props>;
  /**
   * A Canvas3D of this context, until the returned function: with several the canvas keeps its image between frames;
   * the others `requestDraw` when one is added, what they drew before is not kept
   */
  addInstance?: (requestDraw: () => void) => () => void;
  readonly contextLost?: Subject<now.Timestamp>;
  readonly contextRestored?: Subject<now.Timestamp>;
  /**
   * After `setBackend` replaced `graphics`, `canvas` and `passes`, while the previous context is still alive (it is
   * destroyed once the observers returned): consumers release what they created with it and create it again
   */
  readonly contextChanged?: Subject<Canvas3DContext.ContextChange>;
  readonly assetManager: AssetManager;
  readonly changed?: BehaviorSubject<undefined>;
  readonly pixelScale: number;
  /**
   * The drawing buffer's range in effect (`Props.displayRange` where the backend, browser and canvas support it,
   * `GraphicsContext.setDisplayRange`): `standard` where they don't
   */
  readonly displayRange?: DisplayRange;
  /** Whether the screen shows HDR now (`isHdrScreen`): with `displayRange`, why the range in effect is what it is */
  readonly hdrScreen?: boolean;

  syncPixelScale(): void;
  setProps: (props?: Partial<Canvas3DContext.Props>) => void;
  /**
   * Replaces the graphics context with that of the first of `backends` that can be created, on a new canvas element
   * taking the place of the current one (a canvas keeps the context type it gave out first), see `contextChanged`.
   * Resolves to false, keeping the current context, if none can be created, while presenting XR, without a canvas in
   * a document or while another change is in progress. While released (`release`), the backends are kept for `restore`,
   * which creates the context from them (resolves to true then, the canvas stays released).
   */
  setBackend?: (backends: readonly GraphicsBackendDescriptor[]) => Promise<boolean>;
  /**
   * Releases the graphics context on purpose, freeing its GPU resources (`GraphicsContext.release`, e.g. a canvas out of
   * view): reported as a loss (`contextLost`), but not restored until `restore`. False where it can't (see
   * `GraphicsContext.release`), while presenting XR or changing the backend.
   */
  release?: () => boolean;
  /**
   * Restores a released context (`release`) as after a loss, once the loss was reported (`contextLost`): resolves to
   * whether it was restored (`contextRestored`) within `ReleasedRestoreTimeoutMs`; not restored, it stays released
   */
  restore?: () => Promise<boolean>;
  /** Released (`release`) and not restored yet */
  readonly isReleased?: boolean;
  dispose: (options?: GraphicsDestroyOptions) => void;
}

namespace Canvas3DContext {
  export const DefaultAttribs = {
    powerPreference: 'high-performance' as WebGLContextAttributes['powerPreference'],
    failIfMajorPerformanceCaveat: false,
    /** true by default to avoid issues with Safari (Jan 2021) */
    antialias: true,
    /** true to support multiple Canvas3D objects with a single context */
    preserveDrawingBuffer: true,
    /**
     * Falls back to the next of the backends the context was created from when the context is lost for good (not
     * restored within `ContextRestoreTimeoutMs` while the page is visible, a restore that failed, or more than
     * `MaxContextLosses` losses within `ContextLossWindowMs`); each backend at most once, never back up the list
     */
    contextFallback: true,
    /**
     * The optional passes the context draws with (WBOIT, DPOIT, the volume pass, the clip ghost, illumination,
     * multi-sampling): a registry given is the context's (e.g. a plugin's, passes added or removed later drawn from
     * then on), a set is copied into a registry of its own; none where undefined (every one: `DefaultPasses`)
     */
    passes: undefined as PassRegistry | PassSet | undefined,

    handleResize: () => {},
  };
  export type Attribs = typeof DefaultAttribs;

  function passRegistryOf(passes: PassRegistry | PassSet | undefined) {
    return passes instanceof PassRegistry ? passes : new PassRegistry(passes);
  }

  export const Params = {
    resolutionMode: PD.Select('auto', PD.arrayToOptions(['auto', 'scaled', 'native'] as const)),
    pixelScale: PD.Numeric(1, { min: 0.1, max: 2, step: 0.05 }),
    pickScale: PD.Numeric(0.25, { min: 0.1, max: 1, step: 0.05 }),
    transparency: PD.Select('wboit', [
      ['blended', 'Blended'],
      ['wboit', 'Weighted, Blended'],
      ['dpoit', 'Depth Peeling'],
    ] as const),
    /**
     * The range the canvas shows (`DisplayRangeSetting`: the display transform), switched at runtime: the
     * drawing buffer's, shared by the context's canvases; `Canvas3DContext.displayRange` tells the range in effect.
     * Images and videos stay standard
     */
    displayRange: PD.Select<DisplayRangeSetting>('standard', DisplayRangeOptions, {
      label: 'Display range',
      description:
        'Automatic: on an HDR screen the light above white (emitters, bloom, the glow light) shown brighter than white, where the browser supports it (WebGPU); standard elsewhere. Extended: forced (on a standard screen worse than standard)',
    }),
  };
  export const DefaultProps = PD.getDefaultValues(Params);
  export type Props = PD.Values<typeof Params>;

  export interface ContextChange {
    readonly previous: GraphicsContext;
    /**
     * `switch`: `setBackend`; `fallback`: the previous context was lost for good (see `Attribs.contextFallback`);
     * `restore`: the previous context was lost and is replaced by a new one on the same canvas (`GraphicsContext.recreate`)
     */
    readonly reason: 'switch' | 'fallback' | 'restore';
  }

  /** time a lost context has to be restored while the page is visible, before falling back */
  export const ContextRestoreTimeoutMs = 3000;
  /**
   * time a released context has to be restored by `restore` while the page is visible: no fallback waits for it, and a
   * new device may take a while (a busy GPU process took over 6 s)
   */
  export const ReleasedRestoreTimeoutMs = 30_000;
  /** losses within `ContextLossWindowMs` beyond which the context counts as lost for good, even if restored */
  export const MaxContextLosses = 3;
  export const ContextLossWindowMs = 60_000;

  /** Calls `onTimeout` after `ms` of visible page (paused while hidden: browsers delay restores of background tabs) */
  function visibleTimeout(ms: number, onTimeout: () => void) {
    let timer: ReturnType<typeof setTimeout> | undefined;
    let remaining = ms;
    let started = 0;
    const hasDocument = typeof document !== 'undefined';
    const run = () => {
      if (timer !== undefined || (hasDocument && document.hidden)) return;
      started = Date.now();
      timer = setTimeout(() => {
        cancel();
        onTimeout();
      }, remaining);
    };
    const pause = () => {
      if (timer === undefined) return;
      clearTimeout(timer);
      timer = undefined;
      remaining = Math.max(0, remaining - (Date.now() - started));
    };
    const onVisibility = () => (document.hidden ? pause() : run());
    const cancel = () => {
      pause();
      if (hasDocument) document.removeEventListener('visibilitychange', onVisibility);
    };
    if (hasDocument) document.addEventListener('visibilitychange', onVisibility);
    run();
    return { cancel };
  }

  /**
   * The range in effect for `requested` on `graphics` (`GraphicsContext.setDisplayRange`; standard where it has none),
   * set on the passes: the canvas's draw pass then keeps the light above 1 to the drawing buffer. `auto`: extended where
   * the screen shows HDR (`isHdrScreen`; none without a canvas: standard)
   */
  function applyDisplayRange(
    graphics: GraphicsContext,
    passes: Passes,
    requested: DisplayRangeSetting,
    screen = true,
  ): DisplayRange {
    const asked: DisplayRange = requested === 'auto' ? (screen && isHdrScreen() ? 'extended' : 'standard') : requested;
    const range = graphics.setDisplayRange?.(asked) ?? 'standard';
    passes.draw.setExtended(range === 'extended');
    return range;
  }

  /** The pixel scale of the drawing buffer for `p`, see `resolutionMode` */
  export function getPixelScale(p: Props) {
    const scaled = p.pixelScale / (typeof window !== 'undefined' ? window?.devicePixelRatio || 1 : 1);
    if (p.resolutionMode === 'auto') {
      return isMobileBrowser() ? scaled : p.pixelScale;
    }
    return p.resolutionMode === 'native' ? p.pixelScale : scaled;
  }

  function getContextAttribs(a: Attribs, p: Props): GraphicsContextAttribs {
    return {
      powerPreference: a.powerPreference ?? 'default',
      failIfMajorPerformanceCaveat: a.failIfMajorPerformanceCaveat,
      antialias: a.antialias,
      preserveDrawingBuffer: a.preserveDrawingBuffer,
      pixelScale: getPixelScale(p),
    };
  }

  /** A canvas element to take the place of `canvas`, with its attributes (id, class, style) and size */
  function cloneCanvas(canvas: HTMLCanvasElement) {
    const next = canvas.ownerDocument.createElement('canvas');
    for (const { name, value } of Array.from(canvas.attributes)) next.setAttribute(name, value);
    next.width = canvas.width;
    next.height = canvas.height;
    return next;
  }

  /**
   * Creates the graphics context with the first available of `backends`, e.g.
   * `[WebGPUBackend, WebGL2Backend, WebGLBackend]`, see `createGraphicsContext`
   */
  export async function create(
    canvas: HTMLCanvasElement,
    assetManager: AssetManager,
    backends: readonly GraphicsBackendDescriptor[],
    attribs: Partial<Attribs> = {},
    props: Partial<Props> = {},
  ): Promise<Canvas3DContext> {
    const a = { ...DefaultAttribs, ...attribs };
    const p = { ...DefaultProps, ...props };
    const created = await createGraphicsContext(canvas, backends, getContextAttribs(a, p));
    if (!created) {
      throw new Error(`Could not create a graphics context with any of: ${backends.map((b) => b.id).join(', ')}`);
    }
    return fromGraphics(canvas, created.context, assetManager, a, p, backends);
  }

  /**
   * The context for `graphics`, a context created on `canvas` (e.g. by a backend descriptor, see `create`, or the WebGL
   * convenience `createWebGLCanvas3DContext` of `@molstar/graphics/canvas3d/webgl`); `backends`, the list it was
   * created from, for falling back when it is lost for good (see `Attribs.contextFallback`)
   */
  export function fromGraphics(
    _canvas: HTMLCanvasElement,
    _graphics: GraphicsContext,
    assetManager: AssetManager,
    attribs: Partial<Attribs> = {},
    props: Partial<Props> = {},
    backends: readonly GraphicsBackendDescriptor[] = [],
  ): Canvas3DContext {
    const a = { ...DefaultAttribs, ...attribs };
    const p = { ...DefaultProps, ...props };
    let canvas = _canvas;
    let graphics = _graphics;
    const syncPixelScale = () => {
      const pixelScale = getPixelScale(p);
      input.setPixelScale(pixelScale);
      graphics.setPixelScale(pixelScale);
    };

    const pixelScale = getPixelScale(p);
    const input = InputObserver.fromElement(canvas, { pixelScale, preventGestures: true });
    const passSet = passRegistryOf(a.passes);
    const createPasses = () =>
      new Passes(graphics, assetManager, passSet, { pickScale: p.pickScale, transparency: p.transparency });
    let passes = createPasses();
    let displayRange = applyDisplayRange(graphics, passes, p.displayRange);
    // `auto`: the range follows the screen (the window moved to another, HDR switched on or off)
    const hdrQuery = typeof matchMedia !== 'undefined' ? matchMedia('(dynamic-range: high)') : undefined;
    const onScreenChange = () => {
      if (p.displayRange !== 'auto') return;
      displayRange = applyDisplayRange(graphics, passes, p.displayRange);
      changed.next(undefined);
    };
    hdrQuery?.addEventListener?.('change', onScreenChange);

    // debugging: hold down shift+ctrl+alt and press any mouse button to lose the context, which is then restored
    const simulateContextLoss = (e: MouseEvent) => {
      if (!e.shiftKey || !e.ctrlKey || !e.altKey) return;
      if (graphics.simulateContextLoss()) console.log('lose context');
    };
    if (isDebugMode) canvas.addEventListener('mousedown', simulateContextLoss, false);

    // the losses the context reports (on WebGL from the events of the canvas); a lost context is replaced by a new one
    // on the same canvas once that can be created, and everything is built again on it as after a backend switch
    // (`contextChanged` with `restore`)
    const contextLost = new Subject<now.Timestamp>();
    const contextRestored = new Subject<now.Timestamp>();
    // fallback: the backend in use, those lost for good or that couldn't be created (never tried again), the times
    // of recent losses
    let current = backends.find((b) => b.id === _graphics.capabilities.backend);
    const failed = new Set<GraphicsBackendDescriptor>();
    let losses: number[] = [];
    let pendingRestore: { cancel: () => void } | undefined;
    /** lost on purpose (`release`): restored by `restore`, not on the loss */
    let released = false;
    /** backends set while released (`setBackend`), for `restore` */
    let backendsOnRestore: readonly GraphicsBackendDescriptor[] | undefined;

    const fallback = (why: string) => {
      if (!a.contextFallback || changing) return;
      if (current) failed.add(current);
      // only further down the list, each backend once: no loop back to a lost one
      const start = current ? backends.indexOf(current) + 1 : 0;
      const candidates = backends.slice(start).filter((b) => !failed.has(b));
      if (candidates.length === 0) {
        console.error(`Graphics context ${why}, no backend left to fall back to`);
        return;
      }
      console.warn(`Graphics context ${why}, falling back to ${candidates.map((b) => b.id).join(', ')}`);
      changeBackend(candidates, 'fallback').then((ok) => {
        if (!ok) console.error(`Graphics context ${why}, falling back failed`);
      });
    };

    const onContextLost = (t: now.Timestamp) => {
      if (isDebugMode) console.log(released ? 'context released' : 'context lost');
      contextLost.next(t);
      pendingRestore?.cancel();
      if (released) return;
      const time = Date.now();
      losses = losses.filter((l) => time - l < ContextLossWindowMs);
      losses.push(time);
      if (losses.length > MaxContextLosses) {
        fallback(`lost ${losses.length} times within ${ContextLossWindowMs / 1000} s`);
        return;
      }
      recreateLost();
    };

    /**
     * Replaces the lost context with a new one on the same canvas, falling back when that fails or takes too long; a
     * released context (`restore`) stays released instead, to be restored later
     */
    const recreateLost = (wasReleased = false): Promise<boolean> => {
      let settled = false;
      let done!: (restored: boolean) => void;
      const result = new Promise<boolean>((resolve) => {
        done = resolve;
      });
      const failed = (why: string) => {
        if (wasReleased) released = true;
        else fallback(why);
        done(false);
      };
      const timeoutMs = wasReleased ? ReleasedRestoreTimeoutMs : ContextRestoreTimeoutMs;
      const timeout = visibleTimeout(timeoutMs, () => {
        if (settled) return;
        settled = true;
        failed(`not restored within ${timeoutMs / 1000} s`);
      });
      pendingRestore = {
        cancel: () => {
          // also by `replaceContext` once restored (settled then)
          if (!settled) done(false);
          settled = true;
          timeout.cancel();
        },
      };
      const lost = graphics;
      graphics.recreate().then(
        (next) => {
          if (settled || lost !== graphics || !next) {
            next?.destroy({ doNotForceWebGLContextLoss: true });
            if (!settled && lost === graphics) {
              settled = true;
              timeout.cancel();
              failed('not restored');
            }
            done(false);
            return;
          }
          settled = true;
          timeout.cancel();
          const restored = replaceContext({ canvas, graphics: next, backend: current }, 'restore');
          if (isDebugMode) console.log(restored ? 'context restored' : 'context not restored');
          if (restored) contextRestored.next(now());
          else failed('not restored');
          done(restored);
        },
        (e) => {
          // a context that can't be made again: not restored (no unhandled rejection)
          console.error('Graphics context not restored', e);
          if (!settled && lost === graphics) {
            settled = true;
            timeout.cancel();
            failed('not restored');
          }
          done(false);
        },
      );
      return result;
    };

    const subscribeContext = () => [graphics.contextLost.subscribe(onContextLost)];
    let contextSubs = subscribeContext();

    const changed = new BehaviorSubject<undefined>(undefined);
    const contextChanged = new Subject<ContextChange>();
    // a pass added or removed: the transparency mode resolved again, the canvases follow (`changed`)
    const passSetSub = passSet.changed.subscribe(() => {
      passes.draw.syncPasses();
      changed.next(undefined);
    });

    let changing = false;
    type NextContext = { canvas: HTMLCanvasElement; graphics: GraphicsContext; backend?: GraphicsBackendDescriptor };

    /**
     * Puts `next` in place of the current context and notifies `contextChanged`, then destroys the previous one (a
     * restore keeps the canvas: the lost context is dropped without GPU calls)
     */
    const replaceContext = (next: NextContext, reason: ContextChange['reason']): boolean => {
      // a new canvas takes the place of the current one in the document; a restore keeps the canvas (no parent needed)
      if ((next.canvas !== canvas && !canvas.parentNode) || graphics.xr.isPresenting()) {
        next.graphics.destroy(reason === 'restore' ? { doNotForceWebGLContextLoss: true } : undefined);
        return false;
      }
      const previous = graphics;
      for (const s of contextSubs) s.unsubscribe();
      canvas.removeEventListener('mousedown', simulateContextLoss, false);
      if (next.canvas !== canvas) canvas.replaceWith(next.canvas);

      canvas = next.canvas;
      graphics = next.graphics;
      updatePreserveDrawingBuffer();
      input.setElement(canvas);
      if (isDebugMode) canvas.addEventListener('mousedown', simulateContextLoss, false);
      contextSubs = subscribeContext();
      // the old passes' assets: released by the canvas once the new ones drew (`Canvas3D`, `retiredPasses`)
      passes = createPasses();
      displayRange = applyDisplayRange(graphics, passes, p.displayRange);
      syncPixelScale();
      pendingRestore?.cancel();
      pendingRestore = undefined;
      released = false;
      // a new backend starts without losses, a restore keeps counting them
      if (reason !== 'restore') losses = [];
      if (next.backend) {
        const { backend } = next;
        current = backends.includes(backend) ? backend : backends.find((b) => b.id === backend.id);
      }

      contextChanged.next({ previous, reason });
      // also a released context replaced by `restore` with other backends
      previous.destroy(reason === 'restore' || previous.isContextLost ? { lost: true } : undefined);
      return true;
    };

    /** set by `dispose`: a backend change finishing afterwards frees what it made and changes nothing */
    let disposed = false;

    const changeBackend = async (
      candidates: readonly GraphicsBackendDescriptor[],
      reason: ContextChange['reason'],
    ): Promise<boolean> => {
      if (disposed || changing || !canvas.parentNode || graphics.xr.isPresenting()) return false;
      changing = true;
      try {
        // each backend on a fresh canvas: a failed backend may leave its context type on the canvas
        let next: NextContext | undefined;
        for (const backend of candidates) {
          const nextCanvas = cloneCanvas(canvas);
          const created = await createGraphicsContext(nextCanvas, [backend], getContextAttribs(a, p));
          if (disposed) {
            created?.context.destroy();
            return false;
          }
          if (created) {
            next = { canvas: nextCanvas, graphics: created.context, backend };
            break;
          }
          // not tried again by a fallback
          if (reason === 'fallback') failed.add(backend);
        }
        return next ? replaceContext(next, reason) : false;
      } finally {
        changing = false;
      }
    };
    const instances = new Set<() => void>();
    const updatePreserveDrawingBuffer = () => graphics.setPreserveDrawingBuffer?.(instances.size > 1);
    const addInstance = (requestDraw: () => void) => {
      instances.forEach((draw) => draw());
      instances.add(requestDraw);
      updatePreserveDrawingBuffer();
      return () => {
        instances.delete(requestDraw);
        updatePreserveDrawingBuffer();
      };
    };

    const setBackend = async (candidates: readonly GraphicsBackendDescriptor[]) => {
      // a released canvas (e.g. out of view) gets no live context before `restore`
      if (released && !changing) {
        backendsOnRestore = candidates;
        return true;
      }
      return changeBackend(candidates, 'switch');
    };

    return {
      get canvas() {
        return canvas;
      },
      get graphics() {
        return graphics;
      },
      input,
      get passes() {
        return passes;
      },
      attribs: a,
      addInstance,
      get props() {
        return { ...p };
      },
      contextLost,
      contextRestored,
      contextChanged,
      assetManager,
      changed,
      get pixelScale() {
        return getPixelScale(p);
      },
      get displayRange() {
        // as the context has it now: a canvas configured on its first frame may not have confirmed the range asked
        return graphics.getDisplayRange?.() ?? displayRange;
      },
      get hdrScreen() {
        return isHdrScreen();
      },

      syncPixelScale,
      setProps: (props?: Partial<Props>) => {
        if (!props) return;

        let hasChanged = false;
        let pixelScaleNeedsUpdate = false;

        if (props.resolutionMode !== undefined && props.resolutionMode !== p.resolutionMode) {
          p.resolutionMode = props.resolutionMode;
          pixelScaleNeedsUpdate = true;
        }

        if (props.pixelScale !== undefined && props.pixelScale !== p.pixelScale) {
          p.pixelScale = props.pixelScale;
          pixelScaleNeedsUpdate = true;
        }

        if (pixelScaleNeedsUpdate) {
          syncPixelScale();
          a.handleResize();
          hasChanged = true;
        }

        if (props.pickScale !== undefined && props.pickScale !== p.pickScale) {
          p.pickScale = props.pickScale;
          passes.setPickScale(props.pickScale);
          hasChanged = true;
        }

        if (props.transparency !== undefined && props.transparency !== p.transparency) {
          p.transparency = props.transparency;
          passes.setTransparency(props.transparency);
          hasChanged = true;
        }

        if (props.displayRange !== undefined && props.displayRange !== p.displayRange) {
          p.displayRange = props.displayRange;
          displayRange = applyDisplayRange(graphics, passes, p.displayRange);
          hasChanged = true;
        }

        if (hasChanged) changed.next(undefined);
      },
      setBackend,
      release: () => {
        if (released || changing || graphics.isContextLost || graphics.xr.isPresenting()) return false;
        released = true;
        if (graphics.release()) return true;
        released = false;
        return false;
      },
      restore: async () => {
        if (!released || changing || !graphics.isContextLost) return false;
        const backends = backendsOnRestore;
        backendsOnRestore = undefined;
        if (backends) {
          // the backends set while released; the current one restored if none of them can be created
          if (await changeBackend(backends, 'switch')) {
            contextRestored.next(now());
            return true;
          }
          if (!released || changing || !graphics.isContextLost) return false;
        }
        released = false;
        return recreateLost(true);
      },
      get isReleased() {
        return released;
      },
      dispose: (options?: GraphicsDestroyOptions) => {
        disposed = true;
        passSetSub.unsubscribe();
        hdrQuery?.removeEventListener?.('change', onScreenChange);
        input.dispose();

        canvas.removeEventListener('mousedown', simulateContextLoss, false);
        for (const s of contextSubs) s.unsubscribe();
        pendingRestore?.cancel();
        graphics.destroy(options);

        contextLost.complete();
        contextRestored.complete();
        contextChanged.complete();
        changed.complete();
      },
    };
  }

  /**
   * The context for `graphics` without a canvas or input (e.g. a host's WebGPU device, Node): frames go to the
   * drawing buffer the backend keeps without a canvas, or to an output (`Canvas3D.setOutput`, a target from outside,
   * `GraphicsContext.wrapTarget`); input events are the host's (`InputObserver.create`, none). A lost context is
   * replaced where the backend can create one without a canvas (`GraphicsContext.recreate`: WebGPU devices), and
   * Canvas3D is built again on it (`contextChanged` with `restore`); a released one (`release`) only on `restore`.
   * `owned` false: `graphics` stays its caller's, left when the context is disposed (a replacement after a loss is the
   * context's own)
   */
  export function fromGraphicsWithoutCanvas(
    graphics: GraphicsContext,
    assetManager: AssetManager,
    props: Partial<Props> = {},
    options: { passes?: PassRegistry | PassSet; owned?: boolean } = {},
  ): Canvas3DContext {
    const owned = options.owned ?? true;
    const input = InputObserver.create();
    const attribs = { ...DefaultAttribs };
    const p = { ...DefaultProps, ...props };
    let current = graphics;
    const passSet = passRegistryOf(options.passes);
    let passes = new Passes(current, assetManager, passSet, p);
    let displayRange = applyDisplayRange(current, passes, p.displayRange, false);
    const pixelScale = 1;
    const syncPixelScale = () => {};
    const changed = new BehaviorSubject<undefined>(undefined);
    const passSetSub = passSet.changed.subscribe(() => {
      passes.draw.syncPasses();
      changed.next(undefined);
    });
    /**
     * As the canvas context's: the passes take the pick scale and transparency (`Canvas3D` follows `changed`); the
     * resolution props are kept, a context without a canvas draws at its size
     */
    const setProps = (next?: Partial<Props>) => {
      if (!next) return;
      let hasChanged = false;
      if (next.resolutionMode !== undefined) p.resolutionMode = next.resolutionMode;
      if (next.pixelScale !== undefined) p.pixelScale = next.pixelScale;
      if (next.pickScale !== undefined && next.pickScale !== p.pickScale) {
        p.pickScale = next.pickScale;
        passes.setPickScale(next.pickScale);
        hasChanged = true;
      }
      if (next.transparency !== undefined && next.transparency !== p.transparency) {
        p.transparency = next.transparency;
        passes.setTransparency(next.transparency);
        hasChanged = true;
      }
      if (next.displayRange !== undefined && next.displayRange !== p.displayRange) {
        p.displayRange = next.displayRange;
        displayRange = applyDisplayRange(current, passes, p.displayRange, false);
        hasChanged = true;
      }
      if (hasChanged) changed.next(undefined);
    };
    const contextLost = new Subject<now.Timestamp>();
    const contextRestored = new Subject<now.Timestamp>();
    const contextChanged = new Subject<ContextChange>();
    let released = false;
    /** set by `dispose`: a replacement finishing afterwards is destroyed, not installed */
    let disposed = false;
    const replace = (lost: GraphicsContext) =>
      lost.recreate().then(
        (next) => {
          if (disposed) {
            next?.destroy();
            return false;
          }
          if (!next || lost !== current) {
            next?.destroy({ lost: true });
            return false;
          }
          contextLostSub.unsubscribe();
          current = next;
          passes = new Passes(current, assetManager, passSet, p);
          displayRange = applyDisplayRange(current, passes, p.displayRange, false);
          contextLostSub = watch(current);
          contextChanged.next({ previous: lost, reason: 'restore' });
          lost.destroy({ lost: true });
          contextRestored.next(now());
          return true;
        },
        (e) => {
          // a context that can't be made again: not restored (no unhandled rejection from the loss's watch)
          console.error('Graphics context not restored', e);
          return false;
        },
      );
    const watch = (lost: GraphicsContext) =>
      lost.contextLost.subscribe((t) => {
        contextLost.next(t);
        if (!released) replace(lost);
      });
    let contextLostSub = watch(current);
    return {
      get graphics() {
        return current;
      },
      input,
      get passes() {
        return passes;
      },
      attribs,
      props: p,
      contextLost,
      contextRestored,
      contextChanged,
      assetManager,
      changed,
      pixelScale,
      get displayRange() {
        return current.getDisplayRange?.() ?? displayRange;
      },
      // no screen: `auto` standard
      hdrScreen: false,
      syncPixelScale,
      setProps,
      release: () => {
        if (released || current.isContextLost) return false;
        released = true;
        if (current.release()) return true;
        released = false;
        return false;
      },
      restore: async () => {
        if (!released || !current.isContextLost) return false;
        released = false;
        const restored = await replace(current);
        if (!restored) released = true;
        return restored;
      },
      get isReleased() {
        return released;
      },
      dispose: () => {
        disposed = true;
        contextLostSub.unsubscribe();
        passSetSub.unsubscribe();
        input.dispose();
        if (owned || current !== graphics) {
          current.destroy();
        } else {
          // the caller's context outlives the passes: their targets freed on it
          passes.destroy();
        }
        contextLost.complete();
        contextRestored.complete();
        contextChanged.complete();
        changed.complete();
      },
    };
  }
}
