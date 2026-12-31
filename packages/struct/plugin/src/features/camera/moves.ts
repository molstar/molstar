/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Every camera move a command makes (plugin › Canvas › Camera, Transitions, History): eased by
// `config.camera.transition` (a cut under reduced motion), remembered for `camera.back` once its canvas settled it. The
// camera's commands and the focus's framing are made by it, one a plugin.

import type { Camera } from '@molstar/graphics/canvas3d/camera';
import { sameValue } from '../../models/scene-edit.js';
import type { StructFeatureContext } from '../../spec.js';
import type { CameraModel } from './model.js';

export type Canvas3DLike = NonNullable<StructFeatureContext['engine']['canvas3d']>;

/** How a move ended when asked: the camera moved, it will at the canvas's next frame, or it was there. */
export type MoveOutcome = 'moved' | 'pending' | 'there';

/** The camera before a move and where the canvas settled it, told once it is known. */
export type Settled = (before: Camera.Snapshot, after: Camera.Snapshot) => void;

interface Unresolved {
  readonly canvas: object;
  readonly settled: Settled[];
  done(): void;
}

const Moves = new WeakMap<object, CameraMoves>();

/** The plugin's camera moves. */
export function cameraMoves(ctx: StructFeatureContext): CameraMoves {
  let m = Moves.get(ctx.config);
  if (!m) Moves.set(ctx.config, (m = new CameraMoves(ctx)));
  return m;
}

export class CameraMoves {
  /**
   * The moves requested and not yet resolved by their canvas, per view: the first one's camera before is what the
   * commit compares with. Gone at the commit, when the canvas's subject ends, or when another canvas is attached.
   */
  readonly #unresolved = new Map<string, Unresolved>();

  constructor(private readonly ctx: StructFeatureContext) {}

  /** The camera's model; none in a composition without the camera feature (a move is then not remembered). */
  get #model(): CameraModel | undefined {
    return (this.ctx.models as { camera?: CameraModel }).camera;
  }

  /** The device's reduced motion makes every move a cut. */
  get reduced(): boolean {
    return (this.ctx.settings.device as { reducedMotion?: boolean } | undefined)?.reducedMotion === true;
  }

  /** The loads that moved the camera, each a step's (plugin › History, The camera of a load). */
  loads: readonly LoadMove[] = [];
  #loadsMade = 0;
  #load: { isAwaited: boolean; stop(): void } | undefined;

  /** What the last load moves is known: what moves the camera from here on is somebody else's. */
  endLoad() {
    this.#load?.stop();
    this.#load = undefined;
  }

  /**
   * A load begins; the returned call says it is done, `isFramed`: a frame of its own is on its way. The canvas may frame
   * what comes by itself, at a commit during the load or after it.
   */
  loading(): (isFramed: boolean) => void {
    this.endLoad();
    const c = this.ctx.engine.canvas3d;
    if (!c) return () => {};
    const now = (): ViewThen => ({ view: c.camera.getSettledSnapshot(), fits: !c.isCameraPlaced });
    const start = now();
    return (isFramed) => {
      if (this.ctx.engine.canvas3d !== c) return;
      // (one that a person moved during the load begins there)
      const load: LoadMove = { order: ++this.#loadsMade, before: c.isCameraPlaced ? now() : start };
      this.loads = [...this.loads, load].slice(-this.ctx.config.history.limit);
      let sub: { unsubscribe(): void } | undefined;
      const own = { isAwaited: isFramed, stop: () => sub?.unsubscribe() };
      const look = () => {
        if (c.isCameraPlaced || own.isAwaited) return;
        const after = now();
        if (sameView(after.view, load.before.view)) return;
        load.after = after;
        if (this.#load === own) this.endLoad();
      };
      this.#load = own;
      sub = c.commited.subscribe(look);
      if (load.after) sub.unsubscribe();
    };
  }

  /** The loads of the document an undo or a redo shows: the camera goes with them, where nobody put it elsewhere since. */
  goTo(loads: readonly LoadMove[]) {
    this.endLoad();
    const were = this.loads;
    this.loads = loads;
    const c = this.ctx.engine.canvas3d;
    if (!c) return;
    // (by their order: the oldest of a list may only be past the history's limit)
    const undone = were.filter((m) => m.order > (loads.at(-1)?.order ?? 0)).reverse();
    const redone = loads.filter((m) => m.order > (were.at(-1)?.order ?? 0));
    let to: ViewThen | undefined;
    const now = c.camera.getSettledSnapshot();
    for (const [from, next] of [
      ...undone.map((m) => [m.after, m.before] as const),
      ...redone.map((m) => [m.before, m.after] as const),
    ])
      if (from && next && sameView(to?.view ?? now, from.view)) to = next;
    if (!to) return;
    const { position, target, up, radius } = to.view;
    c.requestCameraReset({
      snapshot: { position, target, up, radius },
      fits: to.fits,
      durationMs: this.duration(),
      ...this.ease(),
    });
  }

  duration(durationMs?: number): number {
    return this.reduced ? 0 : (durationMs ?? this.ctx.config.camera.transition.durationMs);
  }

  /** How every move a command makes eases (plugin › Canvas › Camera, Transitions). */
  ease() {
    return { easing: this.ctx.config.camera.transition.easing };
  }

  /**
   * The move of `view` that waits for a frame's commit, made now: what comes next (a move, a read) starts from where it
   * put the camera (`camera.set`, then `camera.frame` in the same frame), not from the view before it.
   */
  settle(view: string) {
    const waiting = this.#unresolved.get(view);
    const c = this.ctx.engine.canvas3d;
    if (waiting && c && waiting.canvas === c) c.commit(true);
  }

  /**
   * Runs a move, remembered for `camera.back` when the camera moved. Canvas3D resolves a move at its next frame's commit
   * (`requestCameraReset`, where the scene's bounds are known): one not settled yet is remembered then, if the camera
   * it settles to is not the one before (plugin › Canvas › Camera, History).
   */
  move(id: string, c: Canvas3DLike, f: () => void, settled?: Settled): MoveOutcome {
    // a move somebody else asks for is not the load's
    if (this.#load && !this.#load.isAwaited) this.endLoad();
    else if (this.#load) this.#load.isAwaited = false;
    this.settle(id);
    const before = c.camera.getSettledSnapshot();
    const { near, far } = c.camera;
    const moved = () => {
      const after = c.camera.getSettledSnapshot();
      if (sameSnapshot(before, after)) return false;
      this.#model?.remember(id, before, near, far);
      this.#model?.sync(id, c.camera);
      return true;
    };
    // another canvas attached since a move was asked of the one before: that one never resolves here
    const stale = this.#unresolved.get(id);
    if (stale && stale.canvas !== c) stale.done();
    f();
    if (moved()) {
      this.#unresolved.get(id)?.done();
      settled?.(before, c.camera.getSettledSnapshot());
      return 'moved';
    }
    // nothing left for a frame (a canvas that applied the move at once): the camera did not move
    if (c.isIdle) {
      settled?.(before, before);
      return 'there';
    }
    // a frame's commit resolves it: the first one after this (the subject replays its last value at once)
    const waiting = this.#unresolved.get(id);
    if (waiting) {
      if (settled) waiting.settled.push(settled);
      return 'pending';
    }
    let replay = true;
    let sub: { unsubscribe(): void } | undefined;
    let ended = false;
    const watch: Unresolved = {
      canvas: c,
      settled: settled ? [settled] : [],
      done: () => {
        ended = true;
        sub?.unsubscribe();
        if (this.#unresolved.get(id) === watch) this.#unresolved.delete(id);
      },
    };
    this.#unresolved.set(id, watch);
    sub = c.commited.subscribe({
      next: () => {
        if (replay) return;
        watch.done();
        moved();
        const after = c.camera.getSettledSnapshot();
        for (const fn of watch.settled) fn(before, after);
      },
      complete: () => watch.done(),
      error: () => watch.done(),
    });
    replay = false;
    // ended while subscribing (a subject already complete)
    if (ended) sub.unsubscribe();
    return 'pending';
  }
}

/** The same view: where the camera is, where it looks and its up (not its radius or bounds: what it clips). */
export function sameView(a: Camera.Snapshot, b: Partial<Camera.Snapshot>, eps = 1e-6) {
  const near = (x: ArrayLike<number> | undefined, y: ArrayLike<number>, e: number) =>
    !x || (Math.abs(x[0] - y[0]) < e && Math.abs(x[1] - y[1]) < e && Math.abs(x[2] - y[2]) < e);
  return near(b.position, a.position, eps) && near(b.target, a.target, eps) && near(b.up, a.up, Math.min(eps, 1e-4));
}

function sameSnapshot(a: Camera.Snapshot, b: Camera.Snapshot) {
  return sameValue(
    { ...a, position: [...a.position], target: [...a.target], up: [...a.up] },
    { ...b, position: [...b.position], target: [...b.target], up: [...b.up] },
  );
}

/** Puts a camera back at once where it was; `fits`: the canvas's own view of the whole scene, not one somebody chose. */
export function putCamera(c: Canvas3DLike, view: Partial<Camera.Snapshot>, fits: boolean) {
  if (!fits || !(c.boundingSphereVisible?.radius > 0)) return void c.camera.setState(view, 0);
  c.requestCameraReset({ snapshot: view, durationMs: 0, fits });
  c.commit(true);
}

/** A view and whether it is the canvas's own, of the whole scene. */
interface ViewThen {
  readonly view: Camera.Snapshot;
  readonly fits: boolean;
}

/** What a load did to the camera; `after`: none, it left it. */
export interface LoadMove {
  /** Which of the plugin's loads it is, from 1. */
  readonly order: number;
  readonly before: ViewThen;
  after?: ViewThen;
}

/** How often a canvas's camera was put somewhere (`Camera.placements`). */
interface Placed {
  readonly canvas: object;
  readonly times: number;
}

const placedOf = (c: Canvas3DLike): Placed => ({ canvas: c, times: c.camera.placements });

/** A view a feature moved the camera from, to go back to. */
export interface CameraHome {
  readonly view: Camera.Snapshot;
  /** Where the last move put the camera; none until its canvas settled it. */
  readonly after: Camera.Snapshot | undefined;
  /** How often its canvas's camera had been put somewhere by the last move: more since, and it stays there. */
  readonly placed: Placed;
  /** The view was the canvas's own, of the whole scene: gone back to, it is again (`Canvas3D.isCameraPlaced`). */
  readonly fits: boolean;
}

/** As it is held: written as the canvas settles the moves. */
type Home = { -readonly [K in keyof CameraHome]: CameraHome[K] };

/**
 * The camera's way back from a row of moves (a focus's; plugin › Focus › Its end): the view before the first of the
 * row, held until the camera is put somewhere on purpose (a person, a command, a step, a load that frames). What runs
 * on, a spin or a rock, does not end it.
 */
export class CameraWayBack {
  #home: Home | undefined;

  /** The way back last asked, and the camera it was asked from. */
  #returning: { readonly view: Camera.Snapshot; readonly from: Camera.Snapshot; readonly fits: boolean } | undefined;

  constructor(
    private readonly ctx: StructFeatureContext,
    private readonly view: string,
  ) {}

  get held(): CameraHome | undefined {
    return this.#home && { ...this.#home };
  }

  /** A way back held before, held again (a failed step's focus given back). */
  hold(home: CameraHome | undefined) {
    this.#home = home && { ...home };
  }

  drop() {
    this.#home = undefined;
  }

  /** Whether nobody put the camera elsewhere since the last move. */
  #ours(c: Canvas3DLike): boolean {
    const p = this.#home?.placed;
    if (!p) return false;
    // another canvas attached since: its start put the camera where it was, once
    return p.canvas === c ? c.camera.placements === p.times : c.camera.placements <= 1;
  }

  /** A move of the row (`f`), eased and remembered as every command's. */
  move(f: () => void) {
    const c = this.ctx.engine.canvas3d;
    if (!c) return;
    cameraMoves(this.ctx).settle(this.view);
    const row = this.#ours(c) ? this.#home : undefined;
    const now = c.camera.getSettledSnapshot();
    // a way back asked and not made yet (a double click on what is focused): the row begins where it goes
    const asked = this.#returning;
    this.#returning = undefined;
    const from = row ?? (asked && sameView(now, asked.from) ? asked : undefined);
    const known = from?.view;
    const home: Home = {
      view: known ?? now,
      placed: placedOf(c),
      after: undefined,
      fits: from ? from.fits : !c.isCameraPlaced,
    };
    this.#home = home;
    cameraMoves(this.ctx).move(this.view, c, f, (before, after) => {
      home.after = after;
      home.placed = placedOf(c);
      // the history's own object, to find it by (`forgetSince`)
      if (!known) home.view = before;
    });
  }

  /** Back to the view before the row, its moves off the history; not when it was put elsewhere since. */
  back(): boolean {
    cameraMoves(this.ctx).settle(this.view);
    const c = this.ctx.engine.canvas3d;
    const h = this.#home;
    const go = !!c && this.#ours(c);
    this.drop();
    if (!go || !h) return false;
    const { position, target, up, radius } = h.view;
    const model = (this.ctx.models as { camera?: CameraModel }).camera;
    const moves = cameraMoves(this.ctx);
    model?.forgetSince(this.view, h.view);
    // there already, by a move of an app's (one asked and not made yet is taken back by asking for where it began)
    if (h.after && sameView(c.camera.getSettledSnapshot(), h.view)) return false;
    this.#returning = { view: h.view, from: c.camera.getSettledSnapshot(), fits: h.fits };
    c.requestCameraReset({
      snapshot: { position, target, up, radius },
      fits: h.fits,
      durationMs: moves.duration(),
      ...moves.ease(),
    });
    model?.sync(this.view, c.camera);
    return true;
  }
}
