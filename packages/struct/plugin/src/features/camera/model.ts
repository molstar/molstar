/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.models.camera` (plugin › Canvas › Camera): per view, the camera as a host reads it and its history. Commands
// write the model and the model writes Canvas3D; during gestures and Canvas3D's own transitions the model mirrors it,
// at most once a frame. With no view attached the camera is pending: `camera.set` writes it, an attach applies it.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import type { PluginState } from '@molstar/engine/state';

/** The camera as a host reads and writes it; `fov` in degrees. */
export interface CameraState {
  readonly position: readonly [number, number, number];
  readonly target: readonly [number, number, number];
  readonly up: readonly [number, number, number];
  readonly fov: number;
  readonly projection: 'perspective' | 'orthographic';
  readonly near: number;
  readonly far: number;
  readonly radius: number;
}

interface ViewCamera {
  readonly state: State<CameraState>;
  readonly history: State<readonly CameraState[]>;
  readonly perPixel: State<number | undefined>;
  /** The snapshots `camera.back` returns to (the engine's, so a step back is exact). */
  readonly snapshots: Camera.Snapshot[];
  /** Written with no view attached: applied when one attaches. */
  pending?: PendingCamera;
}

/** What waits for a view: a camera, or parts of the scene to frame once the view's size is known (a MolViewSpec's). */
export interface PendingCamera {
  readonly camera?: Partial<Camera.Snapshot>;
  readonly focus?: PluginState.SnapshotFocusInfo;
}

/** What the model mirrors: the engine camera's state (read in place) and its clipping planes. */
export interface CameraSource {
  readonly state: Readonly<Camera.Snapshot>;
  readonly near: number;
  readonly far: number;
}

export class CameraModel {
  private readonly views = new Map<string, ViewCamera>();

  constructor(
    private readonly historySize: () => number,
    private readonly defaultView = 'main',
  ) {}

  private of(id = this.defaultView): ViewCamera {
    let v = this.views.get(id);
    if (!v) {
      const initial = toCameraState(Camera.createDefaultSnapshot(), 1, 10000);
      v = {
        state: new State(initial),
        history: new State<readonly CameraState[]>([]),
        perPixel: new State<number | undefined>(undefined),
        snapshots: [],
      };
      this.views.set(id, v);
    }
    return v;
  }

  /** The camera of view `id` (default the main one): `StructView.camera`. */
  view(id?: string): ReadonlyState<CameraState> {
    return this.of(id).state.asReadonly;
  }

  /** The finished moves `camera.back` steps through, oldest first. */
  history(id?: string): ReadonlyState<readonly CameraState[]> {
    return this.of(id).history.asReadonly;
  }

  /**
   * How long a CSS pixel is at the camera's target (Å), as the view draws it: exact orthographic, at the focus in
   * perspective; `undefined` with no view or a lost context. What a scale over the canvas says.
   */
  perPixel(id?: string): ReadonlyState<number | undefined> {
    return this.of(id).perPixel.asReadonly;
  }

  /** Told with each camera and size the view draws; a turn's rounding (a part in 10⁶) is no change. */
  setPerPixel(id: string | undefined, value: number | undefined) {
    const { perPixel } = this.of(id);
    const now = perPixel.value;
    if (now !== undefined && value !== undefined && Math.abs(value - now) <= 1e-6 * now) return;
    perPixel.set(value);
  }

  /**
   * Mirrors the engine's camera, compared in place: a still frame allocates nothing (plugin › Performance);
   * a new state only when it moved.
   */
  sync(id: string | undefined, source: CameraSource) {
    const v = this.of(id);
    const s = source.state;
    if (sameState(v.state.value, s, source.near, source.far)) return;
    v.state.set(toCameraState(s, source.near, source.far));
  }

  /** Keeps `before` as the move to go back to, `historySize` deep. */
  remember(id: string | undefined, before: Camera.Snapshot, near: number, far: number) {
    const v = this.of(id);
    v.snapshots.push(before);
    const max = this.historySize();
    while (v.snapshots.length > max) v.snapshots.shift();
    v.history.set(v.snapshots.map((s) => toCameraState(s, near, far)));
  }

  /** The newest remembered move, taken off the history. */
  back(id?: string): Camera.Snapshot | undefined {
    const v = this.of(id);
    const s = v.snapshots.pop();
    if (s) v.history.set(v.history.value.slice(0, -1));
    return s;
  }

  /** The moves since `view` was left (it with them) taken off the history: gone back to by other than a step. */
  forgetSince(id: string | undefined, view: Camera.Snapshot) {
    const v = this.of(id);
    const at = v.snapshots.lastIndexOf(view);
    if (at < 0) return;
    v.snapshots.length = at;
    v.history.set(v.history.value.slice(0, at));
  }

  /** A camera written with no view: the model shows it, an attach applies it. */
  setPending(id: string | undefined, snapshot: Partial<Camera.Snapshot>) {
    const v = this.of(id);
    const camera = { ...v.pending?.camera, ...snapshot };
    v.pending = { camera };
    const merged = { ...Camera.createDefaultSnapshot(), ...camera };
    const now = v.state.value;
    v.state.set(toCameraState(merged, now.near, now.far));
  }

  /**
   * What to frame when a view attaches, over a camera written before: the model's camera is what it was until then (a
   * camera written after takes its place).
   */
  setPendingFocus(id: string | undefined, focus: PluginState.SnapshotFocusInfo) {
    const v = this.of(id);
    v.pending = { ...v.pending, focus };
  }

  /** What waits for the view now, to wait again later (a scene that comes back brings its view back). */
  keepPending(id?: string): () => void {
    const v = this.of(id);
    const { pending } = v;
    const now = v.state.value;
    return () => {
      v.pending = pending;
      v.state.set(now);
    };
  }

  /** What waits for the view, taken. */
  takePending(id?: string): PendingCamera | undefined {
    const v = this.of(id);
    const p = v.pending;
    v.pending = undefined;
    return p;
  }
}

export function toCameraState(s: Readonly<Camera.Snapshot>, near: number, far: number): CameraState {
  const v = (x: Readonly<Vec3>) => [x[0], x[1], x[2]] as const;
  return {
    position: v(s.position),
    target: v(s.target),
    up: v(s.up),
    fov: (s.fov * 180) / Math.PI,
    projection: s.mode,
    near,
    far,
    radius: s.radius,
  };
}

export function fromCameraState(c: Partial<CameraState>): Partial<Camera.Snapshot> {
  const s: Partial<Camera.Snapshot> = {};
  if (c.position) s.position = Vec3.create(c.position[0], c.position[1], c.position[2]);
  if (c.target) s.target = Vec3.create(c.target[0], c.target[1], c.target[2]);
  if (c.up) s.up = Vec3.create(c.up[0], c.up[1], c.up[2]);
  if (c.fov !== undefined) s.fov = (c.fov * Math.PI) / 180;
  if (c.projection) s.mode = c.projection;
  if (c.radius !== undefined) s.radius = c.radius;
  return s;
}

const same3 = (a: readonly number[], b: Readonly<Vec3>) => a[0] === b[0] && a[1] === b[1] && a[2] === b[2];

/** Whether the model's state already says what the engine's camera does (read without allocating). */
function sameState(c: CameraState, s: Readonly<Camera.Snapshot>, near: number, far: number) {
  return (
    same3(c.position, s.position) &&
    same3(c.target, s.target) &&
    same3(c.up, s.up) &&
    c.fov === (s.fov * 180) / Math.PI &&
    c.projection === s.mode &&
    c.near === near &&
    c.far === far &&
    c.radius === s.radius
  );
}

/** A named camera (plugin › Canvas › Camera, Saved views). */
export interface SavedView {
  readonly name: string;
  readonly camera: CameraState;
}

/** The named views: a checkpoint level of the document (`camera-views`) and a session level. */
export class SavedViewsModel {
  readonly state = new State<readonly SavedView[]>([]);
  revision = 0;

  set(list: readonly SavedView[]) {
    this.state.set(list);
    this.revision++;
  }
}
