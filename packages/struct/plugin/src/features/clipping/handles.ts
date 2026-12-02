/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Ludovic Autin <ludovic.autin@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The active cut's handles (plugin › Tools › Clipping, Handles) on the gizmo library (`@molstar/graphics/util/gizmo`):
// its controller draws, hovers, drags, previews, commits and cancels; this is the binding. An item is the active cut,
// its value the cut's clip object. A drag's gesture works on the object's pose (position, rotation, scale; a cone's
// angle is the binding's own gesture); a preview is the object on the live representations, outside the state; a
// release is one `clipping.update` of the cut by its tag (`dragParams`: only what the drag changed), one step; what a
// drag is on changing in the state (an undo, another edit) cancels it. The handles show while the clip tool is on
// (`ClipTool`, plugin › Tools › Tool mode): its canvas clicks are the tool's, so a click on a handle never focuses nor
// selects; without a canvas (headless) the tool is on and nothing is drawn.

import type { Sphere3D } from '@molstar/core/math/geometry';
import { Quat, Vec3 } from '@molstar/core/math/linear-algebra';
import { type ReadonlyState, Subject } from '@molstar/core/reactive';
import type { Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';
import type { Representation } from '@molstar/graphics/repr/representation';
import {
  type GizmoBinding,
  GizmoController,
  type GizmoItem,
  type GizmoLayout,
  type GizmoPart,
} from '@molstar/graphics/util/gizmo/controller';
import { type DragFrame, type GizmoPose, poseGesture, sizeRatio } from '@molstar/graphics/util/gizmo/gestures';
import type { Handle } from '@molstar/graphics/util/gizmo/handle';
import type { PluginContext } from '@molstar/plugin/context';
import { RepresentationClip } from '@molstar/plugin/state/helpers/representation-clip';
import type { StructTool } from '../tools/tool.js';
import { type Cut, type CutObject, coneAngle, coneScale, rotationOf } from './cuts.js';
import { ConeAngleHandle, gizmoGeometry } from './handles-geometry.js';

/** A clip object's pose: its position, its rotation (axis and degrees) as a quaternion, its scale. */
export function cutPose(o: CutObject): GizmoPose {
  const axis = Vec3.normalize(Vec3(), o.rotation.axis);
  return {
    position: o.position,
    rotation: Quat.setAxisAngle(Quat(), axis, (o.rotation.angle * Math.PI) / 180),
    scale: o.scale,
  };
}

/** The clip object a pose makes from `o`: only what the gesture changed (an untouched rotation keeps its axis and angle). */
export function poseCut(o: CutObject, base: GizmoPose, pose: GizmoPose): CutObject {
  return {
    ...o,
    position: pose.position === base.position ? o.position : Vec3.clone(pose.position),
    rotation: pose.rotation === base.rotation ? o.rotation : rotationOf(pose.rotation),
    scale: pose.scale === base.scale ? o.scale : Vec3.clone(pose.scale),
  };
}

/** The clip object a drag on `handle` makes from `from`. */
export function applyToCut(from: CutObject, handle: Handle, frame: DragFrame, dx: number, dy: number): CutObject {
  if (handle.kind === 'custom' && handle.id === ConeAngleHandle) {
    // the rim's radius goes as the angle's tangent
    const tan = Math.tan((coneAngle(from.scale) * Math.PI) / 180) * sizeRatio(frame, dx, dy);
    const angle = Math.max(1, Math.min(89, (Math.atan(tan) * 180) / Math.PI));
    return { ...from, scale: coneScale(angle) };
  }
  if (from.type === 'plane' && handle.kind === 'scale') return from;
  const base = cutPose(from);
  const pose = poseGesture(base, handle, frame, dx, dy);
  return pose ? poseCut(from, base, pose) : from;
}

/** A drag's release as `clipping.update`'s params: what changed of position, rotation and scale (a cone's angle its scale). */
export function dragParams(from: CutObject, next: CutObject): DragParams {
  const out: DragParams = {};
  if (!Vec3.exactEquals(from.position, next.position)) out.position = Array.from(next.position);
  if (from.rotation.angle !== next.rotation.angle || !Vec3.exactEquals(from.rotation.axis, next.rotation.axis))
    out.rotation = { axis: Array.from(next.rotation.axis), angle: next.rotation.angle };
  // a cone's size is its angle (`clipping.update` reads a cone's `angle`, never its scale)
  if (!Vec3.exactEquals(from.scale, next.scale)) {
    if (next.type === 'infiniteCone') out.angle = coneAngle(next.scale);
    else out.scale = Array.from(next.scale);
  }
  return out;
}

/** What a release changes: position, rotation, scale; a cone's angle. */
export interface DragParams {
  position?: number[];
  rotation?: { axis: number[]; angle: number };
  scale?: number[];
  angle?: number;
}

/** A drag's release, committed by the cut's tag (its number may shift); false: not taken (the controller cancels). */
export type ClipCommit = (ref: string, params: DragParams) => Promise<boolean>;

interface Target {
  readonly ref: string;
  readonly params: unknown;
  readonly repr: Representation.Any;
}

/** A cut as the handles see it: its object, and what it cuts (the representations' bounds). */
export interface ClipItem extends GizmoItem<CutObject> {
  readonly bounds: Sphere3D;
}

const reprOf = (cell: { obj?: { data?: unknown } } | undefined) =>
  (cell?.obj?.data as { repr?: Representation.Any } | undefined)?.repr;

/** The gizmo library's binding for cuts: previews on the live representations, a release through `commit`. */
export class ClipBinding implements GizmoBinding<CutObject> {
  // the plugin's own streams (rxjs stays in the engine bridge): the controller only subscribes to them
  readonly #items = new Subject<readonly ClipItem[]>();
  readonly #invalidated = new Subject<string>();
  readonly items = this.#items as unknown as GizmoBinding<CutObject>['items'];
  readonly invalidated = this.#invalidated as unknown as NonNullable<GizmoBinding<CutObject>['invalidated']>;
  /** The representations a drag found (by its item's key): what a cancel restores, what a change under it is told by. */
  #drag: { key: string; targets: readonly Target[] } | undefined;

  constructor(
    private readonly engine: PluginContext,
    private readonly commit_: ClipCommit,
  ) {}

  /** The state changed: a drag whose representations' params moved is cancelled. */
  changed() {
    const d = this.#drag;
    if (d?.targets.some((t) => this.engine.state.data.cells.get(t.ref)?.transform.params !== t.params)) {
      this.#invalidated.next(d.key);
    }
  }

  layout(item: GizmoItem<CutObject>): GizmoLayout {
    const g = gizmoGeometry(item.value, (item as ClipItem).bounds);
    // the shape at the scene's scale, the move and turn handles at their size on screen
    const parts: GizmoPart[] = [
      { role: 'body', geometry: g.body },
      ...(g.handleLines ? [{ role: 'handle' as const, geometry: g.handleLines }] : []),
      ...(g.handlePoints ? [{ role: 'handle' as const, geometry: g.handlePoints }] : []),
      ...g.moveParts,
    ];
    return { parts, groups: g.groups, frame: g.transform };
  }

  sameGeometry(a: CutObject, b: CutObject): boolean {
    return a.type === b.type && a.invert === b.invert && Vec3.exactEquals(a.scale, b.scale);
  }

  equal(a: CutObject, b: CutObject): boolean {
    return RepresentationClip.objectsEqual(a, b);
  }

  apply(from: CutObject, handle: Handle, frame: DragFrame, dx: number, dy: number): CutObject {
    return applyToCut(from, handle, frame, dx, dy);
  }

  begin(key: string, value: CutObject) {
    const targets: Target[] = [];
    for (const cell of this.engine.state.data.cells.values()) {
      const clip = RepresentationClip.get(cell.transform.params);
      const repr = reprOf(cell);
      if (!clip || !repr || !clip.objects.some((o) => RepresentationClip.sameCut(o, value))) continue;
      targets.push({ ref: cell.transform.ref, params: cell.transform.params, repr });
    }
    this.#drag = { key, targets };
  }

  async preview(_key: string, from: CutObject, next: CutObject): Promise<void> {
    await Promise.all(
      (this.#drag?.targets ?? []).map((t) => {
        const clip = RepresentationClip.get(t.params);
        if (!clip) return undefined;
        const objects = clip.objects.map((o) => (RepresentationClip.sameCut(o, from) ? next : o));
        return t.repr.createOrUpdate({ ...t.repr.props, clip: { ...clip, objects } }).run();
      }),
    );
  }

  async commit(key: string, from: CutObject, next: CutObject): Promise<boolean> {
    const done = await this.commit_(from.tag || key, dragParams(from, next));
    if (done) this.#drag = undefined;
    return done;
  }

  cancel(): void {
    // what the state holds now (a change under the drag cancels it: the old params would undo that change on screen)
    for (const t of this.#drag?.targets ?? []) {
      const cell = this.engine.state.data.cells.get(t.ref);
      const clip = RepresentationClip.get(cell?.transform.params);
      const repr = reprOf(cell);
      if (clip && repr) void repr.createOrUpdate({ ...repr.props, clip }).run();
    }
    this.#drag = undefined;
  }

  /** The items shown: the active cut, or none. */
  show(items: readonly ClipItem[]) {
    this.#items.next(items);
  }

  dispose() {
    this.cancel();
    this.#items.complete();
    this.#invalidated.complete();
  }
}

/**
 * The active cut's handles on a canvas: a controller over the binding while a cut is active and a canvas is there,
 * its item the active cut as the state has it (`publish`, on every write).
 */
export class ClipHandles {
  #controller: GizmoController<CutObject> | undefined;
  #binding: ClipBinding | undefined;
  #canvas: Canvas3D | undefined;
  #unsubscribe: (() => void) | undefined;

  constructor(
    private readonly engine: PluginContext,
    private readonly cuts: () => readonly Cut[],
    private readonly bounds: (cut: Cut) => Sphere3D | undefined,
    private readonly commit: ClipCommit,
    private readonly fadeNormal: ReadonlyState<boolean>,
    /** Told when a drag starts and ends (Escape cancels a drag first). */
    private readonly onDragging: (dragging: boolean) => void = () => {},
  ) {}

  /** The drag in progress undone (Escape during a drag: the tool stays on). */
  cancel() {
    this.#controller?.cancel();
    this.onDragging(false);
  }

  /** Whether the handles are drawn (a cut active and a canvas). */
  get shown() {
    return this.#controller !== undefined;
  }

  /** Shows the handles of `active` (none: hides them), on the engine's canvas if there is one. */
  update(active: string | undefined) {
    const canvas = this.engine.canvas3d;
    if (!active || !canvas || canvas !== this.#canvas) this.hide();
    if (!active || !canvas) return;
    if (!this.#controller) {
      this.#canvas = canvas;
      this.#binding = new ClipBinding(this.engine, this.commit);
      this.#controller = new GizmoController(canvas, this.#binding, { fadeSlides: this.fadeNormal.value });
      const sub = this.#controller.dragging.subscribe((key) => this.onDragging(key !== undefined));
      this.#unsubscribe = () => sub.unsubscribe();
    }
    this.#controller.setFadeSlides(this.fadeNormal.value);
    this.#publish(active);
  }

  /** The state changed: a drag on what moved is cancelled, the active cut's handles follow it. */
  changed(active: string | undefined) {
    this.#binding?.changed();
    // during a drag the cut is the drag's; published again once it ends
    if (this.#controller && this.#controller.dragging.value === undefined) this.#publish(active);
  }

  #publish(active: string | undefined) {
    const cut = this.cuts().find((c) => c.ref === active);
    const bounds = cut && this.bounds(cut);
    this.#binding?.show(cut && bounds ? [{ key: cut.ref, value: cut.object, label: 'The cut', bounds }] : []);
  }

  hide() {
    this.#unsubscribe?.();
    this.#unsubscribe = undefined;
    this.onDragging(false);
    this.#controller?.dispose();
    this.#binding?.dispose();
    this.#controller = undefined;
    this.#binding = undefined;
    this.#canvas = undefined;
  }
}

/**
 * The clip tool (`tool.set { tool: 'clip', args: { ref } }`, plugin › Tools › Tool mode): the cut's handles shown while
 * it is on (`clipping.handles`); its canvas clicks are its own and do nothing, so dragging a handle never focuses nor
 * selects. Esc, Done or another tool ends it (the handles hidden).
 */
export const ClipTool: StructTool<{ ref?: string }> = {
  id: 'clip',
  title: 'Clip',
  hint: () => 'Drag a handle to move, turn or size the cut',
  start: ({ ref }) => ({ command: 'clipping.handles', args: { ref } }),
  pick: () => undefined,
  // Escape during a drag cancels the drag only (the tool ends on a second)
  escape: (_args, models) => (models.clipping.dragging.value ? { command: 'clipping.cancel-drag' } : undefined),
  end: () => ({ command: 'clipping.handles', args: {} }),
};
