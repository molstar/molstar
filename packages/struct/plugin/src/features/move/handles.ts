/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Ludovic Autin <ludovic.autin@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The move handles (plugin › Tools › Move, Handles) on the gizmo library (`@molstar/graphics/util/gizmo`): Blender's
// move and rotate gizmo (`transformHandles`, no scale) at a fixed size on screen on the moved model; its controller
// draws, hovers, drags, previews, commits and cancels; this is the binding, as the clip handles' (plugin › Tools ›
// Clipping, Handles). An item is the model, its value its placement (matrix, center as loaded). A drag's preview moves
// the model's own representations as drawn (their transient `previewTransform`: on the GPU, nothing rebuilt); its
// release is one `move.set { ref, matrix }` (one step), the frames held until the state has it; what the drag is on
// changing in the state (an undo, another edit) cancels it. The handles show while the move tool is on (`MoveTool`):
// its canvas clicks are its own, so a click on a handle never focuses nor selects; headless the tool is on and nothing
// is drawn.

import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import type { StateObjectCell } from '@molstar/core/state';
import { Subject } from '@molstar/core/reactive';
import type { Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';
import type { Representation } from '@molstar/graphics/repr/representation';
import {
  type GizmoBinding,
  GizmoController,
  type GizmoItem,
  type GizmoLayout,
} from '@molstar/graphics/util/gizmo/controller';
import { type DragFrame, poseGesture } from '@molstar/graphics/util/gizmo/gestures';
import type { Handle } from '@molstar/graphics/util/gizmo/handle';
import { transformHandles } from '@molstar/graphics/util/gizmo/transform';
import type { PluginContext } from '@molstar/plugin/context';
import { PluginStateObject as SO } from '@molstar/plugin/state/objects';
import type { StructTool } from '../tools/tool.js';
import type { MoveKind } from './area.js';
import { type Placement, placementPose, withPose } from './pose.js';

/** The handles' size on screen at any zoom: CSS pixels an arrow is long (the rings 0.65 of it, the roll circle 0.8). */
export const HandleScreenSize = 90;

/** The representations a kind's transform moves (not those of another kind under it: a volume streamed for a structure). */
const Moved: Record<MoveKind, (o: unknown) => boolean> = {
  structure: (o) => SO.Molecule.Structure.Representation3D.is(o as never),
  particles: (o) => SO.Particle.Representation3D.is(o as never),
  shape: (o) => SO.Shape.Representation3D.is(o as never),
  volume: (o) => SO.Volume.Representation3D.is(o as never),
};

/** The placement a drag on `handle` makes from `from`: a gesture on its pose, what the matrix has beyond kept. */
export function applyToPlacement(from: Placement, handle: Handle, frame: DragFrame, dx: number, dy: number): Placement {
  const base = placementPose(from);
  const pose = poseGesture({ ...base, scale: Vec3.create(1, 1, 1) }, handle, frame, dx, dy);
  if (!pose) return from;
  return { ...from, matrix: withPose(from, pose.position, pose.rotation) };
}

/** The frame the handles are drawn in: the center as placed, turned as now. */
export function handlesFrame(p: Placement): Mat4 {
  const { position, rotation } = placementPose(p);
  return Mat4.mul(Mat4(), Mat4.fromTranslation(Mat4(), position), Mat4.fromQuat(Mat4(), rotation));
}

/** A drag's release (the model by ref, the matrix from as loaded); false: not taken (the controller cancels). */
export type MoveCommit = (ref: string, matrix: Mat4) => Promise<boolean>;

/** A model as the handles see it: its placement and kind. */
export interface MoveItem extends GizmoItem<Placement> {
  readonly kind: MoveKind;
}

/** The longest a release holds the canvas's frames (ms): a commit that hangs does not freeze the canvas. */
const MaxCommitHoldMs = 3000;
/** No transient transform: drawn where the state has it. */
const NoPreview = Mat4.identity();

let handles: ReturnType<typeof transformHandles> | undefined;

/** The gizmo library's binding for a moved model: previews on its own representations, a release through `commit`. */
export class MoveBinding implements GizmoBinding<Placement> {
  // the plugin's own streams (rxjs stays in the engine bridge): the controller only subscribes to them
  readonly #items = new Subject<readonly MoveItem[]>();
  readonly #invalidated = new Subject<string>();
  readonly items = this.#items as unknown as GizmoBinding<Placement>['items'];
  readonly invalidated = this.#invalidated as unknown as NonNullable<GizmoBinding<Placement>['invalidated']>;
  #kinds = new Map<string, MoveKind>();
  #drag: { key: string; drawn: readonly Representation.Any[]; params: readonly unknown[] } | undefined;

  constructor(
    private readonly engine: PluginContext,
    private readonly commit_: MoveCommit,
  ) {}

  /** The state changed: a drag whose model's cells moved is cancelled. */
  changed() {
    const d = this.#drag;
    if (d && this.#paramsOf(d.key).some((p, i) => p !== d.params[i])) this.#invalidated.next(d.key);
  }

  /** The handles at a fixed size on screen (a large model's are not off screen, a small one's not too small to grab). */
  layout(item: GizmoItem<Placement>): GizmoLayout {
    handles ??= transformHandles(1);
    return {
      parts: handles.parts,
      groups: handles.groups,
      frame: handlesFrame(item.value),
      screenSize: HandleScreenSize,
    };
  }

  /** The same handles for any placement: only their frame moves. */
  sameGeometry() {
    return true;
  }

  equal(a: Placement, b: Placement) {
    return Mat4.areEqual(a.matrix, b.matrix, 1e-6) && Vec3.distance(a.center, b.center) < 1e-6;
  }

  apply(from: Placement, handle: Handle, frame: DragFrame, dx: number, dy: number): Placement {
    return applyToPlacement(from, handle, frame, dx, dy);
  }

  begin(key: string) {
    const moved = Moved[this.#kinds.get(key) ?? 'structure'];
    const drawn: Representation.Any[] = [];
    for (const cell of this.#cellsUnder(key)) {
      if (!moved(cell.obj)) continue;
      const repr = (cell.obj?.data as { repr?: Representation.Any } | undefined)?.repr;
      if (repr?.state) drawn.push(repr);
    }
    this.#drag = { key, drawn, params: this.#paramsOf(key) };
  }

  /** What the drag adds on top of where the state has it: a transient transform (a uniform, nothing rebuilt). */
  async preview(_key: string, from: Placement, next: Placement): Promise<void> {
    const delta = Mat4.mul(Mat4(), next.matrix, Mat4.invert(Mat4(), from.matrix));
    for (const repr of this.#drag?.drawn ?? []) this.#draw(repr, delta);
    this.engine.canvas3d?.requestDraw();
  }

  async commit(key: string, _from: Placement, next: Placement): Promise<boolean> {
    const drag = this.#drag;
    this.#drag = undefined;
    const done = (async () => {
      try {
        return await this.commit_(key, next.matrix);
      } finally {
        // the state has the move (or not): the representations as drawn before the drag
        this.#restore(drag);
      }
    })();
    // frames held until the state has it and the preview is off: rebuilt still carrying the preview, it would show
    // moved twice; the preview off first, where it was (a blink either way)
    this.engine.canvas3d?.holdFrames(done, MaxCommitHoldMs);
    return done;
  }

  cancel(): void {
    this.#restore(this.#drag);
    this.#drag = undefined;
  }

  /** The items shown: the moved model, or none. */
  show(items: readonly MoveItem[]) {
    this.#kinds = new Map(items.map((i) => [i.key, i.kind]));
    this.#items.next(items);
  }

  dispose() {
    this.cancel();
    this.#items.complete();
    this.#invalidated.complete();
  }

  #restore(drag: { drawn: readonly Representation.Any[] } | undefined) {
    for (const repr of drag?.drawn ?? []) this.#draw(repr, NoPreview);
    this.engine.canvas3d?.requestDraw();
  }

  #draw(repr: Representation.Any, previewTransform: Mat4) {
    repr.setState({ previewTransform });
    this.engine.canvas3d?.update(repr);
  }

  /** The model's cell and every cell under it (its transform, components, representations). */
  #cellsUnder(ref: string): StateObjectCell[] {
    const state = this.engine.state.data;
    const out: StateObjectCell[] = [];
    const walk = (r: string) => {
      const cell = state.cells.get(r);
      if (cell) out.push(cell);
      const children = state.tree.children.get(r);
      if (children) for (const child of children.values()) walk(child);
    };
    walk(ref);
    return out;
  }

  #paramsOf(ref: string): unknown[] {
    return this.#cellsUnder(ref).map((c) => c.transform.params);
  }
}

/** The move handles on a canvas: a controller over the binding while a model is active and a canvas is there. */
export class MoveHandles {
  #controller: GizmoController<Placement> | undefined;
  #binding: MoveBinding | undefined;
  #canvas: Canvas3D | undefined;
  #unsubscribe: (() => void) | undefined;

  constructor(
    private readonly engine: PluginContext,
    /** The active model as an item now (none: hidden). */
    private readonly item: () => MoveItem | undefined,
    private readonly commit: MoveCommit,
    /** Told when a drag starts and ends (Escape cancels a drag first). */
    private readonly onDragging: (dragging: boolean) => void = () => {},
  ) {}

  /** The drag in progress undone (Escape during a drag: the tool stays on). */
  cancel() {
    this.#controller?.cancel();
    this.onDragging(false);
  }

  get shown() {
    return this.#controller !== undefined;
  }

  /** Shows the handles while a model is active, on the engine's canvas if there is one. */
  update() {
    const canvas = this.engine.canvas3d;
    const item = this.item();
    if (!item || !canvas || canvas !== this.#canvas) this.hide();
    if (!item || !canvas) return;
    if (!this.#controller) {
      this.#canvas = canvas;
      this.#binding = new MoveBinding(this.engine, this.commit);
      this.#controller = new GizmoController(canvas, this.#binding);
      const sub = this.#controller.dragging.subscribe((key) => this.onDragging(key !== undefined));
      this.#unsubscribe = () => sub.unsubscribe();
    }
    this.#binding?.show([item]);
  }

  /** The state changed: a drag on what moved is cancelled; else the handles follow the model. */
  changed() {
    this.#binding?.changed();
    if (this.#controller && this.#controller.dragging.value === undefined) {
      const item = this.item();
      if (item) this.#binding?.show([item]);
      else this.hide();
    }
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
 * The move tool (`tool.set { tool: 'move', args: { ref } }`, plugin › Tools › Tool mode): the model's handles shown while
 * it is on (`move.start`); its canvas clicks are its own and do nothing, so dragging a handle never focuses nor
 * selects. Esc (a drag first), Done or another tool ends it (`move.end`).
 */
export const MoveTool: StructTool<{ ref?: string }> = {
  id: 'move',
  title: 'Move',
  hint: () => 'Drag an arrow or a ring to move or turn the model',
  start: ({ ref }) => (ref ? { command: 'move.start', args: { ref } } : undefined),
  pick: () => undefined,
  escape: (_args, models) => (models.move.dragging.value ? { command: 'move.cancel-drag' } : undefined),
  end: () => ({ command: 'move.end' }),
};
