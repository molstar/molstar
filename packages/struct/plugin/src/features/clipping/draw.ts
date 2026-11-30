/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A cut drawn on the canvas (plugin › Tools › Clipping, Draw): `clipping.add`'s `drawn` (a press and a release, CSS px
// of the view) made a cut's params. Its depth is the engine's depth pick under the press (`asyncIdentify`'s position:
// the nearest drawn surface there, what `scene.pick` reports), else a camera-facing plane through the middle of what is
// drawn. The rest is plain math in the camera's frame at that depth: a box the dragged rectangle extruded (the slab's
// depth), a sphere a centre and a radius, a plane the dragged line with the view direction, a cylinder a shaft along the
// view through everything, a cone opening toward the viewer from the press. A closed shape keeps what is inside it (as
// the gesture's outline shows: the rest dimmed, cut away); a plane cuts away the side its normal points to.

import type { Sphere3D } from '@molstar/core/math/geometry';
import { Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
import type { Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';
import { grabFrom, perPixel, screenAxes } from '@molstar/graphics/util/gizmo/drag-frame';
import type { StructTool } from '../tools/tool.js';
import type { ClippingConfig } from './config.js';
import { type CutShape, LocalUp, rotated, rotationTo, twisted } from './cuts.js';
import type { CutParams } from './params.js';

type Placement = ClippingConfig['clipping']['placement'];
type Point = readonly [x: number, y: number];

/** The camera's frame at the press: where the press is in the world, the screen's axes there, Å per CSS px. */
export interface DrawFrame {
  readonly anchor: Vec3;
  readonly press: Point;
  readonly right: Vec3;
  readonly up: Vec3;
  /** Toward the viewer. */
  readonly toward: Vec3;
  readonly perPixel: number;
  /** Whether the anchor is what is under the press (else the plane through the middle). */
  readonly picked: boolean;
}

/** The frame at a press on the canvas: the depth pick under it, else the camera-facing plane through `middle`. */
export async function drawFrame(canvas: Canvas3D, press: Point, middle: Vec3): Promise<DrawFrame> {
  const hit = await canvas.asyncIdentify(Vec2.create(press[0], press[1]))?.wait();
  const { right, up } = screenAxes(canvas);
  const toward = Vec3.cross(Vec3(), right, up);
  let anchor: Vec3;
  let picked = false;
  const visible = hit && canvas.getLoci(hit.id).repr?.state.visible !== false;
  if (hit && visible && hit.position.every(Number.isFinite)) {
    anchor = Vec3.clone(hit.position);
    picked = true;
  } else {
    // on the plane through the middle facing the camera, under the press
    const [dx, dy] = grabFrom(canvas, middle, press[0], press[1]);
    const pp = perPixel(canvas, middle);
    anchor = Vec3.scaleAndAdd(Vec3(), Vec3.scaleAndAdd(Vec3(), middle, right, dx * pp), up, -dy * pp);
  }
  return { anchor, press, right, up, toward, perPixel: perPixel(canvas, anchor), picked };
}

/** A screen point (CSS px) on the frame's plane: through the anchor, facing the camera. */
export function onPlane(frame: DrawFrame, at: Point): Vec3 {
  const dx = (at[0] - frame.press[0]) * frame.perPixel;
  const dy = (at[1] - frame.press[1]) * frame.perPixel;
  return Vec3.scaleAndAdd(Vec3(), Vec3.scaleAndAdd(Vec3(), frame.anchor, frame.right, dx), frame.up, -dy);
}

/**
 * The params of a cut of `shape` drawn from the frame's press to `to`, in what is `drawn` (a cylinder reaches through
 * it). The rectangle and the circle are measured on the frame's plane.
 */
export function drawnCut(
  shape: CutShape,
  frame: DrawFrame,
  to: Point,
  drawn: Sphere3D,
  placement: Placement,
): CutParams {
  const a = frame.anchor;
  const b = onPlane(frame, to);
  const ab = Vec3.sub(Vec3(), b, a);
  const length = Vec3.magnitude(ab);
  const mid = Vec3.scale(Vec3(), Vec3.add(Vec3(), a, b), 0.5);
  const list = (v: Vec3) => [v[0], v[1], v[2]];
  switch (shape) {
    case 'plane': {
      // the dragged line and the view direction span it: what is on the normal's side is cut away
      const n = Vec3.cross(Vec3(), ab, frame.toward);
      if (Vec3.magnitude(n) < 1e-9) Vec3.copy(n, frame.right);
      return { shape, position: list(mid), normal: list(Vec3.normalize(n, n)) };
    }
    case 'sphere': {
      const d = 2 * length;
      return { shape, invert: true, position: list(a), scale: [d, d, d] };
    }
    case 'cube': {
      // the rectangle extruded along the view, the slab's depth; the box's up (its depth) toward the viewer, its +X
      // along the screen's right
      const w = Math.abs(Vec3.dot(ab, frame.right));
      const h = Math.abs(Vec3.dot(ab, frame.up));
      const base = rotated(rotationTo(LocalUp, frame.toward), Vec3.create(1, 0, 0));
      const twist =
        (Math.atan2(Vec3.dot(Vec3.cross(Vec3(), base, frame.right), frame.toward), Vec3.dot(base, frame.right)) * 180) /
        Math.PI;
      const r = twisted('cube', frame.toward, twist);
      return {
        shape,
        invert: true,
        position: list(mid),
        rotation: { axis: list(r.axis), angle: r.angle },
        scale: [Math.max(w, 0.1), placement.slab, Math.max(h, 0.1)],
      };
    }
    case 'cylinder': {
      // a shaft along the view through everything drawn, centred where the press is across the screen
      const reach = 2.1 * (drawn.radius + Vec3.distance(a, drawn.center));
      const d = 2 * length;
      return { shape, invert: true, position: list(a), normal: list(frame.toward), scale: [d, reach, d] };
    }
    case 'infiniteCone': {
      // from the press toward the viewer, as wide at the camera's frame as the drag
      const depth = Math.max(drawn.radius, 1);
      const angle = Math.min(89, Math.max(1, (Math.atan2(length, depth) * 180) / Math.PI));
      return { shape, invert: true, position: list(a), normal: list(frame.toward), angle };
    }
  }
}

const DrawHints: Readonly<Record<CutShape, string>> = {
  plane: 'Drag a line across the canvas: the side its arrow points to is cut away',
  sphere: 'Drag from the centre outward: what is inside the sphere is kept',
  cube: 'Drag a rectangle: what is inside it, 12 Å deep, is kept',
  cylinder: 'Drag from the centre outward: a shaft along your view is kept',
  infiniteCone: 'Drag from the tip outward: a cone opening toward you is kept',
};

/**
 * The draw tool (`clip-draw`, plugin › Tools › Tool mode): armed by a view's Draw with `{ shape, target? }`; a view
 * draws the gesture over the canvas (the camera's drag off while it is on) and its release runs `clipping.add` with
 * `drawn`, then ends it (one cut a press of Draw). Its canvas clicks are its own and do nothing; Escape ends it.
 */
export const ClipDrawTool: StructTool<{ shape?: CutShape }> = {
  id: 'clip-draw',
  title: 'Draw a cut',
  hint: ({ shape }) => DrawHints[shape ?? 'plane'],
  pick: () => undefined,
};
