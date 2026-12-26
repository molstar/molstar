/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Where the camera's axes are on the canvas (plugin › Canvas › Look and device): the room they take at the canvas's
// bottom edge, and the axes drawn further up while something lies there. The sizes are the engine's, as `CameraAxes`
// draws them, in CSS pixels. The scale line needs neither: a page that lays something there draws its own scale.

export interface HelperSize {
  readonly width: number;
  readonly height: number;
}

/** What the canvas draws at its bottom edge (the axes), by its place there. */
export interface HelperAtBottom {
  readonly left?: HelperSize;
  readonly middle?: HelperSize;
  readonly right?: HelperSize;
}

/** How far up (px) what is at each place is drawn: the viewer's, for this moment; never a setting, never saved. */
export interface HelperRaise {
  readonly left: number;
  readonly middle: number;
  readonly right: number;
}

export const NoRaise: HelperRaise = Object.freeze({ left: 0, middle: 0, right: 0 });

type Part = { readonly name: string; readonly params: Readonly<Record<string, unknown>> } | undefined;
type Place = keyof HelperRaise;

/** An axis's length at scale 1, and how far the axes reach past it with their ends. */
const AxisLength = 100;
const AxesReach = 1.25;

function placeOf(part: Part): Place | undefined {
  const at = part?.name === 'on' ? String(part.params.location) : '';
  return at.startsWith('bottom-') ? (at.slice(7) as Place) : undefined;
}

const number = (v: unknown, or: number) => (typeof v === 'number' ? v : or);

const axesOf = (helper: unknown) => (helper as { axes?: Part } | undefined)?.axes;

/** The room the axes take at the canvas's bottom edge (`camera.helper`'s value). */
export function helperAtBottom(helper: unknown): HelperAtBottom {
  const axes = axesOf(helper);
  const at = placeOf(axes);
  if (!at) return {};
  // moved by the person: further from its corner, as wide on both sides of the middle
  const x = number(axes!.params.locationOffsetX, 0);
  const box = 2 * AxesReach * AxisLength * number(axes!.params.scale, 0.33);
  return {
    [at]: {
      width: Math.ceil(box + (at === 'middle' ? 2 * Math.abs(x) : x)),
      height: Math.ceil(box + axesOffset(helper)!),
    },
  };
}

/** How far in from their edge (px) the axes were asked for; `undefined`: they are off. */
export function axesOffset(helper: unknown): number | undefined {
  const axes = axesOf(helper);
  return axes?.name === 'on' ? number(axes.params.locationOffsetY, 0) : undefined;
}

/** The helper with its axes, if they are on, at `y`. */
export function withAxesAt<T extends object>(helper: T, y: number | undefined): T {
  const axes = axesOf(helper);
  if (axes?.name !== 'on' || y === undefined || y === axes.params.locationOffsetY) return helper;
  return { ...helper, axes: { ...axes, params: { ...axes.params, locationOffsetY: y } } };
}

/** The helper with its axes drawn `raise` further up, by their place at the bottom edge. */
export function raisedHelper<T extends object>(helper: T, raise: HelperRaise): T {
  const at = placeOf(axesOf(helper));
  return at && raise[at] ? withAxesAt(helper, axesOffset(helper)! + raise[at]) : helper;
}
