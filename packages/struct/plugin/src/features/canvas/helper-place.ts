/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Where the camera's helper (the axes, the scale line) is on the canvas (plugin › Canvas › Look and device): the room
// each takes at the canvas's bottom edge, and the helper drawn further up while something lies there. The sizes are the
// engine's, as `CameraAxes` and `ScaleLine` draw them, in CSS pixels.

export interface HelperSize {
  readonly width: number;
  readonly height: number;
}

/** What the helper draws at the canvas's bottom edge, by its place there. */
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
/** The scale line's distance in from the edge, its ends' ticks with the gap over them, its label's line height. */
const ScaleMargin = 16;
const ScaleTicks = 9;
const LabelHeight = 1.2;

function placeOf(part: Part): Place | undefined {
  const at = part?.name === 'on' ? String(part.params.location) : '';
  return at.startsWith('bottom-') ? (at.slice(7) as Place) : undefined;
}

const number = (v: unknown, or: number) => (typeof v === 'number' ? v : or);

/** The room the helper takes at the canvas's bottom edge (`camera.helper`'s value). */
export function helperAtBottom(helper: unknown): HelperAtBottom {
  const { axes, scale } = (helper ?? {}) as { axes?: Part; scale?: Part };
  const out: { -readonly [K in Place]?: HelperSize } = {};
  const add = (part: Part, width: number, height: number) => {
    const at = placeOf(part);
    if (!at) return;
    // moved by the person: further from its corner, as wide on both sides of the middle
    const x = number(part!.params.locationOffsetX, 0);
    const y = number(part!.params.locationOffsetY, 0);
    const before = out[at];
    out[at] = {
      width: Math.max(before?.width ?? 0, Math.ceil(width + (at === 'middle' ? 2 * Math.abs(x) : x))),
      height: Math.max(before?.height ?? 0, Math.ceil(height + y)),
    };
  };
  const box = 2 * AxesReach * AxisLength * number(axes?.params.scale, 0.33);
  add(axes, box, box);
  const side = placeOf(scale) === 'middle' ? 0 : ScaleMargin;
  add(
    scale,
    side + number(scale?.params.maxWidth, 120),
    ScaleMargin + ScaleTicks + LabelHeight * number(scale?.params.labelSize, 14),
  );
  return out;
}

/** How far in from its edge (px) each part of the helper that is on was asked for. */
export interface HelperOffsets {
  readonly axes?: number;
  readonly scale?: number;
}

const Parts = ['axes', 'scale'] as const;

export function helperOffsets(helper: object): HelperOffsets {
  const out: { axes?: number; scale?: number } = {};
  for (const key of Parts) {
    const part = (helper as Record<string, Part>)[key];
    if (part?.name === 'on') out[key] = number(part.params.locationOffsetY, 0);
  }
  return out;
}

/** The helper with its parts that are on at `offsets`. */
export function withOffsets<T extends object>(helper: T, offsets: HelperOffsets): T {
  const out = { ...helper } as Record<string, unknown>;
  for (const key of Parts) {
    const part = (helper as Record<string, Part>)[key];
    const y = offsets[key];
    if (part?.name === 'on' && y !== undefined && y !== part.params.locationOffsetY)
      out[key] = { ...part, params: { ...part.params, locationOffsetY: y } };
  }
  return out as unknown as T;
}

/** The helper with what is at each place of the bottom edge drawn `raise` further up. */
export function raisedHelper<T extends object>(helper: T, raise: HelperRaise): T {
  const up: { axes?: number; scale?: number } = {};
  for (const key of Parts) {
    const part = (helper as Record<string, Part>)[key];
    const at = placeOf(part);
    if (at && raise[at]) up[key] = number(part!.params.locationOffsetY, 0) + raise[at];
  }
  return withOffsets(helper, up);
}
