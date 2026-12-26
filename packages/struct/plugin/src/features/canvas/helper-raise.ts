/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The camera's helper as the page over a view's canvas has it drawn (plugin › Canvas › Look and device): the axes raised
// over what lies on them, the scale line off while the page draws its own, both in inks read on what is behind them. The
// canvas's props never say so: what reads
// them (a snapshot, a session, an image) has the helper as it was asked for, and what writes them (a reset, a snapshot,
// an animation's frame) keeps what the page asked.

import { produce } from '@molstar/core/util/produce';
import type { Canvas3D, Canvas3DProps, PartialCanvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import { inkedHelper, uninked } from './helper-ink.js';
import { axesOffset, type HelperRaise, NoRaise, raisedHelper, withAxesAt } from './helper-place.js';

type Helper = Canvas3DProps['camera']['helper'];

/** What the page over the canvas asks of its helper. */
export interface HelperOnPage {
  /** How far up the axes are drawn. */
  readonly raise: HelperRaise;
  /** The page draws the scale: the canvas's line is off. */
  readonly scale: boolean;
  /** The color behind the picture: what the helper's inks are read on. */
  readonly ground: number;
}

const Off = { name: 'off' as const, params: {} };

/** What sets it on each canvas that was ever asked. */
const Placed = new WeakMap<Canvas3D, (page: HelperOnPage) => void>();

/**
 * Draws the helper of `canvas3d` as `page` asks: nothing but the helper is written, so what turns the canvas (a scene's
 * own spin) goes on.
 */
export function placeHelper(canvas3d: Canvas3D, page: HelperOnPage): void {
  let set = Placed.get(canvas3d);
  if (!set) Placed.set(canvas3d, (set = placeable(canvas3d)));
  set(page);
}

function placeable(canvas3d: Canvas3D): (page: HelperOnPage) => void {
  const own = Object.getOwnPropertyDescriptor(canvas3d, 'props')!;
  const drawn = (): Canvas3DProps => (own.get ? own.get.call(canvas3d) : own.value);
  const write = canvas3d.setProps.bind(canvas3d);
  let page: HelperOnPage = { raise: NoRaise, scale: false, ground: 0xffffff };
  // what was asked for of each part, kept rather than counted back
  let axesY = axesOffset(drawn().camera.helper);
  let { axes, scale } = drawn().camera.helper;
  const placed = (helper: Helper): Helper => {
    const out = inkedHelper(raisedHelper(helper, page.raise), page.ground);
    return page.scale && out.scale ? { ...out, scale: Off } : out;
  };
  Object.defineProperty(canvas3d, 'props', {
    configurable: true,
    enumerable: true,
    get(): Canvas3DProps {
      const p = drawn();
      const asked = { ...withAxesAt(p.camera.helper, axesY), scale };
      if (asked.axes.name === 'on')
        asked.axes = { ...asked.axes, params: uninked(asked.axes.params, axes.params) } as Helper['axes'];
      return { ...p, camera: { ...p.camera, helper: asked } };
    },
  });
  canvas3d.setProps = (properties, doNotRequestDraw) => {
    const props: PartialCanvas3DProps | undefined =
      typeof properties === 'function' ? produce(canvas3d.props, properties as (p: Canvas3DProps) => void) : properties;
    const helper = props?.camera?.helper as Helper | undefined;
    if (!helper) return write(props, doNotRequestDraw);
    axesY = axesOffset(helper) ?? axesY;
    if (helper.axes) axes = helper.axes;
    if (helper.scale) scale = helper.scale;
    write({ ...props, camera: { ...props!.camera, helper: placed(helper) } }, doNotRequestDraw);
  };
  return (next) => {
    const { helper } = canvas3d.props.camera;
    page = next;
    write({ camera: { helper: placed(helper) } } as PartialCanvas3DProps);
  };
}
