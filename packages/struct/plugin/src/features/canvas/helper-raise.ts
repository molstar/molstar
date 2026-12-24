/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The camera's helper drawn further up on a view's canvas (plugin › Canvas › Look and device): the canvas draws it
// raised, and its props never say so. What reads them (a snapshot, a session, an image) has the helper as it was asked
// for, and what writes them (a reset, a snapshot, an animation's frame) keeps the raise.

import { produce } from '@molstar/core/util/produce';
import type { Canvas3D, Canvas3DProps, PartialCanvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import { helperOffsets, type HelperRaise, NoRaise, raisedHelper, withOffsets } from './helper-place.js';

type Helper = Canvas3DProps['camera']['helper'];

/** The raise of each canvas that ever had one. */
const Raised = new WeakMap<Canvas3D, (raise: HelperRaise) => void>();

/**
 * Draws the helper of `canvas3d` `raise` further up from its bottom edge: nothing but the helper's place is written, so
 * what turns the canvas (a scene's own spin) goes on.
 */
export function raiseHelper(canvas3d: Canvas3D, raise: HelperRaise): void {
  let set = Raised.get(canvas3d);
  if (!set) {
    if (raise.left === 0 && raise.middle === 0 && raise.right === 0) return;
    Raised.set(canvas3d, (set = raisable(canvas3d)));
  }
  set(raise);
}

function raisable(canvas3d: Canvas3D): (raise: HelperRaise) => void {
  const own = Object.getOwnPropertyDescriptor(canvas3d, 'props')!;
  const drawn = (): Canvas3DProps => (own.get ? own.get.call(canvas3d) : own.value);
  const write = canvas3d.setProps.bind(canvas3d);
  let raise = NoRaise;
  // where each part was asked for, kept rather than counted back
  let asked = helperOffsets(drawn().camera.helper);
  Object.defineProperty(canvas3d, 'props', {
    configurable: true,
    enumerable: true,
    get(): Canvas3DProps {
      const p = drawn();
      return { ...p, camera: { ...p.camera, helper: withOffsets(p.camera.helper, asked) } };
    },
  });
  canvas3d.setProps = (properties, doNotRequestDraw) => {
    const props: PartialCanvas3DProps | undefined =
      typeof properties === 'function' ? produce(canvas3d.props, properties as (p: Canvas3DProps) => void) : properties;
    const helper = props?.camera?.helper as Helper | undefined;
    if (!helper) return write(props, doNotRequestDraw);
    asked = { ...asked, ...helperOffsets(helper) };
    write({ ...props, camera: { ...props!.camera, helper: raisedHelper(helper, raise) } }, doNotRequestDraw);
  };
  return (next) => {
    const { helper } = canvas3d.props.camera;
    raise = next;
    write({ camera: { helper: raisedHelper(helper, raise) } } as PartialCanvas3DProps);
  };
}
