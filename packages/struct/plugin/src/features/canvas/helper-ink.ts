/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The inks of the camera's helper on what is behind the picture (plugin › Canvas › Look and device): the engine's half
// transparent axes and its grey scale are read on a light background only. A color the person or a spec set is kept.

import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CameraHelperParams, type CameraHelperProps } from '@molstar/graphics/canvas3d/helper/camera-helper';

type Params = Record<string, unknown>;

/** The axes on a dark background. */
const AxesOnDark = { colorX: 0xff7070, colorY: 0x70e070, colorZ: 0x8aa4ff, alpha: 0.8 };

/** The helper's inks on `ground`: the scale's 3:1 at least, a soft grey while it can be; the axes lighter on a dark one. */
export function inkOn(ground: number): { readonly axes: Params; readonly scale: Params } {
  const on = (ink: number) => Color.contrast(Color(ink), Color(ground));
  const dark = on(0xffffff) > on(0x000000);
  const [soft, full] = dark ? [0xb0b0b0, 0xffffff] : [0x606060, 0x000000];
  return {
    axes: dark ? AxesOnDark : {},
    scale: { color: on(soft) >= 3 ? soft : full, labelOutlineColor: ground },
  };
}

type Part = 'axes' | 'scale';
const Defaults = PD.getDefaultValues(CameraHelperParams) as Record<Part, { params: Params }>;

/** `helper` as drawn on `ground`: the colors nobody set (the engine's own) in its inks. */
export function inkedHelper<T extends Partial<CameraHelperProps>>(helper: T, ground: number): T {
  const ink = inkOn(ground);
  const part = (name: Part) => {
    const p = helper[name] as { name: string; params: Params } | undefined;
    if (p?.name !== 'on') return p;
    const unset = Object.entries(ink[name]).filter(([k]) => p.params[k] === Defaults[name].params[k]);
    return unset.length ? { ...p, params: { ...p.params, ...Object.fromEntries(unset) } } : p;
  };
  return { ...helper, ...(helper.axes && { axes: part('axes') }), ...(helper.scale && { scale: part('scale') }) };
}

/** The axes' params with the colors they were `asked` for in place of the inks drawn. */
export const uninked = (drawn: Params, asked: Params): Params => ({
  ...drawn,
  ...Object.fromEntries(Object.keys(AxesOnDark).flatMap((k) => (k in asked ? [[k, asked[k]]] : []))),
});
