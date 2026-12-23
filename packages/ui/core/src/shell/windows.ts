/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Windows (shell §2, Window geometry): views in windows over the main area, as a part (shell §2.2). A window is a value
// of the layout (`ShellLayout.windows`); here is where one opens and that it stays inside the main area. DOM-free; the view draws them (`windows-view.tsx`).

import {
  clampRect,
  DefaultWindowSize,
  findView,
  freeCorner,
  moveView,
  placeWindow,
  type Rect,
  setWindowRect,
  type ShellLayout,
  stacked,
  type ViewRef,
} from './layout.js';
import type { PartHost, PartModel } from './shell-part.js';
import { type ShellMode, type ShellViewDef, UnmeasuredArea, type WindowCorners } from './shell-types.js';

type Area = { readonly width: number; readonly height: number };

/** What a new window's rectangle reads of the model. */
export interface WindowHost {
  readonly area: { readonly width: number; readonly height: number };
  /** The free rectangle: a new window's corners are its. */
  readonly free: Rect;
  readonly mode: ShellMode;
  readonly layout: ShellLayout;
}

/**
 * The windows as a layout write leaves them (shell §2): each at least its views' least size (`minSize`), inside the
 * main area when it is measured. The same layout when every window is.
 */
export function fitWindows(
  l: ShellLayout,
  area: Area,
  minSizeOf: (ref: ViewRef) => { readonly width: number; readonly height: number } | undefined,
): ShellLayout {
  let next = l;
  for (const w of l.windows) {
    let { width, height } = w.rect;
    for (const v of w.group.views) {
      const min = minSizeOf(v);
      if (min) {
        width = Math.max(width, min.width);
        height = Math.max(height, min.height);
      }
    }
    let r: Rect = width === w.rect.width && height === w.rect.height ? w.rect : { ...w.rect, width, height };
    if (area.width && area.height) r = clampRect(r, area);
    const same = r.x === w.rect.x && r.y === w.rect.y && r.width === w.rect.width && r.height === w.rect.height;
    if (!same) next = setWindowRect(next, w.group.id, r);
  }
  return next;
}

/**
 * A new window's rectangle (shell §2, window geometry): the one it was left at (`places`), else beside `anchorRect`, else
 * at a free corner of the free rectangle when the app says what is taken (`corners`), else cascaded in it; embedded at 0.8 of its size; at least its `minSize` (`fitWindows` keeps it so).
 */
export function newWindowRect(
  host: WindowHost,
  ref: ViewRef,
  def: ShellViewDef,
  anchorRect?: Rect,
  corners?: WindowCorners,
): Rect {
  const area = host.area.width ? host.area : UnmeasuredArea;
  const last =
    findView(host.layout, ref)?.window?.rect ?? (def.remember === false ? undefined : host.layout.places?.[ref]?.rect);
  if (last) return clampRect(last, area);
  const size = def.size ?? DefaultWindowSize;
  const k = host.mode === 'embedded' ? 0.8 : 1;
  const min = def.minSize;
  const scaled = {
    width: Math.max(Math.round(size.width * k), min?.width ?? 0),
    height: Math.max(Math.round(size.height * k), min?.height ?? 0),
  };
  // a window whose views are all hidden is not there to be seen
  const { hidden } = host.layout;
  const existing = stacked(host.layout)
    .filter((w) => w.group.views.some((v) => !hidden.includes(v)))
    .map((w) => w.rect);
  if (corners && !anchorRect) {
    const free = freeCorner(area, scaled, [...corners.occupied(), ...existing], {
      inset: corners.inset,
      within: host.free,
    });
    if (free) return free;
  }
  return placeWindow(scaled, area, existing, anchorRect, host.free);
}

/** The windows' model as the shell has it (`windowsModel`). */
export interface WindowsModel extends PartModel {
  /** Where a view popped out opens in `l` (`newWindowRect`). */
  rect(l: ShellLayout, ref: ViewRef, def: ShellViewDef, anchorRect?: Rect): Rect;
}

/** The windows' part's model (shell §2.2): `float`, the home `float`. */
export function windowsModel({ shell, options }: PartHost): WindowsModel {
  const rect = (layout: ShellLayout, ref: ViewRef, def: ShellViewDef, anchorRect?: Rect) =>
    newWindowRect(
      { area: shell.area.value, free: shell.free.value, mode: shell.mode.value, layout },
      ref,
      def,
      anchorRect,
      options.windowCorners,
    );
  return {
    fit: (l) => fitWindows(l, shell.area.value, (r) => shell.view(r)?.minSize),
    homes: {
      float: { place: (l, ref, def, o) => moveView(l, ref, { kind: 'float', rect: rect(l, ref, def, o.anchorRect) }) },
    },
    rect,
  };
}
