/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Windows (shell §2, Window geometry): views in windows over the main area, as a part (shell §2.2). A window is a value
// of the layout (`ShellLayout.windows`); here is where one opens, that it stays inside the main area, and the rectangle
// a view had. DOM-free; the view draws them (`windows-view.tsx`).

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
import type { PartHost, PartModel, ShellPart } from './shell-part.js';
import { type ShellMode, type ShellViewDef, UnmeasuredArea, type WindowCorners } from './shell-types.js';

type Area = { readonly width: number; readonly height: number };

/** What a new window's rectangle reads of the model. */
export interface WindowHost {
  readonly area: { readonly width: number; readonly height: number };
  readonly lastRects: ReadonlyMap<ViewRef, Rect>;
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
 * A new window's rectangle (shell §2, window geometry): its last this session, else beside `anchorRect`, else
 * cascaded; embedded at 0.8 of its size; at least its `minSize` (`fitWindows` keeps it so).
 */
export function newWindowRect(
  host: WindowHost,
  ref: ViewRef,
  def: ShellViewDef,
  anchorRect?: Rect,
  corners?: WindowCorners,
): Rect {
  const area = host.area.width ? host.area : UnmeasuredArea;
  const last = def.remember === false ? undefined : (host.lastRects.get(ref) ?? host.layout.places?.[ref]);
  if (last) return clampRect(last, area);
  const size = def.size ?? DefaultWindowSize;
  const k = host.mode === 'embedded' ? 0.8 : 1;
  const min = def.minSize;
  const scaled = {
    width: Math.max(Math.round(size.width * k), min?.width ?? 0),
    height: Math.max(Math.round(size.height * k), min?.height ?? 0),
  };
  const existing = stacked(host.layout).map((w) => w.rect);
  if (corners && !anchorRect) {
    const free = freeCorner(area, scaled, [...corners.occupied(), ...existing], corners);
    if (free) return free;
  }
  return placeWindow(scaled, area, existing, anchorRect);
}

/** The windows' model as the shell has it (`windows`). */
export interface WindowsModel extends PartModel {
  /** Where a view popped out opens in `l` (`newWindowRect`: at a free corner when the app gives them). */
  rect(l: ShellLayout, ref: ViewRef, def: ShellViewDef, anchorRect?: Rect): Rect;
  /** A view leaves its window: the rectangle it has in `l` kept for its next. */
  keep(ref: ViewRef, l: ShellLayout): void;
  /** The rectangles kept this session forgotten (a reset). */
  forget(): void;
}

/** Windows over the main area (shell §2, Window geometry) as a part (shell §2.2): `float`, the home `float`. */
export function windows(): ShellPart {
  return {
    id: 'windows',
    model({ shell, options }: PartHost): WindowsModel {
      /** Each view's last window rectangle this session (a window closed and opened again comes back there). */
      const last = new Map<ViewRef, Rect>();
      const host = (layout: ShellLayout): WindowHost => ({
        area: shell.area.value,
        lastRects: last,
        mode: shell.mode.value,
        layout,
      });
      return {
        fit: (l) => fitWindows(l, shell.area.value, (r) => shell.view(r)?.minSize),
        homes: {
          float: {
            place: (l, ref, def, o) =>
              moveView(l, ref, { kind: 'float', rect: newWindowRect(host(l), ref, def, o.anchorRect) }),
          },
        },
        // the window rectangles of the views that remember (`places`): the open windows' and the session's last ones
        saved(l) {
          const places: Record<ViewRef, Rect> = { ...l.places };
          for (const [ref, rect] of last) if (shell.view(ref)?.remember !== false) places[ref] = rect;
          for (const w of l.windows) for (const ref of w.group.views) places[ref] = w.rect;
          for (const ref of Object.keys(places)) if (shell.view(ref)?.remember === false) delete places[ref];
          return Object.keys(places).length ? { ...l, places } : l;
        },
        rect: (l, ref, def, anchorRect) => newWindowRect(host(l), ref, def, anchorRect, options.windowCorners),
        keep(ref, l) {
          const w = findView(l, ref)?.window;
          if (w) last.set(ref, w.rect);
        },
        forget: () => last.clear(),
      };
    },
  };
}
