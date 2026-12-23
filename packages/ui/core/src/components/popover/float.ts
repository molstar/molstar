/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What floats over the page (popover, the specification): in the top layer, placed by its anchor, following it, and
// ended with it. One for menus and their flyouts, tips, popovers, lists and the command menu under its button.

import {
  deepActiveElement,
  FocusableAncestor,
  getScope,
  observeResize,
  on,
  onCleanup,
  onRemoved,
  runInScope,
} from '../../dom/index.js';
import { followAnchor } from './follow.js';
import { EdgeRoom, type FloatAlign, type FloatBox, type FloatPlace, type FloatSide, placeFloat } from './place.js';

/** A point of the window (a pointer's), px. */
export interface FloatPoint {
  readonly x: number;
  readonly y: number;
}

/**
 * What a floating part is tied to: an element, a function that finds it (asked again when the one it gave left the
 * document: a row drawn anew has another button), or a point, which stays.
 */
export type FloatAnchor = Element | FloatPoint | (() => Element | undefined);

export interface FloatOptions {
  readonly anchor: FloatAnchor;
  /** The side it is on where it fits (default `below`), else the other. */
  readonly side?: FloatSide;
  /** Which edges line up: `start` (default; left, or right in right-to-left text; the top beside it), `center`, `end`. */
  readonly align?: FloatAlign;
  /** Its distance from the anchor, px (default 2). */
  readonly gap?: number;
  /** How far its aligned edge lies past the anchor's, outward, px (a menu's padding: its rows' icons under the button's). */
  readonly shift?: number;
  /** Beside this element, level with the anchor (a flyout beside its menu, a row's tip beside its panel). */
  readonly beside?: Element;
  /** Below or above, it takes this element's left edge and width. */
  readonly column?: Element;
  /** At least as wide as its anchor (below, above). */
  readonly widen?: boolean;
  /** The UI root its scale is read from (default: the anchor's). */
  readonly root?: Element;
  /**
   * The side and the place it takes, in place of the rule's own (a list over its field, one that keeps its side): called
   * at each placing with what the rule would be given.
   */
  readonly settle?: (ask: {
    anchor: FloatBox;
    bounds: FloatBox;
    gap: number;
    scale: number;
  }) => FloatSide | FloatPoint | undefined;
  /** It was placed. */
  readonly placed?: (at: FloatPlace) => void;
  /**
   * Its anchor is out of sight (scrolled out of the window or of its scroller, not drawn, or by a floating part that is
   * itself), or back. Default: not drawn meanwhile (`data-float-away`), the focus and what was typed kept in it.
   */
  readonly away?: (away: boolean) => void;
  /** Its anchor, or its UI, left the document: whoever opened it closes it. */
  gone(): void;
}

export interface FloatHandle {
  /** Places it now (its content changed under it). */
  place(): void;
  readonly at: FloatPlace | undefined;
}

/**
 * The UI root `el` is in: its nearest `.msui-root`, in its own document or shadow root first; none outside any. A
 * floating part is put in it, so its tokens, its theme and its reset hold.
 */
export function uiRootOf(el: Element | null | undefined): HTMLElement | undefined {
  for (let n: Element | null | undefined = el; n; n = (n.getRootNode() as Partial<ShadowRoot>).host) {
    const root = n.closest<HTMLElement>('.msui-root');
    if (root) return root;
    // in a shadow root the styles are its own: a root outside it draws nothing in it
    if ((n.getRootNode() as Partial<ShadowRoot>).host) return undefined;
  }
  return undefined;
}

/**
 * Where what floats from `el` is put: its UI root, or for one outside any a root made for it, in the document's body or
 * the shadow root `el` is in, with the theme around it, taken away by `end`. Why made: outside a root there is no reset
 * and there are no tokens, and a menu drew as the browser's buttons.
 */
export function floatMount(el: Element): { readonly mount: HTMLElement; end(): void } {
  const root = uiRootOf(el);
  if (root) return { mount: root, end() {} };
  const made = el.ownerDocument.createElement('div');
  made.className = 'msui-root';
  made.style.display = 'contents';
  const theme = themeOf(el);
  if (theme) made.setAttribute('data-msui-theme', theme);
  const tree = el.getRootNode();
  ((tree as Partial<ShadowRoot>).host ? (tree as ShadowRoot) : el.ownerDocument.body).append(made);
  return { mount: made, end: () => made.remove() };
}

/** The theme `el` is in (`data-msui-theme`), across shadow roots. */
export function themeOf(el: Element | undefined): string | undefined {
  for (let n = el; n; n = (n.getRootNode() as Partial<ShadowRoot>).host) {
    const theme = n.closest('[data-msui-theme]')?.getAttribute('data-msui-theme');
    if (theme != null) return theme;
  }
  return undefined;
}

/** The page's zoom an element is laid out at (the CSS `zoom` around it); 1 where the browser does not say. */
const zoomOf = (el: Element) => (el as { currentCSSZoom?: number }).currentCSSZoom || 1;

/**
 * The scale `el` is drawn at: its box's width over its layout width, a transform's (a root shown scaled to fit a frame)
 * times the page's zoom. 1 where it has no box, or within a thousandth of 1.
 */
export function scaleOf(el: HTMLElement): number {
  const layout = el.offsetWidth;
  const box = el.getBoundingClientRect().width;
  const s = layout > 0 && box > 0 ? box / layout : 1;
  return Math.abs(s - 1) < 0.001 ? 1 : s;
}

const boxOf = (el: Element): FloatBox => el.getBoundingClientRect();

/**
 * What clips `el`: the scrollers and clipped boxes around it that it lies in now (`all`: or is scrolled out of), up to
 * one placed by the window.
 */
function clippersOf(el: Element, all = false): Element[] {
  const clips: Element[] = [];
  const view = el.ownerDocument.defaultView;
  const at = el.getBoundingClientRect();
  if (!view || (!at.width && !at.height)) return clips;
  let n: Element | null | undefined = el;
  while (n) {
    if (view.getComputedStyle(n).position === 'fixed') break;
    n = n.parentElement ?? (n.getRootNode() as Partial<ShadowRoot>).host;
    if (!n || n === n.ownerDocument.body || n === n.ownerDocument.documentElement) break;
    const s = view.getComputedStyle(n);
    if (/auto|scroll|hidden|clip/.test(`${s.overflowX} ${s.overflowY}`) && (all || !outside(at, boxOf(n))))
      clips.push(n);
  }
  return clips;
}

const outside = (a: FloatBox, b: FloatBox) =>
  a.bottom <= b.top || a.top >= b.bottom || a.right <= b.left || a.left >= b.right;

/** Whether `el` is drawn nowhere a person sees: scrolled out of a scroller around it, or out of the window. */
export function outOfSight(el: Element): boolean {
  const a = boxOf(el);
  const view = el.ownerDocument.defaultView;
  if (!view || (a.right <= a.left && a.bottom <= a.top)) return false;
  const window = { left: 0, top: 0, right: view.innerWidth, bottom: view.innerHeight };
  return outside(a, window) || clippersOf(el, true).some((c) => outside(a, boxOf(c)));
}

/** Marks a floating part whose anchor is out of sight: not drawn, takes no press. */
const Away = 'data-float-away';

/** The floating parts whose anchor is in another, by that one: placed again as it is (a flyout by a row of its menu). */
const hanging = new WeakMap<Element, Set<() => void>>();

const isPoint = (a: FloatAnchor): a is FloatPoint => typeof a === 'object' && !('nodeType' in a);

/**
 * Floats `el`, in the document already, from the current scope: shown in the top layer (a manual popover: no panel's
 * clipping, transform or stacking holds it), placed by its anchor, again as the anchor moves, as either is resized and
 * as the window is; not drawn while its anchor is out of sight; `gone` told once when the anchor or its UI leaves the
 * document, or at once where there is none in it.
 */
export function float(el: HTMLElement, options: FloatOptions): FloatHandle {
  const { side = 'below', gap = 2, shift = 0, beside, column, root } = options;
  const point = isPoint(options.anchor) ? options.anchor : undefined;
  const find = typeof options.anchor === 'function' ? options.anchor : undefined;
  let anchor = point ? undefined : (find?.() ?? (find ? undefined : (options.anchor as Element)));
  if (el.getAttribute('popover') !== 'manual') el.setAttribute('popover', 'manual');
  if (!point && !anchor?.isConnected) {
    options.gone();
    return { place() {}, at: undefined };
  }
  const view = el.ownerDocument.defaultView ?? window;
  const upright = side === 'below' || side === 'above';
  const from = root ?? anchor ?? el;
  const align = options.align ?? 'start';
  // a point has no edges to line up with: what opens at it opens past it, to the right
  const mirrored = upright && !point && align !== 'center' && view.getComputedStyle(from).direction === 'rtl';
  const taken: FloatAlign = mirrored ? (align === 'start' ? 'end' : 'start') : align;
  let clips = anchor ? clippersOf(anchor) : [];
  let at: FloatPlace | undefined;
  const scope = getScope()!;
  let ended = false;
  let isAway = false;
  // what is written last, so nothing is written again, and no layout forced, by a scroll
  const written = { width: -1, height: -1, scale: '', min: -1, column: -1, place: '' };
  const away = (now: boolean) => {
    if (now === isAway) return;
    isAway = now;
    if (options.away) return options.away(now);
    // clipped, not `hidden`: what has the focus keeps it, as a field scrolled out of its panel does (popover §3)
    el.toggleAttribute(Away, now);
    el.style.clipPath = now ? 'inset(50%)' : '';
    hung();
  };
  const hung = () => {
    for (const again of [...(hanging.get(el) ?? [])]) again();
  };
  // it had a box: with none now its anchor is not drawn (`display: none`), and where it is, unknown
  let drawn = false;

  const place = () => {
    if (ended || !el.isConnected || (anchor && !anchor.isConnected)) return;
    const a: FloatBox = point ? { left: point.x, right: point.x, top: point.y, bottom: point.y } : boxOf(anchor!);
    if (!point) {
      const box = a.right > a.left || a.bottom > a.top;
      if (!box && (drawn || anchor!.checkVisibility?.() === false)) return away(true);
      drawn ||= box;
    }
    // drawn at its UI's scale, from its corner: a size given is as laid out, `scale` times that on screen
    const ui = root ?? uiRootOf(anchor ?? el);
    const scale = ui ? scaleOf(ui as HTMLElement) : 1;
    const zoom = zoomOf(el);
    const bounds: FloatBox = { left: 0, top: 0, right: view.innerWidth, bottom: view.innerHeight };
    const col = upright && column?.isConnected ? boxOf(column) : undefined;
    const width = (bounds.right - 2 * EdgeRoom) / scale;
    const height = (bounds.bottom - 2 * EdgeRoom) / scale;
    if (width !== written.width) el.style.setProperty('--msui-float-width', `${(written.width = width)}px`);
    if (height !== written.height) el.style.setProperty('--msui-float-height', `${(written.height = height)}px`);
    if (col) {
      const w = col.right - col.left;
      if (w !== written.column) el.style.width = `${(written.column = w) / scale}px`;
    } else if (options.widen && upright) {
      const w = a.right - a.left;
      if (w !== written.min) el.style.minWidth = `${(written.min = w) / scale}px`;
    }
    const edge = beside?.isConnected ? boxOf(beside) : (col ?? undefined);
    const box: FloatBox = edge ? { left: edge.left, right: edge.right, top: a.top, bottom: a.bottom } : a;
    const by = scale / zoom;
    const own = Math.abs(by - 1) < 0.001 ? '' : ` scale(${by})`;
    // before anything in it is measured
    if (own !== written.scale) {
      written.place = '';
      el.style.transform = (written.scale = own).trim();
    }
    const settled = options.settle?.({ anchor: box, bounds, gap, scale });
    const ask = {
      anchor: box,
      bounds,
      width: el.offsetWidth * scale,
      height: el.offsetHeight * scale,
      side,
      align: col ? ('start' as const) : taken,
      gap,
      shift: col ? 0 : shift,
    };
    const next = placeFloat(ask, typeof settled === 'string' ? settled : undefined);
    let { x, y } = next;
    if (typeof settled === 'object') {
      x = Math.max(EdgeRoom, Math.min(settled.x, bounds.right - EdgeRoom - ask.width));
      y = Math.max(EdgeRoom, Math.min(settled.y, bounds.bottom - EdgeRoom - ask.height));
    }
    at = { ...next, x, y };
    const name = typeof settled === 'object' ? 'over' : at.side;
    if (el.dataset.side !== name) el.dataset.side = name;
    const to = `translate(${Math.round(x / zoom)}px, ${Math.round(y / zoom)}px)${own}`;
    const moved = to !== written.place;
    if (moved) el.style.transform = written.place = to;
    // a box with no size (an anchor not laid out) says nothing of where it is
    away(
      !point &&
        (a.right > a.left || a.bottom > a.top) &&
        (outside(a, bounds) || clips.some((c) => outside(a, boxOf(c))) || !!anchor!.closest(`[${Away}]`)),
    );
    options.placed?.(at);
    if (moved) hung();
  };

  // what the anchor was in, to give the focus to what is left of it
  const around: Element[] = [];
  for (let n: Element | null | undefined = anchor?.parentElement; n; n = n.parentElement) around.push(n);
  const end = () => {
    if (ended) return;
    ended = true;
    const doc = el.ownerDocument;
    const before = deepActiveElement(doc);
    options.gone();
    // closed with the focus in it, and what it would go back to is gone too
    if (!before || before.isConnected || deepActiveElement(doc)) return;
    around
      .find((n) => n.isConnected)
      ?.closest<HTMLElement>(FocusableAncestor)
      ?.focus({ preventScroll: true });
  };
  const follow = (to: Element) =>
    followAnchor(to, {
      moved: place,
      gone: () => {
        const next = find?.();
        if (!next?.isConnected || !el.isConnected) return end();
        anchor = next;
        clips = clippersOf(next);
        runInScope(scope, () => follow(next));
        place();
      },
    });

  // ended out of sight, `el` may be floated again: nothing hides it then (popover §3)
  onCleanup(() => {
    if (!isAway || options.away) return;
    el.removeAttribute(Away);
    el.style.clipPath = '';
  });
  el.style.transformOrigin = '0 0';
  if (el.isConnected) el.showPopover?.();
  place();
  if (anchor) follow(anchor);
  const under = anchor?.closest('[popover]');
  if (under) {
    if (!hanging.has(under)) hanging.set(under, new Set());
    hanging.get(under)!.add(place);
    onCleanup(() => hanging.get(under)?.delete(place));
  }
  onRemoved(el, end);
  on(view, 'resize', place);
  // its content grew (a submenu's rows, a reason), or its column was resized
  const resized = observeResize(el, place);
  if (beside) resized?.observe(beside);
  if (column) resized?.observe(column);
  return {
    place,
    get at() {
      return at;
    },
  };
}
