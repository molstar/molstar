/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The drag's overlay (shell §3.10, docking L4 What shows): the outlines and the guides made once at a drag's start, the
// preview, its pill and the ghost made once with the shell. A frame runs the hit test and writes only what changed: the
// ghost's transform, and the guides, the preview and the pill when the target under the pointer changes. Nothing in the
// layout moves before the drop.

import { classes } from './_generated/dock.module.css.js';
import { compassAt, type DockPictogram, type DockZone, GuideGapPx, GuidePx, hitZone } from './dock-targets.js';
import type { Rect } from './layout.js';

/** The overlay's elements, made once (`DockDrag`). */
export interface DockOverlayParts {
  readonly root: HTMLElement;
  readonly marks: HTMLElement;
  readonly preview: HTMLElement;
  readonly pill: HTMLElement;
  readonly ghost: HTMLElement;
}

/** What a drag shows (`DockOverlay.begin`). */
export interface DockOverlayOptions {
  readonly zones: readonly DockZone[];
  /** The overlay's own place (client px): every box is drawn relative to it. */
  readonly origin: { readonly x: number; readonly y: number };
  /** The overlay's width (px): a pill near its edge is kept inside it. */
  readonly width?: number;
  /** Where a drop can go at all: outlined from the start. */
  readonly outlines: readonly Rect[];
  /** The main area (client px): a window at the pointer stays in it. */
  readonly main: Rect;
  /** A window's size, for a drop that floats. */
  readonly windowSize: { readonly width: number; readonly height: number };
  /** The words for a window at the pointer. */
  readonly windowLabel: string;
  /**
   * The canvas under the main area (stage §2): its box (client px), its ink (`data-msui-theme`), and what covers it (the
   * windows). A guide over it takes its ink (docking Defaults); undefined: no stage, the surface's ink everywhere.
   */
  readonly canvas?: { readonly box: Rect; readonly theme: string; readonly covers: readonly Rect[] };
  /** A window's header drag (docking L4): guides only, no ghost, nothing floats. */
  readonly guidesOnly?: boolean;
  /** A drop outside every zone floats a window there (`ShellOptions.dropOutside: 'float'`). */
  readonly floatOutside?: boolean;
  /**
   * Move to's preview (docking L5): no outlines, no guides, no ghost, and no pointer taken; `preview` shows one zone's
   * result and label, as a drag over it would.
   */
  readonly quiet?: boolean;
}

/** `${n}px` for whole pixels, made once each: a frame's write allocates no string. */
const PxCached = 8192;
const PxStrings: (string | undefined)[] = [];
const NegPxStrings: (string | undefined)[] = [];
function px(v: number): string {
  const n = Math.round(v);
  if (n <= -PxCached || n >= PxCached) return `${n}px`;
  const cache = n < 0 ? NegPxStrings : PxStrings;
  const k = n < 0 ? -n : n;
  let s = cache[k];
  if (s === undefined) cache[k] = s = `${n}px`;
  return s;
}

/**
 * A window dragged by its header (docking L4), moved by a transform while the drag lasts: its offset from where it was
 * in `--msui-dock-wx/wy` (`data-msui-dock-moving`, `dock.module.css`), the layout written once at the drop. `rect` is
 * where it is now (the main area's px), written in place. A frame allocates nothing.
 */
export class DockWindowMove {
  #el: HTMLElement | undefined;
  #start: Rect = { x: 0, y: 0, width: 0, height: 0 };
  #dx = 0;
  #dy = 0;
  #mx = 0;
  #my = 0;
  #mw = 0;
  #mh = 0;
  readonly rect = { x: 0, y: 0, width: 0, height: 0 };

  /**
   * `start` its rectangle; (dx, dy) the press's offset in it; `main` the main area (client px); `area` the size the
   * layout keeps windows in (`ShellModel.area`; 0 before it is measured: no clamp, as `fitWindows`).
   */
  begin(
    el: HTMLElement,
    start: Rect,
    dx: number,
    dy: number,
    main: Rect,
    area: { readonly width: number; readonly height: number },
  ): void {
    this.end();
    this.#el = el;
    this.#start = start;
    this.#dx = dx;
    this.#dy = dy;
    this.#mx = main.x;
    this.#my = main.y;
    this.#mw = area.width;
    this.#mh = area.height;
    this.rect.x = start.x;
    this.rect.y = start.y;
    this.rect.width = start.width;
    this.rect.height = start.height;
    el.setAttribute('data-msui-dock-moving', '');
  }

  /** The pointer at (x, y) (client px): the window follows, its offset kept. */
  frame(x: number, y: number): void {
    const el = this.#el;
    if (!el) return;
    const r = this.rect;
    // Kept in the main area as the layout keeps it (`clampRect`): the drop's write lands where it shows.
    r.x = Math.round(x - this.#dx - this.#mx);
    r.y = Math.round(y - this.#dy - this.#my);
    if (this.#mw > 0 && this.#mh > 0) {
      r.x = Math.min(Math.max(0, r.x), Math.max(0, this.#mw - r.width));
      r.y = Math.min(Math.max(0, r.y), Math.max(0, this.#mh - r.height));
    }
    el.style.setProperty('--msui-dock-wx', px(r.x - this.#start.x));
    el.style.setProperty('--msui-dock-wy', px(r.y - this.#start.y));
  }

  /** Whether it moved from where it was. */
  get moved(): boolean {
    return !!this.#el && (this.rect.x !== this.#start.x || this.rect.y !== this.#start.y);
  }

  /** The transform gone (the layout's place shows: the drop's write, or where it was). */
  end(): void {
    const el = this.#el;
    this.#el = undefined;
    if (!el) return;
    el.removeAttribute('data-msui-dock-moving');
    el.style.removeProperty('--msui-dock-wx');
    el.style.removeProperty('--msui-dock-wy');
  }
}

/** Half a pill's room (px): a box's centre closer than this to the overlay's edge aligns its pill with that edge. */
const PillRoomPx = 120;
/** A pill's height, and the room a char takes, where it is not laid out (px: the `xs` line and its 2 px padding). */
const PillHeightPx = 20;
const PillCharPx = 7;
/** A pill's gap to a guide it moves clear of (px). */
const PillGapPx = 4;

const centreIn = (g: Rect, r: Rect) => {
  const x = g.x + g.width / 2;
  const y = g.y + g.height / 2;
  return x >= r.x && x < r.x + r.width && y >= r.y && y < r.y + r.height;
};

function setFlag(el: Element, attr: string, on: boolean): void {
  if (on) el.setAttribute(attr, '');
  else el.removeAttribute(attr);
}

/**
 * The overlay of one drag at a time: `begin` builds what shows for the whole drag, `frame` follows the pointer, `end`
 * clears it. `current` is the zone under the pointer (`-1` none; `zones.length` a window at the pointer, `float`).
 */
export class DockOverlay {
  readonly #parts: DockOverlayParts;
  #o: DockOverlayOptions | undefined;
  /** Each zone's guide element, by the zone's index. */
  #guides: (HTMLElement | undefined)[] = [];
  /** A refused zone's pill text, made once with the zones (a frame builds no string). */
  #pills: (string | undefined)[] = [];
  #current = -1;
  /** The window-at-the-pointer zone (its refusal is a drop outside every zone's), or -1. */
  #outside = -1;
  /** The guide lit (its zone's index), or -1. */
  #lit = -1;
  /** The compass shown (`null`: none yet, so the first frame writes it). */
  #owner: string | undefined | null = null;
  /**
   * The pill over a box (client px): centred on it, or near the overlay's edge aligned with the box's own edge, so it is
   * never cut (the rail's slot at the shell's right edge).
   */
  #pillX(x: number, width: number): number {
    const o = this.#o!;
    const pill = this.#parts.pill;
    const left = x - o.origin.x;
    const centre = left + width / 2;
    const end = o.width !== undefined && centre > o.width - PillRoomPx;
    const start = !end && centre < PillRoomPx;
    pill.setAttribute('data-anchor', end ? 'end' : start ? 'start' : 'centre');
    const at = end ? Math.min(left + width, o.width! - 4) : start ? Math.max(left, 4) : centre;
    pill.style.left = px(at);
    // Its left edge (client px), for `#pillTop`.
    const w = this.#pillWidth;
    // Whole pixels: a small integer passes between methods without a heap number.
    return Math.round(o.origin.x + (end ? at - w : start ? at : at - w / 2));
  }

  /** The pill's width now (laid out: read once per target; else from its text's length). */
  #pillWidth = 0;
  #pillHeight = PillHeightPx;
  #measurePill(chars: number): void {
    const pill = this.#parts.pill;
    // Its text's length passed in: reading `textContent` back would make a string.
    this.#pillWidth = pill.offsetWidth || 16 + PillCharPx * chars;
    this.#pillHeight = pill.offsetHeight || PillHeightPx;
  }

  /**
   * The pill's top (client px) from `top`, moved clear of every guide that shows (docking L4: the label never covers a
   * guide): past each guide in its way, `dir` first (1 down, -1 up), within `min`–`max`; the other way when that runs
   * out. Allocation-free: a loop over the guides.
   */
  #pillTop(left: number, top: number, dir: 1 | -1, min: number, max: number): number {
    for (let pass = 0; pass < 2; pass++) {
      const d = pass === 0 ? dir : -dir;
      let y = top;
      for (let n = 0; n <= this.#guides.length; n++) {
        const g = this.#blocking(left, y);
        if (!g) return y;
        y = Math.round(d > 0 ? g.y + g.height + PillGapPx : g.y - this.#pillHeight - PillGapPx);
        if (y < min || y > max) break;
      }
    }
    return top;
  }

  /** The first guide that shows under a pill at (left, top), or undefined. */
  #blocking(left: number, top: number): Rect | undefined {
    const zones = this.#o!.zones;
    const w = this.#pillWidth;
    const h = this.#pillHeight;
    for (let k = 0; k < zones.length; k++) {
      const el = this.#guides[k];
      const g = zones[k].guide;
      if (!el || el.hidden || !g) continue;
      if (left < g.x + g.width && left + w > g.x && top < g.y + g.height && top + h > g.y) return g;
    }
    return undefined;
  }

  /** A window at the pointer: its rectangle (client px), written in place. */
  readonly float = { x: 0, y: 0, width: 0, height: 0 };

  constructor(parts: DockOverlayParts) {
    this.#parts = parts;
  }

  /** The zone under the pointer at the last frame (`zones.length`: a window at the pointer; `-1`: none). */
  get current(): number {
    return this.#current;
  }

  get zone(): DockZone | undefined {
    const o = this.#o;
    return o && this.#current >= 0 && this.#current < o.zones.length ? o.zones[this.#current] : undefined;
  }

  get floating(): boolean {
    return !!this.#o && this.#current === this.#o.zones.length;
  }

  begin(o: DockOverlayOptions): void {
    this.end();
    this.#o = o;
    const { root, marks, ghost } = this.#parts;
    const doc = root.ownerDocument;
    const els: HTMLElement[] = [];
    const place = (el: HTMLElement, r: Rect) => {
      el.style.left = px(r.x - o.origin.x);
      el.style.top = px(r.y - o.origin.y);
      el.style.width = px(r.width);
      el.style.height = px(r.height);
    };
    for (const r of o.quiet ? [] : o.outlines) {
      const el = doc.createElement('div');
      el.className = classes.outline;
      place(el, r);
      els.push(el);
    }
    this.#pills = o.zones.map((z) => (z.refused && z.reason ? `${z.label}: ${z.reason}` : undefined));
    this.#guides = o.zones.map((z) => {
      if (!z.guide || o.quiet) return undefined;
      const el = doc.createElement('div');
      el.className = classes.guide;
      place(el, z.guide);
      el.innerHTML = pictogram(z.pictogram);
      el.setAttribute('data-pictogram', z.pictogram ?? '');
      el.title = z.reason ? `${z.label}: ${z.reason}` : z.label;
      setFlag(el, 'data-refused', !!z.refused);
      // Over the canvas (not a window on it), the canvas's ink: the guide reads on what the app draws.
      const c = o.canvas;
      if (c && centreIn(z.guide, c.box) && !c.covers.some((r) => centreIn(z.guide!, r)))
        el.setAttribute('data-msui-theme', c.theme);
      // A compass's guides show over their group only.
      el.hidden = z.owner !== undefined;
      els.push(el);
      return el;
    });
    marks.replaceChildren(...els);
    this.#outside = o.zones.findIndex((z) => z.atPointer === true);
    ghost.hidden = !!o.guidesOnly || !!o.quiet;
    setFlag(root, 'data-preview', !!o.quiet);
    this.#current = -1;
    this.#lit = -1;
    this.#owner = null;
    root.hidden = false;
  }

  /**
   * Shows one zone's result and label (Move to's active row, docking L5), or nothing (`undefined`, a refused zone): the
   * drag's own preview, without a pointer. After `begin` with `quiet`.
   */
  preview(zone: DockZone | undefined): void {
    const o = this.#o;
    if (!o) return;
    const i = zone ? o.zones.indexOf(zone) : -1;
    if (i !== this.#current) this.#target(i, i);
  }

  /** The pointer at (x, y) (client px): the hit test, then what changed written. Allocation-free. */
  frame(x: number, y: number): number {
    const o = this.#o;
    if (!o) return -1;
    const zones = o.zones;
    let i = hitZone(zones, x, y, o.guidesOnly);
    // A window's drag: the content's Window is no target (the window itself is at the pointer).
    if (o.guidesOnly && i >= 0 && zones[i].atPointer) i = -1;
    const owner = compassAt(zones, x, y);
    // Outside every zone a window there (`floatOutside`), a zone as any other: refused where the window would be.
    const out = this.#outside;
    const refusedOutside =
      i < 0 && !o.guidesOnly && o.floatOutside === true && out >= 0 && zones[out].refused !== undefined;
    const floating =
      !o.guidesOnly && !refusedOutside && (i >= 0 ? zones[i].atPointer === true : o.floatOutside === true);
    const current = floating ? zones.length : refusedOutside ? out : i;
    if (owner !== this.#owner) {
      this.#owner = owner;
      for (let k = 0; k < zones.length; k++) {
        const el = this.#guides[k];
        const own = zones[k].owner;
        if (el && own !== undefined) el.hidden = own !== owner;
      }
    }
    if (current !== this.#current || (floating && i !== this.#lit)) this.#target(current, i);
    if (floating) this.#follow(x, y);
    if (!o.guidesOnly) {
      const ghost = this.#parts.ghost.style;
      ghost.setProperty('--msui-dock-x', px(x - o.origin.x));
      ghost.setProperty('--msui-dock-y', px(y - o.origin.y));
    }
    return current;
  }

  /** The target under the pointer changed: its guide lit, its preview and its pill (a refused one's reason). */
  #target(current: number, hit: number): void {
    const o = this.#o!;
    const zones = o.zones;
    // The guide lit: the target's own, or the content's Window for a window at the pointer over the content.
    const lit = current === zones.length ? hit : current;
    if (lit !== this.#lit) {
      if (this.#lit >= 0) this.#guides[this.#lit]?.removeAttribute('data-on');
      if (lit >= 0) this.#guides[lit]?.setAttribute('data-on', '');
      this.#lit = lit;
    }
    this.#current = current;
    const { root, preview, pill } = this.#parts;
    const z = current >= 0 && current < zones.length ? zones[current] : undefined;
    const floating = current === zones.length;
    const shown = floating || (!!z && !z.refused);
    const why = !!z?.refused && !!z.reason;
    const appearing = shown && preview.hidden;
    preview.hidden = !shown;
    pill.hidden = !shown && !why;
    setFlag(pill, 'data-refused', why);
    setFlag(root, 'data-refused', !!z?.refused);
    root.setAttribute(
      'data-zone',
      floating
        ? 'float'
        : z
          ? z.refused
            ? 'refused'
            : z.target.kind === 'place'
              ? z.target.placement
              : z.target.kind
          : 'none',
    );
    if (appearing) {
      // Placed at once: the motion is for moving between targets, not from a stale place.
      preview.style.transition = 'none';
      pill.style.transition = 'none';
    }
    if (z && shown) {
      const r = z.preview;
      const caret = z.target.kind === 'tab' && (r.width <= 2 || r.height <= 2);
      setFlag(preview, 'data-caret', caret);
      this.#place(preview, r.x, r.y, r.width, r.height);
      pill.textContent = z.label;
      this.#measurePill(z.label.length);
      const left = this.#pillX(r.x, r.width);
      // At the preview's top (a caret's: above it), clear of the guides: down inside the preview, else up.
      const top = Math.round(caret ? Math.max(o.origin.y, r.y - 26) : r.y + 6);
      const bottom = Math.round(caret ? r.y + r.height + 6 : r.y + r.height - this.#pillHeight - 6);
      const min = Math.round(Math.max(o.origin.y, r.y - 26));
      pill.style.top = px(this.#pillTop(left, top, 1, min, bottom) - o.origin.y);
    } else if (floating) {
      setFlag(preview, 'data-caret', false);
      pill.textContent = o.windowLabel;
      this.#measurePill(o.windowLabel.length);
    } else if (z && why) {
      // Above its guide (a compass's: above the compass), clear of the other guides and the ghost.
      const at = z.guide ?? z.preview;
      const lift = z.owner !== undefined ? GuidePx + GuideGapPx : 0;
      pill.textContent = this.#pills[current] ?? z.label;
      this.#measurePill(z.label.length + 2 + (z.reason?.length ?? 0));
      const left = this.#pillX(at.x, at.width);
      const top = Math.round(Math.max(o.origin.y, at.y - lift - 26));
      const max = Math.round(at.y + at.height + lift + 6);
      pill.style.top = px(this.#pillTop(left, top, -1, Math.round(o.origin.y), max) - o.origin.y);
    }
    if (appearing) {
      // One read, so the place is taken without the motion; then the motion back.
      void preview.offsetWidth;
      preview.style.transition = '';
      pill.style.transition = '';
    }
  }

  /** A window at the pointer (24 px left of it, 12 above), kept in the main area. */
  #follow(x: number, y: number): void {
    const o = this.#o!;
    const m = o.main;
    const f = this.float;
    f.width = Math.min(o.windowSize.width, m.width);
    f.height = Math.min(o.windowSize.height, m.height);
    f.x = Math.max(m.x, Math.min(m.x + m.width - f.width, x - 24));
    f.y = Math.max(m.y, Math.min(m.y + m.height - f.height, y - 12));
    this.#place(this.#parts.preview, f.x, f.y, f.width, f.height);
    const pill = this.#parts.pill.style;
    const cx = f.x + f.width / 2;
    pill.left = px(cx - o.origin.x);
    this.#parts.pill.setAttribute('data-anchor', 'centre');
    // At the window's top, clear of the guides (the one at the pointer among them): down inside it, else up.
    const top = this.#pillTop(
      Math.round(cx - this.#pillWidth / 2),
      Math.round(f.y + 6),
      1,
      Math.round(o.origin.y),
      Math.round(f.y + f.height - this.#pillHeight - 6),
    );
    pill.top = px(top - o.origin.y);
  }

  #place(el: HTMLElement, x: number, y: number, width: number, height: number): void {
    const o = this.#o!;
    el.style.left = px(x - o.origin.x);
    el.style.top = px(y - o.origin.y);
    el.style.width = px(width);
    el.style.height = px(height);
  }

  /** The drag is over: nothing shows. */
  end(): void {
    const { root, marks, preview, pill, ghost } = this.#parts;
    this.#o = undefined;
    this.#guides = [];
    this.#current = -1;
    this.#lit = -1;
    this.#owner = null;
    root.hidden = true;
    root.removeAttribute('data-refused');
    root.removeAttribute('data-preview');
    root.setAttribute('data-zone', 'none');
    marks.replaceChildren();
    preview.hidden = true;
    pill.hidden = true;
    ghost.hidden = true;
  }
}

const Pictograms = new Map<string, string>();

/**
 * A guide's pictogram (docking L3): a 20 px frame with the landing part filled (a split's half, the whole with a tab for
 * a join, a small window, an edge's column or band, the rail's buttons and its slot, a band's strip and the content's
 * dashed edge, the whole for in place, a raised frame inside for over), in `currentColor`. Made once each.
 */
function pictogram(p: DockPictogram | undefined): string {
  const key = p ?? '';
  let svg = Pictograms.get(key);
  if (svg !== undefined) return svg;
  const fill = (x: number, y: number, w: number, h: number) =>
    `<rect x="${x}" y="${y}" width="${w}" height="${h}" rx="1" fill="currentColor" fill-opacity="0.55"/>`;
  // a band's content edge: dashed, the content running on under it
  const band = (x1: number, y1: number, x2: number, y2: number) =>
    `<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" stroke="currentColor" stroke-dasharray="1.5 1.5"/>`;
  const parts: Record<string, string> = {
    left: fill(2, 2, 8, 16),
    right: fill(10, 2, 8, 16),
    top: fill(2, 2, 16, 8),
    bottom: fill(2, 10, 16, 8),
    join: `${fill(2, 6, 16, 12)}<rect x="3" y="3" width="6" height="3" rx="1" fill="currentColor"/>`,
    window: `${fill(6, 6, 9, 8)}<rect x="6" y="6" width="9" height="2" fill="currentColor"/>`,
    rail:
      '<rect x="13.5" y="3" width="3" height="3" rx="0.5" fill="currentColor"/>' +
      '<rect x="13.5" y="7.5" width="3" height="3" rx="0.5" fill="currentColor"/>' +
      '<rect x="13" y="12" width="4" height="4" rx="0.5" fill="none" stroke="currentColor" stroke-dasharray="1.5 1"/>' +
      '<line x1="12" y1="2" x2="12" y2="18" stroke="currentColor"/>',
    'edge-left': fill(2, 2, 5, 16),
    'edge-right': fill(13, 2, 5, 16),
    'edge-bottom': fill(2, 13, 16, 5),
    'band-left': `${fill(2, 2, 4, 16)}${band(8, 3, 8, 17)}`,
    'band-right': `${fill(14, 2, 4, 16)}${band(12, 3, 12, 17)}`,
    'band-top': `${fill(2, 2, 16, 4)}${band(3, 8, 17, 8)}`,
    'band-bottom': `${fill(2, 14, 16, 4)}${band(3, 12, 17, 12)}`,
    // in the content's place: the whole filled; over it: a raised frame inside, the content's edge around it
    replace: fill(2, 2, 16, 16),
    over: '<rect x="5" y="5" width="10" height="10" rx="1.5" fill="currentColor" fill-opacity="0.55" stroke="currentColor"/>',
  };
  const dash = p === 'window' ? ' stroke-dasharray="2 2"' : '';
  svg =
    `<svg viewBox="0 0 20 20" width="20" height="20" aria-hidden="true">` +
    `<rect x="1.5" y="1.5" width="17" height="17" rx="2" fill="none" stroke="currentColor" stroke-width="1.2"${dash}/>` +
    `${parts[key] ?? ''}</svg>`;
  Pictograms.set(key, svg);
  return svg;
}
