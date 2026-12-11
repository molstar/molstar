/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import {
  bind,
  type Child,
  effect,
  isEditable,
  type MaybeReactive,
  observeResize,
  on,
  onCleanup,
} from '../../dom/index.js';
import { held } from '../../state.js';
import { Button } from '../button/button.js';
import { classes } from './_generated/zoom.module.css.js';
import { type ZoomModel, type ZoomRange, type ZoomRect, type ZoomRectTarget, zoomModel } from './zoom-model.js';

/** The drawing's own words (`DefaultZoomLabels`, English). */
export interface ZoomLabels {
  /** The view's name (a focusable group). */
  drawing: string;
  zoomIn: string;
  zoomOut: string;
  fit: string;
}

export const DefaultZoomLabels: ZoomLabels = {
  drawing: 'Drawing',
  zoomIn: 'Zoom in',
  zoomOut: 'Zoom out',
  fit: 'Fit',
};

export interface ZoomViewProps {
  /** The drawing: SVG content, in its own units (made in the `<svg>`'s namespace: SVG elements, or a function child). */
  children?: Child;
  /** The content's bounds (the drawing's units): fitted at open and whenever they change. */
  bounds: MaybeReactive<ZoomRect>;
  /** The scales kept to, as multiples of the fit (default 0.1 to 8). */
  range?: ZoomRange;
  /**
   * The view's model, when the caller reads it (the drawing reads `transform`, a fixed-size label `scale`) or moves it;
   * none: the view's own.
   */
  model?: ZoomModel;
  labels?: Partial<ZoomLabels>;
  class?: string;
}

/** A press that moves less than this (pixels) stays a click (zoom § Configuration). */
export const ZoomClickSlop = 4;
/** What a control or a key scales by. */
export const ZoomStep = 1.5;

/** A press on a control: the focus stays where it was. */
const keepFocus = (e: Event) => e.preventDefault();

/** Whether `target` is inside an element that keeps its own drag (`data-msui-grab`). */
const grabbed = (target: EventTarget | null) =>
  target instanceof Element && target.closest('[data-msui-grab]') !== null;

/** The wheel's scale for an event (lines and pages as pixels; a pinch on a touchpad, `ctrlKey`, faster). */
const wheelFactor = (e: WheelEvent) =>
  2 ** (-e.deltaY * (e.deltaMode === 1 ? 0.05 : e.deltaMode ? 1 : 0.002) * (e.ctrlKey ? 10 : 1));

/**
 * A zoomable drawing (zoom §1): an `<svg>` holding `children` whose view box it owns. A drag on the ground pans, the
 * wheel and a two-finger pinch zoom about the pointer within `range`, a press that moves under 4 px stays a click; an
 * element with `data-msui-grab` keeps its own drag. Fit at open, when `bounds` changes, on its Fit control, on `0` and on
 * a double-click on the ground. The controls (zoom out, zoom in, Fit) in its lower right corner; `+` and `−` when it
 * has the focus. The transform is the model's state: the drawing reads it without a view box write of its own.
 */
export function ZoomView(props: ZoomViewProps) {
  const labels = { ...DefaultZoomLabels, ...props.labels };
  const model = props.model ?? zoomModel();
  if (props.range) model.range = props.range;
  const bounds = held(props.bounds, { x: 0, y: 0, width: 0, height: 0 });
  /**
   * A person moved the view (a pan, a zoom): a change of `bounds` no longer fits, until Fit (zoom §1, a gesture is never
   * undone but by Fit).
   */
  let moved = false;
  const fit = () => {
    moved = false;
    model.fit(bounds.value);
  };
  const zoomBy = (factor: number) => {
    if (model.zoomBy(factor)) moved = true;
  };
  const panBy = (dx: number, dy: number) => {
    model.panBy(dx, dy);
    moved = true;
  };

  const svg = (<svg class={classes.svg}>{props.children}</svg>) as SVGSVGElement;
  // The view box: the attribute once, then its numbers in place where the SVG DOM has them (no string a frame).
  let rect: ZoomRectTarget | undefined;
  let written = false;
  const writeViewBox = () => {
    if (!(model.box.width > 0 && model.box.height > 0)) return;
    if (rect) model.writeViewBox(rect);
    else svg.setAttribute('viewBox', model.viewBox());
    if (written) return;
    written = true;
    rect = (svg as Partial<SVGSVGElement>).viewBox?.baseVal ?? undefined;
  };
  bind(model.transform, writeViewBox);

  const root = (
    <div
      class={props.class ? `${classes.zoom} ${props.class}` : classes.zoom}
      role="group"
      tabIndex={0}
      aria-label={labels.drawing}
      aria-keyshortcuts="Plus - 0"
      onKeyDown={(e: KeyboardEvent) => {
        if (e.ctrlKey || e.metaKey || e.altKey || isEditable(e.target)) return;
        const k = e.key;
        if (k === '+' || k === '=') zoomBy(ZoomStep);
        else if (k === '-' || k === '−' || k === '_') zoomBy(1 / ZoomStep);
        else if (k === '0') fit();
        else return;
        e.preventDefault();
      }}
    >
      {svg}
      {/* a press on a control leaves the focus where it was (the drawing, for its keys) */}
      <div class={classes.controls} onMouseDown={keepFocus} onPointerDown={keepFocus}>
        <Button
          variant="ghost"
          icon="zoom-out"
          title={labels.zoomOut}
          aria-keyshortcuts="-"
          onClick={() => zoomBy(1 / ZoomStep)}
        />
        <Button
          variant="ghost"
          icon="zoom-in"
          title={labels.zoomIn}
          aria-keyshortcuts="Plus"
          onClick={() => zoomBy(ZoomStep)}
        />
        <Button variant="ghost" icon="scan" title={labels.fit} aria-keyshortcuts="0" onClick={fit} />
      </div>
    </div>
  ) as HTMLElement;

  // ---- The box: measured when connected and as it resizes; the first size fits (the model waits for one) ----
  const measure = () => {
    const r = svg.getBoundingClientRect();
    model.resize(r.width, r.height);
  };
  let gone = false;
  onCleanup(() => (gone = true));
  queueMicrotask(() => {
    if (!gone) measure();
  });
  observeResize(svg, measure);
  // new bounds fit while the person has not moved the view (the first: at open)
  effect(bounds, () => {
    if (!moved) model.fit(bounds.value);
  });

  // ---- Pointers: one pans past the slop, two pinch; a press within the slop is left to the click ----
  /** The pointers down on the ground: id → last position (client pixels). */
  const down = new Map<number, { x: number; y: number; x0: number; y0: number }>();
  let panning = false;
  let pinch: { d: number; mx: number; my: number } | undefined;
  /** A pan ended: the click its release makes is not the drawing's. */
  let swallowClick = false;
  let origin = { left: 0, top: 0 };
  const capture = (id: number) => {
    try {
      svg.setPointerCapture?.(id);
    } catch {
      // a synthetic or ended pointer: its moves still come over the drawing
    }
  };
  const reset = () => {
    down.clear();
    panning = false;
    pinch = undefined;
  };
  const twoOf = () => {
    const [a, b] = [...down.values()];
    return { d: Math.hypot(b.x - a.x, b.y - a.y), mx: (a.x + b.x) / 2, my: (a.y + b.y) / 2 };
  };
  on<PointerEvent>(svg, 'pointerdown', (e) => {
    // every press: a pan's leftover swallow (no click came after its release) goes
    swallowClick = false;
    if (grabbed(e.target) || (e.pointerType === 'mouse' && e.button !== 0)) return;
    // a mouse's press, or a first finger: what was down before lost its release
    if (e.pointerType === 'mouse' || e.isPrimary) reset();
    if (down.size >= 2) return;
    const r = svg.getBoundingClientRect();
    origin = { left: r.left, top: r.top };
    down.set(e.pointerId, { x: e.clientX, y: e.clientY, x0: e.clientX, y0: e.clientY });
    if (down.size === 2) {
      // a second finger: a pinch, both held
      panning = false;
      pinch = twoOf();
      for (const id of down.keys()) capture(id);
    }
  });
  on<PointerEvent>(svg, 'pointermove', (e) => {
    const p = down.get(e.pointerId);
    if (!p) return;
    // no button held: the release went missing
    if (e.buttons === 0 && e.pointerType !== 'touch') return release(e);
    const dx = e.clientX - p.x;
    const dy = e.clientY - p.y;
    p.x = e.clientX;
    p.y = e.clientY;
    if (pinch) {
      const now = twoOf();
      panBy(now.mx - pinch.mx, now.my - pinch.my);
      if (pinch.d > 0 && now.d > 0) model.zoomAt({ x: now.mx - origin.left, y: now.my - origin.top }, now.d / pinch.d);
      pinch = now;
      return;
    }
    if (!panning) {
      if (Math.hypot(p.x - p.x0, p.y - p.y0) < ZoomClickSlop) return;
      // past the slop: a pan from the press, the pointer held from here (so the press is no click)
      panning = true;
      capture(e.pointerId);
      panBy(p.x - p.x0, p.y - p.y0);
      return;
    }
    panBy(dx, dy);
  });
  const release = (e: PointerEvent) => {
    if (!down.delete(e.pointerId)) return;
    if (panning || pinch) swallowClick = e.type === 'pointerup';
    if (down.size === 0) reset();
    else if (pinch) {
      // one finger left: it pans on from where it is
      pinch = undefined;
      panning = true;
    }
  };
  on(svg, 'pointerup', release);
  on(svg, 'pointercancel', release);
  on<PointerEvent>(svg, 'lostpointercapture', (e) => {
    if (down.has(e.pointerId) && (panning || pinch)) release(e);
  });
  // the click a pan's release makes (on the drawing, where the pointer was held) goes nowhere
  on<MouseEvent>(
    svg,
    'click',
    (e) => {
      // a keyboard's click (`detail` 0) is never a pan's
      if (!swallowClick || e.detail === 0) return;
      swallowClick = false;
      e.stopPropagation();
      e.preventDefault();
    },
    { capture: true },
  );
  on<WheelEvent>(
    svg,
    'wheel',
    (e) => {
      const r = svg.getBoundingClientRect();
      // at the range's limit the wheel is the page's (it scrolls)
      if (!model.zoomAt({ x: e.clientX - r.left, y: e.clientY - r.top }, wheelFactor(e))) return;
      moved = true;
      e.preventDefault();
    },
    { passive: false },
  );
  on<MouseEvent>(svg, 'dblclick', (e) => {
    if (e.defaultPrevented || grabbed(e.target)) return;
    e.preventDefault();
    fit();
  });
  return root;
}
