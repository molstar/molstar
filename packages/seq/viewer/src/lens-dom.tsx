/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { shownScale } from '@molstar/core/util/input/event-offset';
import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { issueOf } from '@molstar/core/repr/tree';
import { Keys } from '@molstar/ui/commands/command-menu/footer';
import { Button } from '@molstar/ui/components/button/button';
import { IconOnDemand as Icon } from '@molstar/ui/components/icon/icon-on-demand';
import { float, type FloatHandle, floatMount } from '@molstar/ui/components/popover/float';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { createRoot, isEditable, on, onCleanup, Show } from '@molstar/ui/dom';
import { cancelFrameCallback, requestFrameCallback } from '@molstar/ui/dom/frame';
import { defineStyles } from '@molstar/ui/styles/registry';
import type { HoverCardBehavior } from './behaviors/hover-card.js';
import { matchesChord, parseChord } from './bindings.js';
import type { HoverCardLens, HoverCardPort } from './hover-card.js';
import { cardDomPort } from './hover-card-dom.js';
import { ViewerIssues } from './issues.js';
import type { Lens, Lenses, LensShown, LensValue } from './lens.js';
import {
  type Box,
  clearOf,
  extentOn,
  followPlace,
  Gap,
  type LensSpot,
  numberPlaces,
  pinPlace,
  rulerTaken,
  sectionOf,
} from './lens-place.js';
import { mountCanvas } from './mount.js';
import type { SeqViewer } from './viewer.js';

// The lenses' DOM (_spec/composition.md "Hover card", A lens): each one's element (its picture, its column of values, a
// line that says where it is and what can be done with it), in the hover card's surface while it follows the pointer,
// in a popover of its own once pinned, or in the page's element; and the marks of what each shows, over the first
// viewer's canvas. Everything it does is a call of the models'.

/** Where a pin was put, from the first's canvas's corner, px. */
export type LensSpots = WeakMap<Lens, { x: number; y: number }>;

/** From the window's edges, px. */
const Pad = 8;
/** What is kept for the card's rows when a side is chosen, so the lens stays on it when they come, px. */
const CardRoom = 92;
/** The number of a pin's mark, px. */
const NumberPx = 16;

defineStyles(
  'seq-lens',
  `@layer msui.components {
.seq-lens { pointer-events: auto; box-sizing: border-box; display: flex; flex-direction: column; min-width: 0; padding: var(--msui-space-1) 0; color: var(--msui-text); font: var(--msui-text-xs) / var(--msui-leading-xs) var(--msui-font-sans); }
.seq-lens[data-side="above"] { flex-direction: column-reverse; }
.seq-lens-body { display: flex; min-width: 0; }
/* clipped, not taken away: its view keeps its size and its data */
.seq-lens[data-folded] .seq-lens-body { height: 0; align-items: flex-start; overflow: hidden; visibility: hidden; }
.seq-lens-view { flex: 1 1 0; min-width: 0; }
.seq-lens[data-over] .seq-lens-view { flex: none; --msui-bg: var(--msui-surface); }
.seq-lens-values { position: relative; flex: none; overflow: hidden; white-space: nowrap; line-height: 14px; }
.seq-lens-value { position: absolute; inset-inline: var(--msui-space-1) var(--msui-space-2); display: flex; flex-direction: column; justify-content: center; }
.seq-lens-value > div { display: flex; align-items: baseline; gap: var(--msui-space-1); }
.seq-lens-value span:first-child { min-width: 0; overflow: hidden; text-overflow: ellipsis; font-variant-numeric: tabular-nums; }
.seq-lens-value span + span { flex: 0 1000 auto; min-width: 0; overflow: hidden; text-overflow: ellipsis; margin-inline-start: auto; color: var(--msui-text-muted); font-variant-numeric: tabular-nums; }
.seq-lens-value i { flex: none; height: 2px; border-radius: 1px; background: linear-gradient(var(--msui-text-muted) 0 0) 0 / var(--seq-share) 100% no-repeat var(--msui-control-active); }
.seq-lens-line { display: flex; align-items: center; gap: var(--msui-space-2); min-width: 0; min-height: var(--msui-row); padding-inline: var(--msui-space-2); color: var(--msui-text-muted); white-space: nowrap; user-select: none; }
.seq-lens-line > strong { color: var(--msui-text); font-weight: var(--msui-weight-strong); font-variant-numeric: tabular-nums; }
.seq-lens-what { flex: 0 1 auto; min-width: 0; overflow: hidden; text-overflow: ellipsis; }
.seq-lens-end { display: flex; align-items: center; gap: var(--msui-space-1); margin-inline-start: auto; }
.seq-lens-grip { display: inline-flex; margin-inline: calc(-1 * var(--msui-space-1)); color: var(--msui-text-subtle); --msui-icon-size: 12px; }
.seq-lens-pin { position: fixed; inset: 0 auto auto 0; margin: 0; border: 0; overflow: visible; box-sizing: border-box; box-shadow: var(--msui-float); outline: none; }
.seq-lens-pin[data-lit] { box-shadow: var(--msui-float), 0 0 0 2px var(--msui-text); }
.seq-lens-pin:focus-visible { outline: 2px solid var(--msui-focus); outline-offset: 1px; }
.seq-lens-pin .seq-lens-line { cursor: grab; touch-action: none; }
.seq-lens-pin[data-dragged] .seq-lens-line { cursor: grabbing; }
.seq-lens-marks { position: absolute; inset: 0; overflow: hidden; pointer-events: none; }
.seq-lens-mark { position: absolute; top: 0; left: 0; box-sizing: border-box; border-inline: 1px solid var(--msui-line-strong); }
.seq-lens-mark[data-pinned] { border-color: var(--msui-text-muted); }
.seq-lens-mark[data-lit] { border-color: var(--msui-text); border-inline-width: 2px; }
.seq-lens-number { position: absolute; top: 0; left: 0; box-sizing: border-box; width: ${NumberPx}px; height: 14px; border-radius: var(--msui-radius-sm); text-align: center; font: var(--msui-text-xs) / 14px var(--msui-font-sans); font-variant-numeric: tabular-nums; color: var(--msui-text); background: var(--msui-control-active); pointer-events: auto; cursor: pointer; }
.seq-lens-number[data-lit] { color: var(--msui-bg); background: var(--msui-text); }
@media (pointer: coarse) { .seq-lens-hint { display: none; } }
}`,
);

/** What the tracks say, level with them, in a column of one width: its elements kept, only their words written. */
function valueColumn(lens: Lens, width: number): HTMLElement {
  const column = (<div class="seq-lens-values" style={{ width: `${width}px` }} />) as HTMLElement;
  const rows: { el: HTMLElement; text: HTMLElement; note: HTMLElement; meter: HTMLElement }[] = [];
  const write = (values: readonly LensValue[]) => {
    values.forEach((v, i) => {
      let r = rows[i];
      if (!r) {
        const text = (<span />) as HTMLElement;
        const note = (<span />) as HTMLElement;
        const meter = (<i />) as HTMLElement;
        const el = (
          <div class="seq-lens-value">
            <div>
              {text}
              {note}
            </div>
            {meter}
          </div>
        ) as HTMLElement;
        rows.push((r = { el, text, note, meter }));
        column.append(el);
      }
      r.el.style.display = '';
      r.el.style.top = `${v.top}px`;
      r.el.style.height = `${v.height}px`;
      r.text.textContent = v.cell?.text ?? '';
      r.note.textContent = v.cell?.note ?? '';
      const share = v.cell?.meter;
      r.meter.style.display = share === undefined ? 'none' : '';
      if (share !== undefined) r.meter.style.setProperty('--seq-share', `${Math.max(0, Math.min(1, share)) * 100}%`);
    });
    for (let i = values.length; i < rows.length; i++) rows[i].el.style.display = 'none';
  };
  write(lens.values.value);
  onCleanup(lens.values.listen(write));
  return column;
}

/** A lens's element: its picture with the column of values, its line. What can be pressed on the line is a button. */
function LensElement(props: {
  lens: Lens;
  lenses: Lenses;
  view: HTMLElement;
  valuesWidth: number;
  /** It stands in the page, not over it. */
  inPage: ReadonlyState<boolean>;
  pinKey: string | undefined;
  onZoom: () => void;
  onPin: () => void;
  onClose: () => void;
}) {
  const { lens, lenses } = props;
  const { pinned, shown } = lens;
  const { rulerNumbering } = lens.viewer.over!.viewer;
  const atPointer = derive([pinned, props.inPage], (p, page) => !p && !page);
  const any = derive(shown, (s) => !!s);
  const what = (s: LensShown | undefined) => (s && lens.whereText() === undefined ? s.label : '');
  const pin = () => (
    <Button size="xs" icon="pin" title="Keep this one and follow with another" onClick={props.onPin}>
      Pin
    </Button>
  );
  return (
    <div class="seq-lens" data-over={derive(props.inPage, (p) => (p ? undefined : ''))}>
      <div class="seq-lens-body">
        {props.view}
        <Show when={lenses.values}>{() => valueColumn(lens, props.valuesWidth)}</Show>
      </div>
      <div class="seq-lens-line">
        <Show when={derive([pinned, props.inPage], (p, page) => p && !page)}>
          {() => (
            <span class="seq-lens-grip">
              <Icon name="grip-vertical" />
            </span>
          )}
        </Show>
        <Show when={pinned}>{() => <strong>{derive(lens.number, (n) => String(n ?? ''))}</strong>}</Show>
        <strong>{derive([shown, rulerNumbering], () => lens.whereText() ?? lens.rangeText())}</strong>
        <span class="seq-lens-what">
          {lens.caption ? derive([shown, lens.caption], (s, c) => c ?? what(s)) : derive(shown, what)}
        </span>
        <span class="seq-lens-end">
          <Show when={derive([atPointer, lenses.left], (p, l) => p && l)}>{pin}</Show>
          <Show when={derive([atPointer, lenses.left], (p, l) => p && !l)}>
            {() =>
              props.pinKey ? (
                <span class="seq-lens-hint">
                  <Keys keys={props.pinKey} /> Pin
                </span>
              ) : null
            }
          </Show>
          <Show when={derive([atPointer, any], (p, s) => !p && s)}>
            {() => (
              <>
                <Button size="xs" icon="zoom-in" title="Zoom the view to this range" onClick={props.onZoom}>
                  Zoom here
                </Button>
                <Show when={derive(pinned, (p) => !p)}>{pin}</Show>
                <Show when={pinned}>
                  {() => <Button size="xs" icon="x" title="Close (Esc)" onClick={props.onClose} />}
                </Show>
              </>
            )}
          </Show>
        </span>
      </div>
    </div>
  ) as HTMLElement;
}

interface Entry {
  readonly lens: Lens;
  readonly element: HTMLElement;
  /** Its popover once pinned over the page. */
  pin?: { readonly el: HTMLElement; readonly at: { x: number; y: number }; readonly handle: FloatHandle; end(): void };
  end(): void;
}

export class LensDom {
  private readonly _entries = new Map<Lens, Entry>();
  private readonly _offs: (() => void)[] = [];
  /** The surface a lens at the pointer is in: the hover card's, else one of its own. */
  private _own: HoverCardPort | undefined;
  private _part: (HoverCardLens & { readonly lens: Lens }) | undefined;
  /** The follower's place now: a place as good is no reason to move. */
  private _now: LensSpot | undefined;
  private _frame: number | undefined;
  private readonly _marks: HTMLElement | undefined;
  private readonly _drawn = new Map<Lens, { edges: HTMLElement[]; number?: HTMLElement; off(): void }>();
  private readonly _extent: number[] = [];
  private _marked = -1;
  private readonly _taken: number[] = [];
  private _disposed = false;

  constructor(
    private readonly lenses: Lenses,
    private readonly first: SeqViewer,
    private readonly container: HTMLElement,
    private readonly spots: LensSpots,
    private readonly followerIn: HTMLElement | undefined,
    private readonly pinsIn: HTMLElement | undefined,
  ) {
    const doc = container.ownerDocument;
    if (first.config.lens.mark) {
      const marks = (this._marks = doc.createElement('div'));
      marks.className = 'seq-lens-marks';
      marks.setAttribute('aria-hidden', 'true');
      container.append(marks);
      this._offs.push(
        // a frame of the same layout (a hover's) moves no mark
        first.drawn.listen(() => {
          if (first.counts.layouts !== this._marked) this._mark();
        }),
        lenses.pins.listen(() => this._mark()),
        () => marks.remove(),
      );
    }
    const key = (e: KeyboardEvent) => this._key(e);
    doc.addEventListener('keydown', key, true);
    // a lens a finger left goes at the next press anywhere but on it
    const press = (e: Event) => {
      const lens = lenses.follower.value;
      if (lenses.left.value && !this._entries.get(lens)?.element.contains(e.target as Node)) lens.show(undefined);
    };
    doc.addEventListener('pointerdown', press, true);
    this._offs.push(
      () => doc.removeEventListener('keydown', key, true),
      () => doc.removeEventListener('pointerdown', press, true),
      lenses.left.listen((left) => {
        const e = this._entries.get(lenses.follower.value);
        if (!e || e.lens.pinned.value || this.followerIn) return;
        e.element.inert = !left;
        // the card's surface is hidden from a screen reader (its words are announced): not with a button in it
        e.element.closest('.msui-surface')?.setAttribute('aria-hidden', String(!left));
      }),
    );
  }

  add(lens: Lens): void {
    if (this._entries.has(lens) || this._disposed) return;
    this._entries.set(lens, this._make(lens));
    this._seat(lens);
    this._mark();
  }

  remove(lens: Lens): void {
    const e = this._entries.get(lens);
    if (!e) return;
    const focused =
      e.element.contains(e.element.ownerDocument.activeElement) || e.pin?.el === e.element.ownerDocument.activeElement;
    this._entries.delete(lens);
    e.end();
    this._unmark(lens);
    if (focused) this.container.focus({ preventScroll: true });
    if (!this._disposed) this._follow();
  }

  dispose(): void {
    this._disposed = true;
    if (this._frame !== undefined) cancelFrameCallback(this._frame);
    this._out();
    this._own?.dispose?.();
    for (const lens of [...this._entries.keys()]) this.remove(lens);
    for (const off of this._offs.splice(0)) off();
  }

  private _make(lens: Lens): Entry {
    const { first, lenses } = this;
    const view = this.container.ownerDocument.createElement('div');
    view.className = 'seq-lens-view';
    let element!: HTMLElement;
    let drop!: () => void;
    const chord = first.config.view.keys['lens.pin']?.[0];
    createRoot((end) => {
      drop = end;
      element = LensElement({
        lens,
        lenses,
        view,
        valuesWidth: lenses.valuesWidth,
        inPage: derive(lens.pinned, (p) => (p ? !!this.pinsIn : !!this.followerIn)),
        pinKey: chord?.toUpperCase(),
        onZoom: () => lens.zoomTo(),
        onPin: () => lenses.pin(),
        onClose: () => lens.dispose(),
      });
      onCleanup(installTooltips(element));
      const size = () => (view.style.width = lens.width.value === undefined ? '' : `${lens.width.value}px`);
      size();
      onCleanup(lens.width.listen(size));
      onCleanup(lens.pinned.listen(() => this._seat(lens)));
      onCleanup(lens.lit.listen(() => this._mark()));
      const move = () => {
        this._follow();
        this._mark();
      };
      onCleanup(lens.shown.listen(move));
      onCleanup(lens.current.listen(() => this._follow()));
      on(element, 'pointerenter', () => lens.pinned.value && lens.lit.set(true));
      on(element, 'pointerleave', () => lens.lit.set(false));
      // its pin pressed takes no focus from the view: the blur would hide it first
      on(element, 'mousedown', (m) => !lens.pinned.value && !this.followerIn && m.preventDefault());
      onCleanup(mountCanvas(lens.viewer, view));
    });
    const e: Entry = {
      lens,
      element,
      end: () => {
        if (this._part?.lens === lens) this._out();
        e.pin?.end();
        drop();
        element.remove();
      },
    };
    return e;
  }

  /** Puts a lens where it stands: the pointer's surface, the page's element, a popover of its own. */
  private _seat(lens: Lens): void {
    const e = this._entries.get(lens)!;
    if (!lens.pinned.value) {
      e.element.inert = !this.followerIn;
      if (this.followerIn) this.followerIn.append(e.element);
      else this._follow();
      return;
    }
    const at = (this.followerIn ?? e.element.closest('.msui-surface'))?.getBoundingClientRect();
    const side = this._part?.lens === lens ? this._now?.side : undefined;
    if (this._part?.lens === lens) this._out();
    e.element.inert = false;
    if (this.pinsIn) this.pinsIn.append(e.element);
    else this._float(e, at, side);
    this._now = undefined;
  }

  // ---- at the pointer ----

  private _surface(): Pick<HoverCardBehavior, 'lens'> | undefined {
    const card = this.first.behaviors.get('hoverCard') as Partial<HoverCardBehavior> | undefined;
    if (card?.lens) return card as HoverCardBehavior;
    if (card) return undefined;
    if (!this._own) {
      // where the pins are: in the UI's colors, whatever the view is drawn on
      const { mount, end } = floatMount(this.container);
      this._own = cardDomPort({ mount })(this.container);
      this._offs.push(end);
    }
    return {
      lens: (l) => {
        this._own!.lens?.(l);
        return true;
      },
    };
  }

  private _follower(): Lens | undefined {
    const lens = this.lenses.follower.value;
    return !this.followerIn && lens.shown.value && !lens.pinned.value && this._entries.has(lens) ? lens : undefined;
  }

  /** Shows, moves or takes away the lens at the pointer: once a frame, with the picture it moves with. */
  private _follow(): void {
    if (this.followerIn || this._frame !== undefined || this._disposed) return;
    if (!this._part && !this._follower()) return;
    this._frame = requestFrameCallback(() => {
      this._frame = undefined;
      if (this._disposed) return;
      const lens = this._follower();
      if (!lens) return this._out();
      if (this._part?.lens !== lens) {
        this._out();
        this._fold(true);
        const { element } = this._entries.get(lens)!;
        this._part = { lens, element, place: (size) => this._place(lens, element, size) };
      }
      if (this._surface()?.lens(this._part)) return;
      this._part = undefined;
      this.first.report(
        issueOf(ViewerIssues, 'seq.viewer.lens.port', 'The hover card’s port draws no lens: none is shown', {
          address: 'hoverCard',
          hint: ViewerIssues.codes['seq.viewer.lens.port'].hint,
        }),
      );
    });
  }

  private _out(): void {
    if (!this._part) return;
    this._part = undefined;
    this._now = undefined;
    this._fold(false);
    this._surface()?.lens(undefined);
  }

  /** The pins are their lines alone while a lens at the pointer could not stand beside them, so what is under shows. */
  private _fold(on: boolean): void {
    const { left, right } = this._within();
    for (const { pin, element } of this._entries.values())
      if (pin) element.toggleAttribute('data-folded', on && 2 * pin.el.offsetWidth + Gap > right - left);
  }

  private _within(): Box {
    const { clientWidth, clientHeight } = this.container.ownerDocument.documentElement;
    return { left: Pad, top: Pad, right: clientWidth - Pad, bottom: clientHeight - Pad };
  }

  private _place(lens: Lens, element: HTMLElement, size: { width: number; height: number; lens: number }) {
    const c = this.container.getBoundingClientRect();
    const [kx, ky] = shownScales(this.container, c);
    const within = this._within();
    const shown = lens.shown.value;
    /** The room past a stretch of the canvas, above or below it, whichever is more. */
    const most = (top: number, bottom: number) =>
      Math.max(c.top + top * ky - within.top, within.bottom - c.top - bottom * ky) - Gap;
    const clear =
      shown && clearOf(this.first, shown, lens.current.value ?? shown.start, (a, b) => most(a, b) >= size.lens);
    if (!clear) return { x: c.left, y: c.bottom, side: 'below' as const, room: size.height };
    // the rows to come have their room when the side is chosen, as far as there is any
    const rows = this.first.config.hover.card ? CardRoom : 0;
    const height = Math.max(size.lens, Math.min(size.lens + rows, most(clear.top, clear.bottom)));
    const pins: Box[] = [];
    for (const e of this._entries.values()) if (e.pin) pins.push(e.pin.el.getBoundingClientRect());
    const spot = followPlace({
      x: c.left + clear.x * kx,
      width: size.width,
      height,
      clear: { top: c.top + clear.top * ky, bottom: c.top + clear.bottom * ky },
      within,
      pins,
      ...(this._now ? { now: this._now } : {}),
    });
    this._now = spot;
    element.dataset.side = spot.side;
    const { side } = spot;
    const room = side === 'above' ? spot.top + height - within.top : within.bottom - spot.top;
    return {
      x: spot.left,
      y: side === 'above' ? spot.top + height - Math.min(size.height, room) : spot.top,
      side,
      room,
    };
  }

  // ---- pinned ----

  /** A pin's own popover: where the lens was (`at`), or by the view when it comes out of the page. */
  private _float(e: Entry, at: DOMRect | undefined, side: 'above' | 'below' | undefined): void {
    const { container, first } = this;
    const { lens, element } = e;
    const { mount, end: unmount } = floatMount(container);
    const el = container.ownerDocument.createElement('div');
    el.className = 'msui-surface seq-lens-pin';
    el.setAttribute('role', 'group');
    el.setAttribute('aria-label', `Pinned lens ${lens.number.value}`);
    el.tabIndex = -1;
    element.dataset.side = side ?? 'below';
    el.append(element);
    mount.append(el);
    const spot = this.spots.get(lens) ?? { x: Number.NaN, y: 0 };
    this.spots.set(lens, spot);
    /** The section it is over, in the window: what no pin covers. */
    const off = (c: DOMRect, ky: number): Box | undefined => {
      const s = lens.shown.value && sectionOf(first, lens.shown.value.section);
      return s && { left: c.left, right: c.right, top: c.top + s.y * ky, bottom: c.top + (s.y + s.height) * ky };
    };
    createRoot((end) => {
      onCleanup(() => {
        if (el.matches?.(':popover-open')) el.hidePopover?.();
        el.remove();
        unmount();
      });
      const handle = float(el, {
        anchor: container,
        settle: ({ scale }) => {
          const c = container.getBoundingClientRect();
          // the canvas's px turned by how large it is shown; the pin is drawn at its UI's `scale`
          const [kx, ky] = shownScales(container, c);
          const w = el.offsetWidth * scale;
          const h = el.offsetHeight * scale;
          const within = this._within();
          if (Number.isNaN(spot.x)) {
            // where the surface was, its rows gone: the edge by the data stays
            let first = side && at ? { left: at.left, top: side === 'above' ? at.bottom - h : at.top } : undefined;
            if (!first) {
              const s = off(c, ky);
              const shown = lens.shown.value;
              const clear = shown && clearOf(this.first, shown, lens.current.value ?? shown.start, () => true);
              // out of the page: clear of the element it was in, where the next one follows
              const pins: Box[] = at ? [at] : [];
              for (const o of this._entries.values()) if (o !== e && o.pin) pins.push(o.pin.el.getBoundingClientRect());
              first = followPlace({
                x: c.left + (clear?.x ?? 0) * kx,
                width: w,
                height: h,
                clear: s ?? c,
                within,
                pins,
              });
            }
            spot.x = first.left - c.left;
            spot.y = first.top - c.top;
          }
          const p = pinPlace(c.left + spot.x, c.top + spot.y, w, h, within, off(c, ky));
          return { x: p.left, y: p.top };
        },
        // its canvas left the page: the place starts anew with the next one's (`LensPlace.attach`)
        gone: () => undefined,
      });
      onCleanup(
        lens.lit.listen((lit) => {
          el.toggleAttribute('data-lit', lit);
        }),
      );
      on(el, 'keydown', (event) => {
        const k = event as KeyboardEvent;
        if (k.key !== 'Escape' || k.defaultPrevented || lens.viewer.input.dragging || isEditable(k.target)) return;
        k.preventDefault();
        k.stopPropagation();
        lens.dispose();
      });
      on(el, 'pointerdown', (d) => this._press(e, d as PointerEvent));
      e.pin = {
        el,
        at: spot,
        handle,
        end: () => {
          e.pin = undefined;
          end();
        },
      };
    });
  }

  private _raised: Entry | undefined;
  /** A popover comes to the front by being shown again: the top layer's order is its own. */
  private _raise(e: Entry): void {
    if (this._raised === e || !e.pin) return;
    this._raised = e;
    let pins = 0;
    for (const o of this._entries.values()) if (o.pin) pins++;
    if (pins < 2) return;
    const { el } = e.pin;
    el.hidePopover?.();
    el.showPopover?.();
  }

  private _press(e: Entry, d: PointerEvent): void {
    this._raise(e);
    const target = d.target as HTMLElement;
    const line = target.closest<HTMLElement>('.seq-lens-line');
    const { pin } = e;
    if (!line || !pin || d.button !== 0 || target.closest('button')) return;
    d.preventDefault();
    pin.el.focus({ preventScroll: true });
    const c = this.container.getBoundingClientRect();
    const r = pin.el.getBoundingClientRect();
    // from where it is drawn, not from where it was dragged to past an edge
    const x = r.left - c.left - d.clientX;
    const y = r.top - c.top - d.clientY;
    line.setPointerCapture?.(d.pointerId);
    pin.el.dataset.dragged = '';
    const move = (m: PointerEvent) => {
      pin.at.x = x + m.clientX;
      pin.at.y = y + m.clientY;
      pin.handle.place();
    };
    const end = () => {
      delete pin.el.dataset.dragged;
      line.removeEventListener('pointermove', move);
      line.removeEventListener('pointerup', end);
      line.removeEventListener('pointercancel', end);
    };
    line.addEventListener('pointermove', move);
    line.addEventListener('pointerup', end);
    line.addEventListener('pointercancel', end);
  }

  // ---- the keys ----

  /** The pointer is on the view and the focus elsewhere: the lens's key pins it all the same, Esc hides it. */
  private _key(e: KeyboardEvent): void {
    const { first } = this;
    if (e.defaultPrevented || !this._part || isEditable(e.target) || this.container.contains(e.target as Node)) return;
    if (e.key === 'Escape') {
      this.lenses.follower.value.show(undefined);
      return;
    }
    const keys = first.config.view.keys['lens.pin'];
    for (const k of keys ?? []) {
      const chord = parseChord(k);
      if (e.repeat || !chord || !matchesChord(chord, e, first.input.mac)) continue;
      first.runCommand('lens.pin', {});
      e.preventDefault();
      e.stopPropagation();
      return;
    }
  }

  // ---- the marks ----

  /** What each lens shows, on the first: its ends, and a pin's number, which lights its lens and is lit by it. */
  private _mark(): void {
    const marks = this._marks;
    if (!marks || this._disposed) return;
    const { first } = this;
    this._marked = first.counts.layouts;
    const pins: Lens[] = [];
    const middles: number[] = [];
    for (const lens of this._entries.keys()) {
      const shown = lens.shown.value;
      const ends = shown ? extentOn(first, shown, this._extent) : [];
      if (!ends.length) {
        this._unmark(lens);
        continue;
      }
      let m = this._drawn.get(lens);
      if (!m) this._drawn.set(lens, (m = { edges: [], off() {} }));
      const s = sectionOf(first, shown!.section)!;
      for (let i = 0; i < 2; i++) {
        let el = m.edges[i];
        if (ends[2 * i] === undefined) {
          el?.remove();
          m.edges.length = Math.min(m.edges.length, i);
          break;
        }
        if (!el) {
          el = m.edges[i] = marks.ownerDocument.createElement('div');
          el.className = 'seq-lens-mark';
          marks.append(el);
        }
        el.toggleAttribute('data-pinned', lens.pinned.value);
        el.toggleAttribute('data-lit', lens.lit.value);
        el.style.transform = `translate(${ends[2 * i].toFixed(1)}px, ${s.y}px)`;
        el.style.width = `${Math.max(3, ends[2 * i + 1] - ends[2 * i]).toFixed(1)}px`;
        el.style.height = `${s.height}px`;
      }
      if (lens.pinned.value) {
        pins.push(lens);
        middles.push((ends[0] + ends[1]) / 2);
      }
    }
    if (!pins.length) return;
    const taken = this._taken;
    taken.length = 0;
    for (const lens of pins) rulerTaken(sectionOf(first, lens.shown.value!.section)!, taken);
    const xs = numberPlaces(middles, NumberPx, first.width, taken);
    pins.forEach((lens, i) => {
      const m = this._drawn.get(lens)!;
      const el = (m.number ??= this._number(lens));
      el.toggleAttribute('data-lit', lens.lit.value);
      const s = sectionOf(first, lens.shown.value!.section)!;
      el.style.transform = `translate(${(xs[i] - NumberPx / 2).toFixed(1)}px, ${s.y}px)`;
    });
  }

  private _number(lens: Lens): HTMLElement {
    const el = this.container.ownerDocument.createElement('div');
    el.className = 'seq-lens-number';
    el.textContent = String(lens.number.value ?? '');
    el.addEventListener('pointerenter', () => lens.lit.set(true));
    el.addEventListener('pointerleave', () => lens.lit.set(false));
    el.addEventListener('pointerdown', (e) => {
      e.preventDefault();
      const entry = this._entries.get(lens);
      if (!entry) return;
      this._raise(entry);
      (entry.pin?.el ?? entry.element).focus({ preventScroll: true });
    });
    this._marks!.append(el);
    return el;
  }

  private _unmark(lens: Lens): void {
    const m = this._drawn.get(lens);
    if (!m) return;
    for (const el of m.edges) el.remove();
    m.number?.remove();
    this._drawn.delete(lens);
  }
}

/** How large `el` is shown against its layout, across and down (`r`: its box). */
function shownScales(el: HTMLElement, r: DOMRect): readonly [number, number] {
  return [shownScale(r.width, el.offsetWidth), shownScale(r.height, el.offsetHeight)];
}
