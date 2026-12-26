/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { DomHost } from '@molstar/ui/dom/host';
import type { ModifierState } from '@molstar/seq-viewer/bindings';
import type { NavigateBehavior, RowsBehavior } from '@molstar/seq-viewer/behaviors';
import { trackOfLayer } from '@molstar/seq-viewer/behaviors/two-axes';
import { overBand } from './input-geometry.js';
import { RingCut } from './ring-cut.js';
import { SectionWheel, scrolledSection } from './section-scroll.js';
import { hitTarget } from '@molstar/seq-viewer/models';
import type { SeqViewer } from './viewer.js';
import type { WheelState } from './input-types.js';
import type { ModifierKeys } from './input-modifiers.js';
import type { FrameProbe } from './input-probe.js';
import type { PointerHover } from './input-hover.js';

const NoModifiers: ModifierState = {};

/** A wheel gesture is over after this long without a wheel (ms): the next decides its axis anew. */
const WheelGestureMs = 150;
/** A wheel this many times larger on the other axis than the latched one turns a gesture to it. */
const WheelClearRatio = 4;

/** The wheel and the pinch: the chain of what scrolls under the pointer, else the bound zoom or pan. */
export class WheelInput {
  /** The wheel over a section past its cap, coalesced to the frame. */
  private _sectionWheel: SectionWheel | undefined;
  // The two getters below make their objects in methods of their own: a closure in a getter makes V8 allocate the
  // getter's context (40 bytes) on every call, the fast path's too, once the slow path has run in optimized code.
  /** The zoom of a ring nobody follows, a cut (ring-cut.ts). */
  private _ringCut: RingCut | undefined;
  get ringCut(): RingCut {
    return (this._ringCut ??= new RingCut(this.viewer));
  }
  private get sectionWheel(): SectionWheel {
    return (this._sectionWheel ??= this._newSectionWheel());
  }
  private _newSectionWheel(): SectionWheel {
    return new SectionWheel(this.viewer.view, () => this.viewer.frame?.layout);
  }

  constructor(
    private readonly viewer: SeqViewer,
    private readonly probe: FrameProbe,
    private readonly hover: PointerHover,
    private readonly modifiers: ModifierKeys,
  ) {}

  private get navigateBehavior(): NavigateBehavior | undefined {
    return this.viewer.behavior<NavigateBehavior>('navigate');
  }

  /** A section's wheel still pending lands now: a press reads the model. */
  applyPending(): void {
    this._sectionWheel?.apply();
  }

  /**
   * The wheel over a section that scrolls inside its box (_spec/behaviors.md "Input": a text): its content scrolls by the
   * wheel's vertical delta through its layout's arithmetic while it overflows the box; at its top or bottom, or with
   * nothing to scroll, the wheel is given back to the page (false: scroll chaining).
   */
  private _scrollBox(section: string, dy: number): boolean {
    const view = this.viewer.view;
    const before = view.get(section)?.start;
    if (dy === 0 || before === undefined || !view.panPx(section, 0, dy)) return false;
    if (view.get(section)?.start === before) return false;
    this.viewer.schedule();
    return true;
  }

  /**
   * The wheel's vertical delta over a tracks section past its cap (_spec/behaviors.md "Input", The one rail): its tracks
   * below the ruler scroll by it (the viewport's `top`, clamped to its content); at its top or bottom the wheel is the
   * page's (false: scroll chaining).
   */
  private _scrollSection(section: string, dy: number): boolean {
    if (!this.sectionWheel.wheel(section, dy)) return false;
    this.viewer.schedule();
    return true;
  }

  /** The axis a wheel gesture latched (`_wheelAxis`) and when its last wheel came. */
  private _latched: 'vertical' | 'horizontal' | undefined = undefined;
  private _latchedAt = Number.NEGATIVE_INFINITY;

  /**
   * A plain wheel's axis for `pointer.verticalWheel: page`, latched per gesture: the first wheel's (mostly vertical or
   * not), kept until a pause of `WheelGestureMs` or a wheel clearly of the other axis (`WheelClearRatio` times larger);
   * a modified wheel is none (the view's).
   */
  private _wheelAxis(e: WheelState, dx: number, dy: number): 'vertical' | 'horizontal' | undefined {
    const now = DomHost.now();
    const fresh = now - this._latchedAt > WheelGestureMs;
    this._latchedAt = now;
    if (e.ctrlKey || e.metaKey || e.shiftKey || e.altKey) {
      this._latched = undefined;
      return undefined;
    }
    const ax = Math.abs(dx);
    const ay = Math.abs(dy);
    if (fresh || this._latched === undefined) this._latched = ay > ax ? 'vertical' : 'horizontal';
    else if (this._latched === 'vertical' && ax > WheelClearRatio * ay) this._latched = 'horizontal';
    else if (this._latched === 'horizontal' && ay > WheelClearRatio * ax) this._latched = 'vertical';
    return this._latched;
  }

  wheel(x: number, y: number, e: WheelState): boolean {
    if (this.viewer.retired) return false;
    // a jump's motion stops where it is drawn: the input reads one picture
    this.viewer.stopMotion();
    this.hover.interrupt();
    const section = this.probe.sectionAt(y) ?? this.probe.bandAt(y);
    const nav = this.navigateBehavior;
    if (section === undefined || !nav) return false;
    const { pointer } = this.viewer.config;
    // lines are `pointer.lineHeight` px; a page is the viewport's own extent on each axis
    const ux = e.deltaMode === 1 ? pointer.lineHeight : e.deltaMode === 2 ? this.viewer.width : 1;
    const uy = e.deltaMode === 1 ? pointer.lineHeight : e.deltaMode === 2 ? this.viewer.height : 1;
    const dx = e.deltaX * ux;
    const dy = e.deltaY * uy;
    // a plain vertical wheel over a section past its cap and over none of its scrolling bands: the section's at once
    // (the chain's second step, no hit read: a wheel step allocates nothing)
    const plain = !e.ctrlKey && !e.metaKey && !e.shiftKey && !e.altKey && Math.abs(dy) > Math.abs(dx);
    const capped = plain ? scrolledSection(this.viewer.frame?.layout, section) : undefined;
    if (capped && capped.layout.name !== 'text' && !overBand(capped, x, y)) {
      if (this._scrollSection(section, dy)) return true;
      return this.probe.overPlot(section, x, y);
    }
    const target = hitTarget(this.probe.hitAt(x, y));
    // over the label column the zoom is about the section's first visible position, never before it
    const width = this.viewer.view.get(section)?.width ?? 0;
    const local = Math.min(Math.max(x - this.viewer.dataX, 0), width);
    // the unit under the pointer, from the placement (a text's in reading order): what a zoom keeps where it is
    const at = this.probe.offsetAt(section, x, y);
    const atY = this.probe.offsetYAt(section, x, y);
    // on macOS Ctrl is no zoom modifier, so a Ctrl+wheel is a pinch whatever its delta; elsewhere a large delta is a mouse
    const pinch =
      e.ctrlKey &&
      pointer.pinchFromCtrlWheel &&
      (this.modifiers.mac || (!e.deltaMode && Math.abs(dy) <= pointer.pinchMaxDelta));
    const plot = this.probe.overPlot(section, x, y);
    if (pinch) {
      // the pinch's own modifiers: none (the Ctrl is the gesture's, not a key held)
      if (this.ringCut.zoom(section, NoModifiers, target, dy, x, y, true)) return true;
      const taken = this.viewer.bindings.resolve('pinch', NoModifiers, target) !== undefined;
      if (taken) nav.pinch(section, Math.exp(-dy * pointer.pinchSpeed), local, NoModifiers, target, at, atY);
      this.viewer.schedule();
      return taken || plot;
    }
    const mods = this.modifiers.of(e);
    // the wheel's chain (_spec/behaviors.md "Input", The one rail): its vertical delta scrolls a rows band or a lanes band
    // under the pointer first, then the section past its cap (a text's lines, a tracks section's tracks), then the page
    const overflowing = scrolledSection(this.viewer.frame?.layout, section) !== undefined;
    const textBox = this.viewer.placementOf(section)?.clip === true && this.viewer.view.layoutOf(section) === 'text';
    // a text takes no other wheel (Cmd/Ctrl+wheel zooms it as any section)
    const vertical = !mods.mod && !mods.shift && (textBox ? !e.ctrlKey && !e.metaKey : Math.abs(dy) > Math.abs(dx));
    // over a rows band (its cells, its header) the wheel's vertical delta scrolls its rows, the rest pans the columns
    const rowsHit =
      this.probe.hit.ySystem !== undefined || target === 'row' || target === 'summary-row' || target === 'tree-node';
    const rows = rowsHit && !mods.mod && !mods.shift ? this.viewer.behavior<RowsBehavior>('rows') : undefined;
    // only over a rows layer's own band: a `row` hit of another layer (a gutter's) pans as any
    const over = rows && this.probe.hit.layer !== undefined ? rows.lay(trackOfLayer(this.probe.hit.layer)) : undefined;
    if (
      rows &&
      over?.key === this.probe.hit.layer &&
      this.probe.hit.layer !== undefined &&
      Math.abs(dy) >= Math.abs(dx)
    ) {
      const scrolled = rows.wheel(trackOfLayer(this.probe.hit.layer), dy);
      this.viewer.schedule();
      if (scrolled || !overflowing) return scrolled;
      return this._scrollSection(section, dy);
    }
    // over a ranges layer whose lanes overflow its band the wheel's vertical delta scrolls them (the rows behavior's); at
    // their end it goes on to the section, then the page
    const lanesLayer = this.probe.hitAt(x, y)?.layer;
    if (lanesLayer !== undefined && vertical && !textBox) {
      if (this.viewer.behavior<RowsBehavior>('rows')?.wheelLanes(lanesLayer, dy)) {
        this.viewer.schedule();
        return true;
      }
    }
    if (textBox && !e.ctrlKey && !e.metaKey) return this._scrollBox(section, dy);
    if (overflowing && vertical) return this._scrollSection(section, dy);
    // a plain vertical wheel nothing of the view scrolled by: the page's (`pointer.verticalWheel: page`), by the axis
    // the gesture latched (a diagonal swipe never alternates between the page and a pan)
    if (pointer.verticalWheel === 'page' && !plot && this._wheelAxis(e, dx, dy) === 'vertical') return false;
    if (this.ringCut.zoom(section, mods, target, dy, x, y)) return true;
    const taken = this.viewer.bindings.resolve('wheel', mods, target) !== undefined;
    if (taken) nav.wheel(section, dx, dy, local, mods, target, at, atY);
    // the frame asked for after the behavior's own, so a wheel's deltas apply in the frame that draws them
    this.viewer.schedule();
    return taken || plot;
  }
}
