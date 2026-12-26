/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import {
  type Placement,
  type Rail,
  SectionRail,
  railUnitAt,
  type Hit as RenderHit,
  type WindowPart,
} from '@molstar/seq-core/render';
import { cancelFrameCallback, requestFrameCallback } from '@molstar/ui/dom/frame';
import { DomHost } from '@molstar/ui/dom/host';
import type { ModifierState } from '@molstar/seq-viewer/bindings';
import type {
  NavigateBehavior,
  NavigatorBehavior,
  RowsBehavior,
  RowsRailGesture,
  RowsRailWindow,
  SelectBehavior,
  WindowBehavior,
} from '@molstar/seq-viewer/behaviors';
import { isDragSelect } from '@molstar/seq-viewer/behaviors/select';
import { pastEdge, railDrawn, upright } from './input-geometry.js';
import { SectionRailGesture } from './section-scroll.js';
import { axisTotal, type HitTarget, hitTarget } from '@molstar/seq-viewer/models';
import type { SeqViewer } from './viewer.js';
import type { ModifierKeys } from './input-modifiers.js';
import type { FrameProbe } from './input-probe.js';
import type { PointerHover } from './input-hover.js';

/**
 * A drag-select held past a scrolling box's edge scrolls it toward the pointer at this many px a second for each px
 * past the edge, up to `EdgeScrollMax` (fixed: a reading speed near the edge, a page a second far past it; timed by the
 * clock, never by the frame count).
 */
const EdgeScrollRate = 8;
const EdgeScrollMax = 1200;

/**
 * A press and its drag, from the button down to its release or cancel: a drag-select, a window's or a rail's drag, a
 * pan; and what a press that never moved leaves for its click.
 */
export class PressDrag {
  drag:
    | {
        x: number;
        y: number;
        x0: number;
        y0: number;
        section: string;
        target: HitTarget;
        select: boolean;
        /** A window's drag (its part): the `window` behavior's, before the bindings. */
        window: boolean;
        moved: boolean;
        /** A ruler rail's press (its part, outside it a click or a sweep): the `navigator` behavior's. */
        rail?: Rail;
        part?: WindowPart;
        /** A rows rail's press (upright: along the page's y): the rows rail's gesture. */
        rowsRail?: Rail;
      }
    | undefined;
  /** A rows rail's press that never moved: its click centres the rows there (outside the window). */
  rowsRailClick: { track: string; at: number; part: WindowPart; window: RowsRailWindow } | undefined;
  /** The rows rails' gestures (a rows band's scroll and zoom by its rail). */
  private _rowsRailGesture: RowsRailGesture | undefined;
  /** The rows rail's gesture: the `rows` behavior's (none without it: a rows rail then does not move). */
  get rowsRailGesture(): RowsRailGesture | undefined {
    this._rowsRailGesture ??= this.viewer.behavior<RowsBehavior>('rows')?.railGesture();
    return this._rowsRailGesture;
  }
  /** A section rail's gesture: the viewer's own (a section past its cap scrolls in every composition). */
  private _sectionRailGesture: SectionRailGesture | undefined;

  // The getter below makes its object in a method of its own: a closure in a getter makes V8 allocate the getter's
  // context (40 bytes) on every call, the fast path's too, once the slow path has run in optimized code.
  get sectionRailGesture(): SectionRailGesture {
    return (this._sectionRailGesture ??= this._newSectionRailGesture());
  }
  private _newSectionRailGesture(): SectionRailGesture {
    return new SectionRailGesture(this.viewer.view, () => this.viewer.frame?.layout);
  }
  /** A rail's press that never moved: its click (the platform's, after the button went up) centres or not. */
  railClick: { section: string; at: number; part: WindowPart } | undefined;
  /** The window being dragged: its rail is drawn grown wherever the pointer goes. */
  dragHit: RenderHit | undefined;
  /** A drag-select's scroll past its box's edge: its frame callback and the time it last stepped. */
  private _edge: { frame: number; t: number } | undefined;
  /** A drag moved before the button went up: the click the platform sends after it is not one. */
  suppressClick = false;

  constructor(
    private readonly viewer: SeqViewer,
    private readonly probe: FrameProbe,
    private readonly hover: PointerHover,
    private readonly modifiers: ModifierKeys,
  ) {}

  private get navigateBehavior(): NavigateBehavior | undefined {
    return this.viewer.behavior<NavigateBehavior>('navigate');
  }

  private get selectBehavior(): SelectBehavior | undefined {
    return this.viewer.behavior<SelectBehavior>('select');
  }

  private get windowBehavior(): WindowBehavior | undefined {
    return this.viewer.behavior<WindowBehavior>('window');
  }

  private get navigatorBehavior(): NavigatorBehavior | undefined {
    return this.viewer.behavior<NavigatorBehavior>('navigator');
  }

  /** A new press: a click after it is its own. */
  reset(): void {
    this.suppressClick = false;
    this.railClick = undefined;
    this.rowsRailClick = undefined;
  }

  /**
   * A press at (x, y) on a section (`inSection`: undefined over a bridge's band): a drag begins when the bindings give
   * one here.
   */
  begin(x: number, y: number, section: string, inSection: string | undefined, mods: ModifierState): boolean {
    const hit = this.probe.hitAt(x, y);
    // over a bridge's band a drag moves both its sides and selects nothing (_spec/commands.md "Bridges")
    const target = inSection === undefined ? 'empty' : hitTarget(hit);
    // a rows rail's part (_spec/behaviors.md "Input", Navigators, The rows rail): its window scrolls, a grip zooms the rows
    const rowsRail =
      target === 'window' && upright(hit?.navigator) && hit?.layer && !this.modifiers.space
        ? this.probe.rowsRailOf(hit.layer)
        : undefined;
    if (rowsRail && hit?.part) {
      const at = railUnitAt(rowsRail, y);
      const pressed =
        rowsRail.hit.navigator === SectionRail
          ? this.sectionRailGesture.press(rowsRail.key, hit.part, at)
          : this.rowsRailGesture?.press(rowsRail.key, hit.part, at, rowsRail);
      if (!pressed) return false;
      this.drag = {
        x,
        y,
        x0: x,
        y0: y,
        section,
        target,
        select: false,
        window: true,
        moved: false,
        rowsRail,
        part: hit.part,
      };
      this.dragHit = this.probe.renderHit && { ...this.probe.renderHit };
      this.viewer.schedule();
      return true;
    }
    // a ruler rail's part (_spec/behaviors.md "Input", Navigators): its window dragged, outside it a click or a sweep, by
    // the navigator behavior at the rail's scale
    const rail =
      target === 'window' && hit?.navigator === 'rail' && !this.modifiers.space
        ? this.probe.railOf(section)
        : undefined;
    if (rail && hit?.part) {
      const nav = this.navigatorBehavior;
      const at = railUnitAt(rail, x);
      if (!nav || !nav.press(section, hit.part, at, railDrawn(rail, this.viewer))) return false;
      this.drag = {
        x,
        y,
        x0: x,
        y0: y,
        section,
        target,
        select: false,
        window: true,
        moved: false,
        rail,
        part: hit.part,
      };
      this.dragHit = this.probe.renderHit && { ...this.probe.renderHit };
      this.viewer.schedule();
      return true;
    }
    // a window's part is dragged by the window behavior (_spec/behaviors.md "Behaviors", Window), Space+drag still pans
    const win = this.windowBehavior;
    if (target === 'window' && hit?.part && win && !this.modifiers.space) {
      const at = this.probe.offsetAt(section, x, y);
      if (at === undefined || !win.begin(section, hit.part, at)) return false;
      this.drag = { x, y, x0: x, y0: y, section, target, select: false, window: true, moved: false };
      this.dragHit = this.probe.renderHit && { ...this.probe.renderHit };
      return true;
    }
    const action = this.viewer.bindings.resolve('drag', mods, target);
    if (action === undefined) return false;
    // a drag-select (of any mode) begins on what was hit; it selects once the pointer moves past the slop (else it is
    // a click)
    const selecting = isDragSelect(action);
    const select = selecting && !!this.selectBehavior?.beginDrag(section, hit, mods, target);
    if (selecting && !select) return false;
    // a new drag applies its first move whatever the last one did
    this._applied.x = Number.NaN;
    if (this.modifiers.space) this.modifiers.spaceUsed = true;
    this.drag = { x, y, x0: x, y0: y, section, target, select, window: false, moved: false };
    return true;
  }

  /** A drag's move to (x, y), past `move`'s slop test and hit: each kind of drag takes its own. */
  dragTo(x: number, y: number, mods: ModifierState): void {
    const d = this.drag;
    if (!d) return;
    if (d.rowsRail) {
      d.x = x;
      d.y = y;
      const at = railUnitAt(d.rowsRail, y);
      if (d.moved && d.rowsRail.hit.navigator === SectionRail) this.sectionRailGesture.dragTo(at);
      else if (d.moved) this.rowsRailGesture?.dragTo(at);
    } else if (d.rail) {
      d.x = x;
      d.y = y;
      if (d.moved) this.navigatorBehavior?.dragTo(railUnitAt(d.rail, x));
    } else if (d.window) {
      d.x = x;
      d.y = y;
      const at = this.probe.offsetAt(d.section, x, y);
      if (d.moved && at !== undefined) this.windowBehavior?.dragTo(at);
    } else if (d.select) {
      // under the slop: a click's still
      d.x = x;
      d.y = y;
    } else {
      const dx = x - d.x;
      const dy = y - d.y;
      const units = this._arcUnits(d.section, d.x, d.y, x, y);
      d.x = x;
      d.y = y;
      this.navigateBehavior?.drag(d.section, dx, mods, d.target, dy, units);
    }
  }

  /**
   * Round a ring (a layout whose window wraps the origin): the display units the pointer swept from one point to the
   * next, read from the placement by angle, the shorter way round; undefined elsewhere.
   */
  private _arcUnits(section: string, x0: number, y0: number, x1: number, y1: number): number | undefined {
    // the window follows the pointer round a ring (one drawing the whole circle); a linear view pans by px
    // a polar placement (`warpOf`): the rings layout read through the placement contract, never by its class, so a
    // composition that lists no rings bundles none
    if (!this.viewer.view.arcs(section) || !this.viewer.placementOf(section)?.warpOf) return undefined;
    const a = this.probe.offsetAt(section, x0, y0);
    const b = this.probe.offsetAt(section, x1, y1);
    const v = this.viewer.view.get(section);
    const axis = this.viewer.view.resolved.value?.sections.find((s) => s.address === section)?.axis;
    const t = axis && axisTotal(axis);
    if (a === undefined || b === undefined || !v || !t) return undefined;
    const d = b - a;
    return d - Math.round(d / t) * t;
  }

  /** Whether a section scrolls inside its box and its content overflows it (a text taller than its box). */
  private _overflows(p: Placement | undefined): p is Placement {
    return !!p?.clip && p.contentHeight > p.box.height;
  }

  /**
   * A drag-select's pointer past its scrolling box's top or bottom (_spec/behaviors.md "Input"): the box scrolls toward
   * it, faster the further past, timed by the clock; the selection extends to what comes under the held pointer.
   * Stops when the pointer comes back in, the content ends or the drag ends.
   */
  private _edgeScroll(): void {
    const d = this.drag;
    const p = d?.select ? this.viewer.placementOf(d.section) : undefined;
    const past = this._overflows(p) && d ? pastEdge(p, d.y) : 0;
    if (!past) return this._stopEdge();
    if (this._edge) return;
    const step = () => {
      const e = this._edge;
      const g = this.drag;
      if (!e || !g?.select || this.viewer.retired) return this._stopEdge();
      const pl = this.viewer.placementOf(g.section);
      const by = this._overflows(pl) ? pastEdge(pl, g.y) : 0;
      const now = DomHost.now();
      const dt = Math.max(0, now - e.t);
      e.t = now;
      if (!by) return this._stopEdge();
      const speed = Math.sign(by) * Math.min(EdgeScrollMax, EdgeScrollRate * Math.abs(by));
      const before = this.viewer.view.get(g.section)?.start;
      this.viewer.view.panPx(g.section, 0, (speed * dt) / 1000);
      // what comes under the held pointer joins the drag through the frame's one application (`applyDrag`): a move in
      // the same frame writes nothing twice; the next step reads the frame this one asks
      this._dragDue = true;
      this.viewer.schedule();
      if (this.viewer.view.get(g.section)?.start === before && dt > 0) return this._stopEdge();
      e.frame = requestFrameCallback(step);
    };
    this._edge = { frame: requestFrameCallback(step), t: DomHost.now() };
  }

  private _stopEdge(): void {
    if (this._edge) cancelFrameCallback(this._edge.frame);
    this._edge = undefined;
  }

  /** A drag-select's move not yet applied: the next frame applies the pointer's last place, once. */
  private _dragDue = false;

  /**
   * A drag-select's moves since the last frame, applied once (_spec/models.md "SelectionModel and HighlightModel",
   * Drags): the hit under the pointer's last place, the selection written to it, the scroll past the box's edge. What
   * the viewer's frame calls before it reads the emphasis, and what the release calls before it ends the drag.
   */
  applyDrag(): void {
    if (!this._dragDue) return;
    this._dragDue = false;
    const d = this.drag;
    if (!d?.select || !d.moved || this.viewer.retired) return;
    // the pointer where it was last applied, over the same picture: nothing to hit again (a held pointer's frames)
    const a = this._applied;
    if (d.x === a.x && d.y === a.y && this.viewer.frame?.layout === a.layout) return;
    this._dragSelect(d.section, d.x, d.y);
    this._edgeScroll();
  }

  /** Where a drag-select was last applied: the pointer's place and the layout it was hit on. */
  private readonly _applied: { x: number; y: number; layout: unknown } = { x: Number.NaN, y: 0, layout: undefined };

  /** A drag-select to the pointer: the position under it in reading order (the placement's nearest unit). */
  private _dragSelect(section: string, x: number, y: number): void {
    const a = this._applied;
    a.x = x;
    a.y = y;
    a.layout = this.viewer.frame?.layout;
    this.selectBehavior?.dragTo(
      section,
      x - this.viewer.dataX,
      this.probe.hitAt(x, y),
      this.probe.offsetAt(section, x, y),
    );
  }

  /**
   * A drag-select's move (_spec/models.md "SelectionModel and HighlightModel", Drags): its place kept for the frame,
   * which hits it once and writes the range from where it began to it (in reading order, read from the placement even
   * past the data); no hit, no hover and no card here (the card is told a drag runs).
   */
  selectMove(d: { x: number; y: number }, x: number, y: number): void {
    d.x = x;
    d.y = y;
    this._dragDue = true;
    this.viewer.schedule();
  }

  /** A finger was held: the press ends with no effect (the drag-select it began cancelled, the click after it none). */
  abandon(): void {
    if (this.drag?.select) this.selectBehavior?.cancelDrag();
    this.drag = undefined;
    this.suppressClick = true;
  }

  /** The press's end: its drag's, or what a press that never moved leaves for its click. */
  up(): void {
    const d = this.drag;
    if (!d) return;
    this.hover.card?.released();
    this._stopEdge();
    if (this.dragHit) {
      this.dragHit = undefined;
      this.viewer.schedule();
    }
    if (d.rowsRail) {
      const r = d.rowsRail;
      const g = r.hit.navigator === SectionRail ? this.sectionRailGesture : this.rowsRailGesture;
      // a press that never moved waits for its click: outside the window it centres the rows there
      if (!d.moved) {
        g?.cancel();
        this.rowsRailClick = {
          track: r.key,
          at: railUnitAt(r, d.y0),
          part: d.part ?? 'body',
          window: { start: r.start, end: r.end, total: r.total, width: r.width, hit: r.hit },
        };
      } else g?.release();
      this.suppressClick = true;
      this.drag = undefined;
      return;
    }
    if (d.rail) {
      const nav = this.navigatorBehavior;
      // a press that never moved waits for its click (the platform's, with its count): outside the window it centres
      if (!d.moved) {
        nav?.cancel();
        this.railClick = { section: d.section, at: railUnitAt(d.rail, d.x0), part: d.part ?? 'body' };
      } else nav?.release();
      // the click the platform sends after it is the rail's
      this.suppressClick = true;
      this.drag = undefined;
      return;
    }
    if (d.window) this.windowBehavior?.end();
    // the last moves land before the drag ends: the full selection resolved once, on release
    this.applyDrag();
    if (d.select) this.selectBehavior?.endDrag();
    this.suppressClick = d.moved;
    this.drag = undefined;
    // a drag-select that moved: the hover where the pointer rests again, and a frame (what follows the frame: a host's
    // twin waiting for the release)
    if (d.select && d.moved) this.hover.back();
  }

  /** Esc during a drag cancels it; false when none runs that Esc cancels. */
  cancel(): boolean {
    // Esc during a drag-select cancels it: the selection before it comes back, and the click after it is none
    // Esc during a window's drag puts the view back where the press found it
    if (this.drag?.window) {
      if (this.drag.rowsRail?.hit.navigator === SectionRail) this.sectionRailGesture.cancel();
      else if (this.drag.rowsRail) this.rowsRailGesture?.cancel();
      else if (this.drag.rail) this.navigatorBehavior?.cancel();
      else this.windowBehavior?.cancel();
      this.dragHit = undefined;
      this.drag = undefined;
      this.suppressClick = true;
      return true;
    }
    if (this.drag?.select) {
      const moved = this.drag.moved;
      this._dragDue = false;
      this._stopEdge();
      this.selectBehavior?.cancelDrag();
      this.drag = undefined;
      this.suppressClick = true;
      if (moved) this.hover.back();
      return true;
    }
    return false;
  }
}
