/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { classes } from './_generated/dock.module.css.js';
import { Icon } from '../components/icon/icon.js';
import { DomHost, effect, eventTarget, flush, focusables, frameState, on, onCleanup, watch } from '../dom/index.js';
import { type DockSource, dockPlaces, dockSource } from './dock-read.js';
import { DockFolds } from './dock-folds.js';
import { DockOverlay, DockWindowMove } from './dock-overlay.js';
import type { DockBoxes, DockDragged, DockZone } from './dock-targets.js';
import { DefaultWindowSize, type DockTarget, findGroup, findView, type Rect, type ViewRef } from './layout.js';
import { registerMoveTo } from './move-to.js';
import type { ShellModel } from './shell-model.js';
import { shownViews } from './view-helpers.js';

// Every move of a view as one drag onto a target (shell §3.10, docking L4): a press on a tab, a docked view's header, a
// rail button or a group header's empty part, moved past `DragSlopPx` (a long press on touch), shows the targets; the
// drop is one `move` of the person's. Pointer events, never HTML5 drag and drop (a file drop is never confused with it).
// One delegated listener on the document, mounted with the desktop layout; the frame lane runs a frame's work.

/** A press moves this far (px) before a drag starts: a click stays a click. */
export const DragSlopPx = 4;
/** On touch, a press held this long (ms) starts the drag (`dom/long-press`'s). */
export const DragLongPressMs = 500;
/** On touch, a move past this (px) before the long press is a scroll, never a drag. */
export const DragTouchSlopPx = 10;

/** A press that may become a drag. */
interface Press {
  readonly source: DockSource;
  readonly pointer: number;
  readonly x: number;
  readonly y: number;
  readonly touch: boolean;
  /** The layout is locked: the press starts no drag, but says so (docking L1) once it would have. */
  readonly locked: boolean;
  timer?: unknown;
}

/**
 * A window dragged by its header (docking L4): it follows the pointer by a transform (`DockWindowMove`), the press's
 * offset kept, and docks only on a guide; the layout is written once, at the drop (one undo step).
 */
interface WindowDrag {
  readonly id: string;
  /** Its rectangle at the start (the main area's px). */
  readonly start: Rect;
}

/** A drag on. */
interface Drag {
  readonly source: DockSource;
  readonly window?: WindowDrag;
  readonly pointer: number;
  /** The targets, made at the start (and again when a folded part unfolds under the drag). */
  zones: readonly DockZone[];
  /** The main area (client px): a window's rectangle is relative to it. */
  main: Rect;
  /** What the drag is called: the view's title, a group's "Files and 2 more". */
  readonly title: string;
}

/**
 * The drag's overlay and its one listener (shell §3.10): made once with the desktop layout, the overlay shown from a
 * drag's start to its end. Returns the overlay and the polite status that says where a drop went.
 */
export function DockDrag(props: { shell: ShellModel }) {
  const { shell } = props;
  const t = shell.labels;
  const marks = (<div class={classes.marks} />) as HTMLElement;
  const preview = (<div class={classes.preview} hidden />) as HTMLElement;
  const pill = (<div class={classes.pill} hidden />) as HTMLElement;
  const ghost = (<div class={classes.ghost} hidden />) as HTMLElement;
  const root = (
    <div class={classes.overlay} hidden aria-hidden="true" data-msui-dock="" data-zone="none">
      {marks}
      {preview}
      {pill}
      {ghost}
    </div>
  ) as HTMLElement;
  const live = (<div class={classes.live} role="status" aria-live="polite" />) as HTMLElement;
  const overlay = new DockOverlay({ root, marks, preview, pill, ghost });
  const windowMove = new DockWindowMove();
  const doc = root.ownerDocument;
  const win = doc.defaultView;

  let press: Press | undefined;
  let drag: Drag | undefined;
  /** The pointer's last place (client px), read by the frame. */
  const at = { x: 0, y: 0 };
  /** The click the browser sends after a drop is the drag's, not the tab's (it would select or fold). */
  let swallowClick = false;
  /** The pointer of a drag cancelled while still down: its release's click is the drag's too. */
  let cancelled: number | undefined;

  const shellRoot = () => root.closest<HTMLElement>('[data-msui-shell]');
  const say = (text: string) => {
    live.textContent = text;
  };
  // what the shell says itself (a view the person hid, with its way back)
  effect(shell.said, (s) => s && say(s.text));
  const viewsOf = (d: DockDragged): readonly ViewRef[] =>
    d.kind === 'view' ? [d.ref] : (findGroup(shell.layout.value, d.id)?.group.views ?? []);
  const movable = (d: DockDragged, ignoreLock = false) => {
    const views = viewsOf(d);
    return views.length > 0 && views.every((v) => shell.mayMove(v, ignoreLock));
  };
  const titleOf = (d: DockDragged): string => {
    if (d.kind === 'view') return shell.paneTitle(d.ref).value;
    const g = findGroup(shell.layout.value, d.id)?.group;
    const shown = shownViews(shell, g);
    const lead = g?.active ?? shown[0];
    return t.dockGroup(lead ? shell.paneTitle(lead).value : '', Math.max(0, shown.length - 1));
  };

  // The frame lane: a move offers a tick; the frame runs the hit test and the overlay's writes once.
  const tick = frameState(0);
  let ticks = 0;
  /** A frame: the hit test and the overlay; a window's drag moves its window where no guide is hit. */
  const frame = () => {
    const d = drag;
    if (!d) return;
    const current = overlay.frame(at.x, at.y);
    folds.frame(at.x, at.y);
    // A window's drag: the window follows where no guide is hit (a transform: the layout waits for the drop).
    if (d.window && current < 0) windowMove.frame(at.x, at.y);
  };
  watch([tick], frame);

  const endPress = () => {
    if (press?.timer !== undefined) DomHost.clearTimeout(press.timer);
    press = undefined;
  };
  /** A drag attempt on a locked layout (past the slop, or the long press): said once, the press over. */
  const refuseLocked = () => {
    endPress();
    say(t.layoutLocked);
  };

  /** The boxes read and the targets made (at the start; again after a folded part unfolds or folds back). */
  const build = (host: HTMLElement, dragged: DockDragged) => {
    const { boxes, zones } = dockPlaces(shell, host, dragged);
    folds.read(boxes);
    return { boxes, zones };
  };

  /** The overlay for the targets: outlined, the guides made. */
  const show = (d: Drag, boxes: DockBoxes) => {
    const { dragged } = d.source;
    const lead = dragged.kind === 'view' ? dragged.ref : findGroup(shell.layout.value, dragged.id)?.group.active;
    // The overlay covers the shell (its containing block): drawn relative to the shell's box (hidden, it has none).
    const o = boxes.shell;
    const draggedGroup = dragged.kind === 'group' ? dragged.id : undefined;
    const outlines = boxes.groups.filter((g) => g.id !== draggedGroup).map((g) => g.box);
    if (boxes.content) outlines.push(boxes.content);
    if (boxes.rail) outlines.push(boxes.rail.box);
    overlay.begin({
      canvas: canvasInk(boxes),
      zones: d.zones,
      origin: { x: o.x, y: o.y },
      width: o.width,
      outlines,
      main: boxes.main,
      windowSize: (lead && shell.view(lead)?.size) || DefaultWindowSize,
      windowLabel: t.dockWindow,
      floatOutside: shell.dropOutside === 'float',
      guidesOnly: !!d.window,
    });
  };

  /**
   * The canvas's ink over the main area (docking Defaults, stage §2): the stage's chrome theme, when the main area holds
   * the shell's stage; the views in the main area (the region's panes, the windows) keep the surface's.
   */
  const canvasInk = (boxes: DockBoxes) => {
    const main = shellRoot()?.querySelector('[data-msui-shell-main]');
    const ink = main?.querySelector('[data-msui-stage] [data-msui-theme]');
    const theme = ink?.closest('[data-msui-shell]') === shellRoot() ? ink?.getAttribute('data-msui-theme') : undefined;
    if (!theme) return undefined;
    const m = boxes.main;
    const covers = boxes.groups
      .map((g) => g.box)
      .filter((b) => b.x >= m.x && b.y >= m.y && b.x + b.width <= m.x + m.width && b.y + b.height <= m.y + m.height);
    return { box: m, theme, covers };
  };

  /** The layout as the drag last read it (`rebuild`). */
  let readLayout: unknown;

  /** The layout changed under the drag (a folded part, the app): its boxes and targets read again, once. */
  const rebuild = () => {
    const d = drag;
    const host = shellRoot();
    if (!d || !host) return;
    readLayout = shell.layout.value;
    flush();
    const { boxes, zones } = build(host, d.source.dragged);
    d.zones = zones;
    d.main = boxes.main;
    show(d, boxes);
    tick.offer(++ticks);
  };
  const folds = new DockFolds(shell, () => {
    if (shell.layout.value !== readLayout) rebuild();
  });

  /**
   * Anyone else's change mid-drag (shell §3.10): the dragged view (or group) gone from the registry or the layout
   * cancels, said; any other layout change reads the targets again, so no drop goes to a place that is gone.
   */
  const sync = () => {
    const d = drag;
    if (!d) return;
    const views = viewsOf(d.source.dragged);
    const l = shell.layout.value;
    if (!views.length || views.some((v) => !shell.view(v) || !findView(l, v))) return cancel(true);
    if (l !== readLayout) rebuild();
  };
  watch([shell.layout, shell.views], sync);

  /** The press becomes a drag: the boxes read once, the targets made, the overlay shown. */
  const begin = (p: Press, x: number, y: number) => {
    endPress();
    const host = shellRoot();
    if (!host) return;
    const { dragged } = p.source;
    const { boxes, zones } = build(host, dragged);
    const lead = dragged.kind === 'view' ? dragged.ref : findGroup(shell.layout.value, dragged.id)?.group.active;
    const def = lead ? shell.view(lead) : undefined;
    const rect = p.source.window ? findGroup(shell.layout.value, p.source.window)?.window?.rect : undefined;
    const winEl = p.source.window
      ? [...host.querySelectorAll<HTMLElement>('[data-window]')].find(
          (e) => e.getAttribute('data-window') === p.source.window,
        )
      : undefined;
    const window: WindowDrag | undefined =
      p.source.window && rect && winEl ? { id: p.source.window, start: rect } : undefined;
    if (window && rect && winEl)
      windowMove.begin(
        winEl,
        rect,
        p.x - (boxes.main.x + rect.x),
        p.y - (boxes.main.y + rect.y),
        boxes.main,
        shell.area.value,
      );
    const d: Drag = { source: p.source, pointer: p.pointer, zones, main: boxes.main, title: titleOf(dragged), window };
    drag = d;
    readLayout = shell.layout.value;
    ghost.replaceChildren(...(def ? [(<Icon name={def.icon} />) as Node] : []), (<span>{d.title}</span>) as Node);
    show(d, boxes);
    // The first frame in the frame lane, as every one after it.
    at.x = x;
    at.y = y;
    tick.offer(++ticks);
  };

  /** Ends a drag or a press with nothing moved. */
  const cancel = (said = false) => {
    endPress();
    const d = drag;
    if (!d) return;
    drag = undefined;
    cancelled = d.pointer;
    overlay.end();
    folds.end();
    folds.commit();
    // A window moved by the drag: back where it was (its transform gone; the layout was never written).
    windowMove.end();
    if (said) say(t.moveCancelled);
  };

  /** The drop (docking L4): the target's `move`, the person's (one undo step); a refused one moves nothing. */
  const drop = (x: number, y: number) => {
    sync();
    const d = drag;
    if (!d) return;
    at.x = x;
    at.y = y;
    frame();
    const z = overlay.zone;
    const floating = overlay.floating;
    const f = overlay.float;
    drag = undefined;
    overlay.end();
    // What the drag unfolded folds again, but the group the drop goes into.
    const into =
      z && !z.refused
        ? z.target.kind === 'tab'
          ? z.target.group
          : z.target.kind === 'split'
            ? z.target.node
            : undefined
        : undefined;
    folds.end(into);
    try {
      dropOn(d, z, floating, f);
    } finally {
      // The drop's move and the hover's unfold before it: one step (its undo folds the part again).
      folds.commit();
    }
  };

  const dropOn = (d: Drag, z: DockZone | undefined, floating: boolean, f: Rect) => {
    if (d.window) return dropWindow(d, d.window, z);
    let target: DockTarget | undefined;
    let where = '';
    if (floating) {
      const m = d.main;
      target = { kind: 'float', rect: { x: f.x - m.x, y: f.y - m.y, width: f.width, height: f.height } };
      where = t.dockWindow;
    } else if (z && !z.refused) {
      target = z.target;
      where = z.label;
    } else if (z?.refused) return say(z.reason ?? (z.refused === 'unchanged' ? t.layoutUnchanged : t.dockNowhere));
    // Nowhere (`dropOutside: 'cancel'`): nothing moved, said.
    if (!target) return say(t.moveCancelled);
    const { dragged } = d.source;
    const refused =
      dragged.kind === 'view'
        ? shell.move(dragged.ref, target, { by: 'person' })
        : shell.moveGroup(dragged.id, target, { by: 'person' });
    if (refused) {
      const who = refused.ref ? shell.paneTitle(refused.ref).value : d.title;
      if (refused.refused === 'standsAlone') say(t.standsAlone(who));
      else if (refused.refused === 'cannotMove') say(t.cannotMove(who));
      else if (refused.refused === 'layoutLocked') say(t.layoutLocked);
      else if (refused.refused === 'unchanged') say(t.layoutUnchanged);
      else say(t.dockNowhere);
      return;
    }
    say(t.moved(d.title, where));
    const lead = dragged.kind === 'view' ? dragged.ref : findGroup(shell.layout.value, dragged.id)?.group.active;
    if (lead) focusView(lead);
  };

  /** A window's drop (docking L4): on a guide it docks there; elsewhere it stays where it was moved. One step. */
  const dropWindow = (d: Drag, w: WindowDrag, z: DockZone | undefined) => {
    const moved = windowMove.moved;
    const { x, y } = windowMove.rect;
    windowMove.end();
    if (z && !z.refused) {
      const lead = findGroup(shell.layout.value, w.id)?.group.active;
      const refused = shell.moveGroup(w.id, z.target, { by: 'person' });
      if (!refused) {
        say(t.moved(d.title, z.label));
        if (lead) focusView(lead);
        return;
      }
    }
    if (z?.reason) say(z.reason);
    else if (moved) {
      // The one write of the gesture: one undo step.
      shell.setWindowRect(w.id, { ...w.start, x, y }, { by: 'person' });
      say(t.windowMoved(d.title));
    }
  };

  /** The moved view has the focus in its group: its tab, its rail button, or its frame's first control. */
  const focusView = (ref: ViewRef) => {
    flush();
    const host = shellRoot();
    const frame = [...(host?.querySelectorAll<HTMLElement>('[data-msui-view]') ?? [])].find(
      (f) => f.getAttribute('data-msui-view') === ref,
    );
    const tab = frame?.querySelector<HTMLElement>('header [role="tab"][aria-selected="true"]');
    const rail = [...(host?.querySelectorAll<HTMLElement>('nav [data-rail-button][data-ref]') ?? [])].find(
      (b) => b.getAttribute('data-ref') === ref,
    );
    const first = frame ? focusables(frame)[0] : undefined;
    (tab ?? rail ?? first)?.focus({ preventScroll: true });
  };

  // Move to (docking L5): its places are read here, its active row shown with this overlay, its move said and focused as
  // a drop's.
  let previewing: object | undefined;
  onCleanup(
    registerMoveTo(shell, {
      read: (ref, by) => {
        const host = shellRoot();
        if (!host || drag) return undefined;
        const { boxes, zones } = dockPlaces(shell, host, { kind: 'view', ref }, { by, unboxed: true });
        const read = {
          zones,
          preview: (zone: DockZone) => {
            if (previewing !== read) {
              previewing = read;
              const o = boxes.shell;
              overlay.begin({
                quiet: true,
                zones,
                origin: { x: o.x, y: o.y },
                width: o.width,
                outlines: [],
                main: boxes.main,
                windowSize: shell.view(ref)?.size ?? DefaultWindowSize,
                windowLabel: t.dockWindow,
              });
            }
            overlay.preview(zone);
            return () => {
              if (previewing !== read) return;
              previewing = undefined;
              overlay.end();
            };
          },
        };
        return read;
      },
      moved: (ref, text) => {
        if (text) say(text);
        focusView(ref);
      },
    }),
  );

  on<PointerEvent>(
    doc,
    'pointerdown',
    (e) => {
      swallowClick = false;
      if (drag) {
        // Another button or finger mid-drag cancels it.
        if (e.pointerId !== drag.pointer || e.button !== 0) cancel(true);
        return;
      }
      cancelled = undefined;
      // Another finger while one is pressed: not this press's.
      if (press && e.pointerId !== press.pointer) return;
      endPress();
      if (e.button !== 0) return;
      const host = shellRoot();
      const target = eventTarget(e);
      if (!host || !(target instanceof Element) || !host.contains(target)) return;
      const source = dockSource(shell, host, target);
      // A fixed view (not chosen, docking L1) starts no drag: its press stays a click.
      if (!source || !movable(source.dragged, true)) return;
      // Locked: a chosen view's drag starts nothing and says why, once.
      const locked = shell.locked.value;
      // A header's text is no selection; a window's header is the drag's, not the window's own move (shell §3.4).
      if (source.header && !locked) e.preventDefault();
      const touch = e.pointerType === 'touch' || e.pointerType === 'pen';
      const p: Press = { source, pointer: e.pointerId, x: e.clientX, y: e.clientY, touch, locked };
      press = p;
      const start = () => (locked ? refuseLocked() : begin(p, p.x, p.y));
      if (touch) p.timer = DomHost.setTimeout(() => press === p && start(), DragLongPressMs);
    },
    { capture: true },
  );
  const view = win ?? doc;
  on<PointerEvent>(
    view,
    'pointermove',
    (e) => {
      const p = press;
      if (p && !drag && e.pointerId === p.pointer) {
        const d = Math.hypot(e.clientX - p.x, e.clientY - p.y);
        // On touch, a move before the long press is a scroll.
        if (p.touch) {
          if (d > DragTouchSlopPx) endPress();
          return;
        }
        if (d < DragSlopPx) return;
        if (p.locked) return refuseLocked();
        begin(p, e.clientX, e.clientY);
      }
      if (!drag || e.pointerId !== drag.pointer) return;
      // Another button pressed mid-drag: a real mouse sends no second pointerdown, but a move whose buttons gained one.
      if ((e.buttons & ~1) !== 0) {
        cancel(true);
        return;
      }
      e.preventDefault();
      // Leaving the window cancels.
      if (win && (e.clientX < 0 || e.clientY < 0 || e.clientX >= win.innerWidth || e.clientY >= win.innerHeight)) {
        cancel(true);
        return;
      }
      at.x = e.clientX;
      at.y = e.clientY;
      tick.offer(++ticks);
    },
    { capture: true },
  );
  on<PointerEvent>(
    view,
    'pointerup',
    (e) => {
      if (press && e.pointerId === press.pointer) endPress();
      const wasCancelled = cancelled !== undefined && cancelled === e.pointerId;
      cancelled = undefined;
      if (!wasCancelled && (!drag || e.pointerId !== drag.pointer)) return;
      swallowClick = true;
      DomHost.setTimeout(() => {
        swallowClick = false;
      }, 0);
      if (drag) drop(e.clientX, e.clientY);
    },
    { capture: true },
  );
  on<PointerEvent>(
    view,
    'pointercancel',
    (e) => {
      if ((press && e.pointerId === press.pointer) || (drag && e.pointerId === drag.pointer)) cancel(!!drag);
    },
    { capture: true },
  );
  on<MouseEvent>(
    view,
    'click',
    (e) => {
      if (!swallowClick) return;
      swallowClick = false;
      e.preventDefault();
      e.stopPropagation();
    },
    { capture: true },
  );
  on<KeyboardEvent>(
    view,
    'keydown',
    (e) => {
      if (e.key !== 'Escape' || !drag) return;
      e.preventDefault();
      e.stopPropagation();
      cancel(true);
    },
    { capture: true },
  );
  // A right-click mid-drag (or the one that cancelled it, until its release) opens no menu: the press is the drag's. So
  // with a touch press that may become one (Android sends `contextmenu` near the long press's 500 ms, as `longPress`
  // swallows it): a long press on a drag source is the drag's, never also a menu.
  on<MouseEvent>(
    view,
    'contextmenu',
    (e) => {
      if (!drag && cancelled === undefined && !press?.touch) return;
      e.preventDefault();
      e.stopPropagation();
    },
    { capture: true },
  );
  // A touch's moves are the drag's once it started (shell §3.10): the browser pans nothing then. A tab takes `pan-x`
  // (its strip scrolls under a swipe before the long press), so the drag claims the moves here.
  on<TouchEvent>(
    view,
    'touchmove',
    (e) => {
      if (drag && e.cancelable) e.preventDefault();
    },
    { capture: true, passive: false },
  );
  if (win) on(win, 'blur', () => cancel(!!drag));
  on<MouseEvent>(doc.documentElement, 'mouseleave', (e) => {
    if (drag && !e.relatedTarget) cancel(true);
  });
  onCleanup(() => cancel());

  return (
    <>
      {root}
      {live}
    </>
  );
}
