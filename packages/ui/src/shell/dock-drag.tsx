/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import {
  announce,
  DomHost,
  follow,
  eventTarget,
  flush,
  focusables,
  on,
  onCleanup,
  requireScope,
  runInScope,
} from '../dom/index.js';
import { openMenuBelow } from '../components/context-menu/context-menu.js';
import type { DockSession } from './dock-session.js';
import { dockLoader } from './dock-load.js';
import { type DockSource, dockSource, viewsOf } from './dock-source.js';
import { type ViewRef } from './layout.js';
import { ViewHandleAttr } from './view-handle.js';
import { moveToArrived, registerMoveTo } from './move-to.js';
import { placementRows } from './placement-items.js';
import type { ShellModel } from './shell-model.js';

// Every move of a view as one drag onto a target (shell §3.10, docking L4): a press on a tab, a docked view's header, a
// rail button or a group header's empty part, moved past `DragSlopPx` (a long press on touch), shows the targets; the
// drop is one `move` of the person's. Pointer events, never HTML5 drag and drop (a file drop is never confused with it).
// One delegated listener on the document, mounted with the desktop layout. This file is the press: its slop and long-press
// timing, the locked and fixed checks, the swallowed click and contextmenu. The drag itself (the targets, the boxes, the
// overlay and its CSS, the hover folds, the drop: `dock-session.tsx`) loads by `import()` from the first press on a drag
// source (`dock-load.ts`), so it is there when the slop is passed; a drag that passes the slop sooner waits for it with the
// pointer's last place kept, and Escape cancels it as it cancels a drag on.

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

/** A press that passed its slop before the drag's chunk arrived: the drag it will be, at the pointer's last place. */
interface Waiting {
  readonly press: Press;
  x: number;
  y: number;
  /** The pointer was released meanwhile: the drop follows the start. */
  released?: { x: number; y: number };
}

/** Without `requestIdleCallback`, the chunk loads this long (ms) after the mount. */
export const DockIdleMs = 200;

/** What marks a header, a tab or a button of a frame that may be pressed on to drag or to open its menu. */
const Pressable =
  '[data-msui-view] > header, [data-rail-button], [data-edge-button], [role="tab"], [data-band-end], [data-msui-view-handle]';

/**
 * The drag's one listener (shell §3.10): made once with the desktop layout. Where a drop went is said by the announcer
 * (dom §7). Returns its place in the shell (an empty, hidden mark) and, once the drag's chunk loaded, the overlay
 * beside it.
 */
export function DockDrag(props: { shell: ShellModel }) {
  const { shell } = props;
  const t = shell.labels;
  const owner = requireScope('DockDrag');
  const place = (<span hidden data-dock-place="" />) as HTMLElement;
  const doc = place.ownerDocument;
  const win = doc.defaultView;

  let press: Press | undefined;
  let waiting: Waiting | undefined;
  let session: DockSession | undefined;
  /** The click the browser sends after a drop is the drag's, not the tab's (it would select or fold). */
  let swallowClick = false;
  /** The pointer of a drag cancelled while still down: its release's click is the drag's too. */
  let cancelled: number | undefined;

  const shellRoot = () => place.closest<HTMLElement>('[data-msui-shell]') ?? undefined;
  const say = (text: string) => announce(text, { scope: owner, from: place });
  // what the shell says itself (a view the person hid, with its way back); what it said before is not said again
  follow(shell.said, (s, first) => !first && s && say(s.text));
  const movable = (source: DockSource, ignoreLock = false) => {
    const views = viewsOf(shell, source.dragged);
    return views.length > 0 && views.every((v) => shell.mayMove(v, ignoreLock));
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

  // A view back in its docked home (shell §2.1, A docked home) from where the focus was (its frame over the content, its
  // pane, its menu's button, gone with it): the focus on its tab there; the focus anywhere else stays.
  follow(shell.placements.moved, (m, first) => {
    if (first || !m || m.to.placement !== 'off' || !shell.view(m.ref)?.placements?.home) return;
    if (!shell.placements.atHome(m.ref)) return;
    DomHost.setTimeout(() => {
      const a = doc.activeElement;
      if (!disposed && (!a || a === doc.body || !a.isConnected)) focusView(m.ref);
    }, 0);
  });

  let disposed = false;
  /** The drag's session, made in this view's scope once the chunk is here (none before). */
  const ensure = (): DockSession | undefined => {
    if (session) return session;
    const module = dockLoader.module;
    if (!module || disposed) return undefined;
    session = runInScope(owner, () =>
      module.createDockSession(shell, {
        say,
        shellRoot,
        focusView,
        cancelled: (pointer) => {
          cancelled = pointer;
        },
      }),
    );
    // beside its mark, in the shell (the overlay covers its containing block)
    place.before(session.root);
    // what lists Move to (the palette's presets) is made again
    moveToArrived(shell);
    return session;
  };
  /** Starts loading the drag's chunk (the first call imports it; a failure is tried again by the next press). */
  const warm = () => {
    if (!dockLoader.module) dockLoader.load().catch(() => {});
  };
  // The chunk stays out of the first load but is there before a person needs it (Move to from a menu, the palette): it
  // loads when the browser is idle after the mount (a timer where there is no idle callback).
  const idle = (): (() => void) => {
    const run = () => void dockLoader.load().then(ensure, () => {});
    if (win && typeof win.requestIdleCallback === 'function') {
      const h = win.requestIdleCallback(run);
      return () => win.cancelIdleCallback(h);
    }
    const h = DomHost.setTimeout(run, DockIdleMs);
    return () => DomHost.clearTimeout(h);
  };
  if (!dockLoader.module) onCleanup(idle());
  const dragging = () => waiting !== undefined || session?.dragging === true;
  const dragPointer = () => waiting?.press.pointer ?? session?.pointer;

  /**
   * The view's handle (shell §2.1, A view's handle) an event is on, in this shell, whose press is the shell's (not one
   * whose press is its own, `data-own-press`: a toolbar button with the places as its menu already).
   */
  const handleAt = (target: EventTarget | null): { el: HTMLElement; ref: ViewRef } | undefined => {
    const host = shellRoot();
    if (!host || !(target instanceof Element)) return undefined;
    const el = target.closest<HTMLElement>(`[${ViewHandleAttr}]`);
    if (!el || el.closest('[data-msui-shell]') !== host || el.hasAttribute('data-own-press')) return undefined;
    const ref = el.getAttribute(ViewHandleAttr)!;
    return shell.view(ref) ? { el, ref } : undefined;
  };
  /** The view's places as a menu under its handle (`placementRows`); opened by the keys, the focus in it. */
  const places = (el: HTMLElement, ref: ViewRef, pointer: boolean) => {
    const rows = placementRows(shell, ref);
    if (rows.length) openMenuBelow(el.closest<HTMLElement>('.msui-root') ?? doc.body, el, rows, undefined, { pointer });
  };
  /** A handle's keys: Shift+F10 and the menu key on any; Enter and Space on one that is no native button. */
  const handleKey = (e: KeyboardEvent) => {
    const h = handleAt(eventTarget(e));
    if (!h) return;
    const menuKey = (e.key === 'F10' && e.shiftKey) || e.key === 'ContextMenu';
    const activate = (e.key === 'Enter' || e.key === ' ') && !h.el.matches('button, a[href], input, select, textarea');
    if (!menuKey && !activate) return;
    e.preventDefault();
    places(h.el, h.ref, false);
  };

  const endPress = () => {
    if (press?.timer !== undefined) DomHost.clearTimeout(press.timer);
    press = undefined;
  };
  /** A drag attempt on a locked layout (past the slop, or the long press): said once, the press over. */
  const refuseLocked = () => {
    // the click its release brings is the attempt's, not the button's or the tab's (swallowed as a drag's is)
    if (press) cancelled = press.pointer;
    endPress();
    say(t.layoutLocked);
  };

  /**
   * The press becomes a drag. Before the chunk arrived it waits for it (the pointer's last place kept, a release
   * remembered); the drag then starts where the pointer is, as if it had been there.
   */
  const begin = (p: Press, x: number, y: number) => {
    endPress();
    const s = ensure();
    if (s) return s.begin(p.source, p.pointer, p, { x, y });
    const w: Waiting = { press: p, x, y };
    waiting = w;
    dockLoader.load().then(
      () => {
        if (waiting !== w) return;
        waiting = undefined;
        const started = ensure();
        if (!started) return;
        started.begin(p.source, p.pointer, p, { x: w.x, y: w.y });
        if (w.released) started.drop(w.released.x, w.released.y);
      },
      () => {
        if (waiting === w) waiting = undefined;
      },
    );
  };

  /** Ends a drag or a press with nothing moved. */
  const cancel = (said = false) => {
    endPress();
    const w = waiting;
    if (w) {
      waiting = undefined;
      cancelled = w.press.pointer;
      if (said) say(t.moveCancelled);
    }
    session?.cancel(said);
  };

  // Move to (docking L5): its places are read by the session, its move said and focused as a drop's. Before the chunk
  // arrived it has none, and starts the load (a command waits for it: `pending`).
  onCleanup(
    registerMoveTo(shell, {
      read: (ref, by) => {
        if (dragging()) return undefined;
        const s = ensure();
        if (!s) {
          warm();
          return undefined;
        }
        return s.read(ref, by);
      },
      pending: () => (ensure() ? undefined : dockLoader.load().then(() => void ensure(), noop)),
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
      // a press another handler took already (a menu button's) is not a drag's
      if (e.defaultPrevented) return;
      if (dragging()) {
        // Another button or finger mid-drag cancels it.
        if (e.pointerId !== dragPointer() || e.button !== 0) cancel(true);
        return;
      }
      cancelled = undefined;
      // Another finger while one is pressed: not this press's.
      if (press && e.pointerId !== press.pointer) return;
      endPress();
      const host = shellRoot();
      const target = eventTarget(e);
      if (!host || !(target instanceof Element) || !host.contains(target)) return;
      const source = dockSource(shell, host, target);
      // The drag's chunk loads from the first press on a source (any button: a right-click's menu has Move to), and
      // from one on a header's button (the ⋯ menu), so it is here by the slop, or the menu.
      if (source || target.closest(Pressable)) warm();
      if (e.button !== 0) return;
      // A fixed view (not chosen, docking L1) starts no drag: its press stays a click.
      if (!source || !movable(source, true)) return;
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
  // A keyboard person reaches Move to from a tab's or a button's focus (Shift+F10): the chunk loads as it takes it.
  on<FocusEvent>(
    doc,
    'focusin',
    (e) => {
      const host = shellRoot();
      const target = eventTarget(e);
      if (!dockLoader.module && host && target instanceof Element && host.contains(target) && target.closest(Pressable))
        warm();
    },
    { capture: true },
  );
  const view = win ?? doc;
  on<PointerEvent>(
    view,
    'pointermove',
    (e) => {
      const p = press;
      if (p && !dragging() && e.pointerId === p.pointer) {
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
      if (!dragging() || e.pointerId !== dragPointer()) return;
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
      // Waiting for the chunk: the last place is kept, the drag starts there.
      if (waiting) {
        waiting.x = e.clientX;
        waiting.y = e.clientY;
      } else session?.move(e.clientX, e.clientY);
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
      if (!wasCancelled && (!dragging() || e.pointerId !== dragPointer())) return;
      swallowClick = true;
      DomHost.setTimeout(() => {
        swallowClick = false;
      }, 0);
      if (waiting) waiting.released = { x: e.clientX, y: e.clientY };
      else session?.drop(e.clientX, e.clientY);
    },
    { capture: true },
  );
  on<PointerEvent>(
    view,
    'pointercancel',
    (e) => {
      if ((press && e.pointerId === press.pointer) || (dragging() && e.pointerId === dragPointer())) cancel(dragging());
    },
    { capture: true },
  );
  on<MouseEvent>(
    view,
    'click',
    (e) => {
      if (!swallowClick) {
        // a press on a view's handle with no drag: its places (shell §2.1, A view's handle)
        const h = handleAt(eventTarget(e));
        if (h) {
          e.preventDefault();
          places(h.el, h.ref, e.detail > 0);
        }
        return;
      }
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
      if (!dragging()) {
        if (e.key !== 'Escape') handleKey(e);
        return;
      }
      if (e.key !== 'Escape') return;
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
      if (!dragging() && cancelled === undefined && !press?.touch) return;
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
      if (dragging() && e.cancelable) e.preventDefault();
    },
    { capture: true, passive: false },
  );
  if (win) on(win, 'blur', () => cancel(dragging()));
  on<MouseEvent>(doc.documentElement, 'mouseleave', (e) => {
    if (dragging() && !e.relatedTarget) cancel(true);
  });
  onCleanup(() => {
    cancel();
    disposed = true;
  });

  // a chunk already here (a second shell, a host that loaded it) has its overlay made with the view
  const early = ensure();
  return early ? (
    <>
      {early.root}
      {place}
    </>
  ) : (
    place
  );
}

const noop = () => {};
