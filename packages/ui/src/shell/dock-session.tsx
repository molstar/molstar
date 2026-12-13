/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { classes } from './_generated/dock.module.css.js';
import { Icon } from '../components/icon/icon.js';
import { flush, frameState, onCleanup, watch } from '../dom/index.js';
import { type DockSource, viewsOf } from './dock-source.js';
import { dockPlaces } from './dock-read.js';
import { DockFolds } from './dock-folds.js';
import { DockOverlay, DockWindowMove } from './dock-overlay.js';
import type { DockBoxes, DockDragged, DockZone } from './dock-targets.js';
import { DefaultWindowSize, type DockTarget, findGroup, findView, type Rect, type ViewRef } from './layout.js';
import type { MoveToRead } from './move-to.js';
import type { ShellModel } from './shell-model.js';
import { shownViews } from './view-helpers.js';

// The drag itself (shell §3.10, docking L4): the targets, the boxes read at the start, the overlay and its CSS, the
// hover folds, the drop. A chunk of its own, loaded by `dock-load.ts` from the first press on a drag source (or Move to's
// first read); the shell view (`dock-drag.tsx`) keeps the press, the slop and the listeners, and calls this once a press
// passed its slop. The frame lane runs a frame's work.

/** What the session asks of the view that listens. */
export interface DockHooks {
  /** The polite status. */
  say(text: string): void;
  /** The shell's root element (the frame is read from it). */
  shellRoot(): HTMLElement | undefined;
  /** The moved view has the focus in its group. */
  focusView(ref: ViewRef): void;
  /** A drag ended by a change under it (not by the person): its release's click is the drag's too. */
  cancelled(pointer: number): void;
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
  /** The views in a place of the layout at the start (a handle's view may be in none: over the content, off). */
  readonly placed: readonly ViewRef[];
}

/** The drag's session: made once per shell, in the shell view's scope. */
export interface DockSession {
  /** The overlay: the view puts it in the shell. */
  readonly root: HTMLElement;
  /** A drag is on. */
  readonly dragging: boolean;
  /** The pointer of the drag on. */
  readonly pointer: number | undefined;
  /** A press became a drag: the boxes read once, the targets made, the overlay shown. `press`: where the press began. */
  begin(source: DockSource, pointer: number, press: { x: number; y: number }, at: { x: number; y: number }): void;
  /** The pointer moved (client px): the frame lane does the work. */
  move(x: number, y: number): void;
  /** The drop (docking L4): the target's `move`, the person's (one undo step); a refused one moves nothing. */
  drop(x: number, y: number): void;
  /** Ends a drag with nothing moved. */
  cancel(said?: boolean): void;
  /** Move to's places for a view (docking L5): the targets read now, their preview on this overlay. */
  read(ref: ViewRef, by?: 'person' | 'app'): MoveToRead | undefined;
}

/** The session: call it where the view's scope is current (`runInScope`). */
export function createDockSession(shell: ShellModel, hooks: DockHooks): DockSession {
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
  const overlay = new DockOverlay({ root, marks, preview, pill, ghost });
  const windowMove = new DockWindowMove();
  const { say } = hooks;

  let drag: Drag | undefined;
  /** The pointer's last place (client px), read by the frame. */
  const at = { x: 0, y: 0 };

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
    const shellRoot = hooks.shellRoot();
    const main = shellRoot?.querySelector('[data-msui-shell-main]');
    const ink = main?.querySelector('[data-msui-stage] [data-msui-theme]');
    const theme = ink?.closest('[data-msui-shell]') === shellRoot ? ink?.getAttribute('data-msui-theme') : undefined;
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
    const host = hooks.shellRoot();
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
    const views = viewsOf(shell, d.source.dragged);
    const l = shell.layout.value;
    if (!views.length || views.some((v) => !shell.view(v) || (d.placed.includes(v) && !findView(l, v)))) {
      return cancel(true);
    }
    if (l !== readLayout) rebuild();
  };
  watch([shell.layout, shell.views], sync);

  const begin: DockSession['begin'] = (source, pointer, press, start) => {
    const host = hooks.shellRoot();
    if (!host) return;
    const { dragged } = source;
    const { boxes, zones } = build(host, dragged);
    const lead = dragged.kind === 'view' ? dragged.ref : findGroup(shell.layout.value, dragged.id)?.group.active;
    const def = lead ? shell.view(lead) : undefined;
    const rect = source.window ? findGroup(shell.layout.value, source.window)?.window?.rect : undefined;
    const winEl = source.window
      ? [...host.querySelectorAll<HTMLElement>('[data-window]')].find(
          (e) => e.getAttribute('data-window') === source.window,
        )
      : undefined;
    const window: WindowDrag | undefined =
      source.window && rect && winEl ? { id: source.window, start: rect } : undefined;
    if (window && rect && winEl)
      windowMove.begin(
        winEl,
        rect,
        press.x - (boxes.main.x + rect.x),
        press.y - (boxes.main.y + rect.y),
        boxes.main,
        shell.area.value,
      );
    const l = shell.layout.value;
    const placed = viewsOf(shell, dragged).filter((v) => findView(l, v));
    const d: Drag = { source, pointer, zones, main: boxes.main, title: titleOf(dragged), window, placed };
    drag = d;
    readLayout = shell.layout.value;
    ghost.replaceChildren(...(def ? [(<Icon name={def.icon} />) as Node] : []), (<span>{d.title}</span>) as Node);
    show(d, boxes);
    // The first frame in the frame lane, as every one after it.
    at.x = start.x;
    at.y = start.y;
    tick.offer(++ticks);
  };

  /** Ends a drag with nothing moved. */
  function cancel(said = false) {
    const d = drag;
    if (!d) return;
    drag = undefined;
    hooks.cancelled(d.pointer);
    overlay.end();
    folds.end();
    folds.commit();
    // A window moved by the drag: back where it was (its transform gone; the layout was never written).
    windowMove.end();
    if (said) say(t.moveCancelled);
  }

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
      if (z.target.kind === 'place') return dropPlace(d, z.target.placement, z.label);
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
    if (lead) hooks.focusView(lead);
  };

  /**
   * Over the content or in its place (shell §3.10): one `place` of the person's (one undo step); refused, its reason
   * said and nothing moved.
   */
  const dropPlace = (d: Drag, placement: 'over' | 'replace' | 'home', where: string) => {
    const { dragged } = d.source;
    if (dragged.kind !== 'view') return;
    const r = shell.place(dragged.ref, placement, undefined, { by: 'person' });
    if (!r.ok) return say(r.reason);
    say(t.moved(d.title, where));
    hooks.focusView(dragged.ref);
  };

  /** A window's drop (docking L4): on a guide it docks there; elsewhere it stays where it was moved. One step. */
  const dropWindow = (d: Drag, w: WindowDrag, z: DockZone | undefined) => {
    const moved = windowMove.moved;
    const { x, y } = windowMove.rect;
    windowMove.end();
    if (z && !z.refused && z.target.kind !== 'place') {
      const lead = findGroup(shell.layout.value, w.id)?.group.active;
      const refused = shell.moveGroup(w.id, z.target, { by: 'person' });
      if (!refused) {
        say(t.moved(d.title, z.label));
        if (lead) hooks.focusView(lead);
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

  // Move to (docking L5): its places are read here, its active row shown with this overlay.
  let previewing: object | undefined;
  const read: DockSession['read'] = (ref, by) => {
    const host = hooks.shellRoot();
    if (!host || drag) return undefined;
    const { boxes, zones } = dockPlaces(shell, host, { kind: 'view', ref }, { by, unboxed: true });
    const places: MoveToRead = {
      zones,
      preview: (zone: DockZone) => {
        if (previewing !== places) {
          previewing = places;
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
          if (previewing !== places) return;
          previewing = undefined;
          overlay.end();
        };
      },
    };
    return places;
  };

  onCleanup(() => cancel());

  return {
    root,
    get dragging() {
      return drag !== undefined;
    },
    get pointer() {
      return drag?.pointer;
    },
    begin,
    move(x, y) {
      at.x = x;
      at.y = y;
      tick.offer(++ticks);
    },
    drop,
    cancel,
    read,
  };
}
