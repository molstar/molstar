/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { listen, type ReadonlyState, State } from '@molstar/core/reactive';
import { type ContextMenuItem, openContextMenu } from '../../../../components/context-menu/context-menu.js';
import {
  containsMain,
  DefaultGroupSize,
  DefaultSplitSize,
  DefaultWindowSize,
  findGroup,
  findView,
  inRegion,
  type LayoutNode,
  nodeOf,
  type Rect,
  RightGroup,
  railGroup,
  rightColumn,
  type ShellLayout,
  setHidden,
} from '../../../../shell/layout.js';
import type { ShellModel } from '../../../../shell/shell-model.js';
import { applyHairlines } from './hairline.js';
import {
  dockZones,
  GuideGapPx,
  GuidePx,
  type GroupBox,
  hitZone,
  type MockTarget,
  type Pictogram,
  type StripBox,
  type Zone,
  type ZoneInput,
} from './zones.js';

// A mock of the docking draft (L3 the targets, L4 the drag, L5 Move to, undo and the lock): crude on purpose. It
// drives the real `ShellModel` where its targets exist (`group`, `edge`, `float`, the region's `split`); the edge
// containers are approximated by `edge` moves. It reads the shell's DOM from
// outside (tabs, the rail's buttons, group headers): the built drag lives in the shell and replaces all of it.

/** The draft's `DragSlopPx`: a press moves this far before a drag starts, so a click stays a click. */
export const DragSlopPx = 4;
/** A long press on touch starts the drag (the draft: `dom/long-press`'s default). */
export const LongPressMs = 500;
/** A touch moving this far before the long press is a scroll, not a drag. */
const TouchSlopPx = 10;

export interface DockingOptions {
  readonly shell: ShellModel;
  /** The box holding the `ShellView` (outside its size container: the overlay is fixed-positioned in it). */
  readonly root: HTMLElement;
  /** The layout fixed (the draft's `ShellOptions.locked`): no drag, no layout rows. */
  readonly locked?: ReadonlyState<boolean>;
  /** The draft's `ShellViewDef.moves.region !== false` (the mock keeps it beside the view: the shell has no field). */
  mayEnterRegion?(ref: string): boolean;
  /**
   * The app's named layouts (the draft's `ShellOptions.layouts`), the first the default: what Reset layout and Reset
   * location return to. Without them, the shell's own default.
   */
  readonly layouts?: readonly MockLayout[];
  /**
   * The draft's `ShellOptions.moves: 'chosen'` (the default): a view moves only when it opts in (`ShellViewDef.moves`);
   * the rest stay where the app puts them. Without it, every view moves (the stories that play the drag).
   */
  mayMove?(ref: string): boolean;
  /** The draft's `ShellViewDef.moves.join === false`: the view never shares a group (kept beside the view, as above). */
  standsAlone?(ref: string): boolean;
  /** Where an element is (client px); `getBoundingClientRect` by default (the twin gives a fixed geometry). */
  measure?(el: Element): Rect;
  /** The story's status line: what a drop did. */
  onStatus?(text: string): void;
}

type Dragged = ZoneInput['dragged'];

/** A named layout (the draft's `ShellOptions.layouts` entry): an id, its words, its value. */
export interface MockLayout {
  readonly id: string;
  readonly label: string;
  readonly layout: ShellLayout;
}

interface Pending {
  readonly dragged: Dragged;
  readonly source: HTMLElement;
  readonly x: number;
  readonly y: number;
  readonly touch: boolean;
  timer?: ReturnType<typeof setTimeout>;
}

/** A window dragged by its header (draft L4): it moves with the pointer; it docks only on a guide. */
interface WindowDrag {
  readonly id: string;
  /** Its rect when the drag began (the main area's px): Escape puts it back. */
  readonly start: Rect;
  /** The pointer's offset in it at the press (client px). */
  readonly dx: number;
  readonly dy: number;
  /** Moved once: the undo step taken. */
  moved: boolean;
}

interface Active {
  readonly dragged: Dragged;
  /** A window's header drag: moves the window, docks only on a guide. */
  readonly window?: WindowDrag;
  /** The group (or `#content`) under the pointer whose compass shows, while no guide is hit (a window's drag). */
  owner?: string;
  readonly source?: HTMLElement;
  readonly zones: Zone[];
  readonly main: Rect;
  readonly shellBox: Rect;
  readonly title: string;
  readonly icon?: string;
  /** The zone the pointer (or Move to's active row) is on; -1 none (outside the shell: no drop). */
  current: number;
  /** Move to's preview (a menu row), not a pointer's drag. */
  readonly keyboard: boolean;
  float?: Zone;
  /** Where a drop can go at all (every group and the content): outlined from the drag's start. */
  readonly outlines: readonly Rect[];
}

/** Undo's depth (the draft's `layoutUndoDepth`). */
const UndoDepth = 20;

export class DockingMock {
  readonly #o: DockingOptions;
  readonly #doc: Document;
  readonly #overlay: HTMLElement;
  readonly #live: HTMLElement;
  readonly #marks: HTMLElement;
  readonly #preview: HTMLElement;
  readonly #ghost: HTMLElement;
  readonly #pill: HTMLElement;
  readonly #undo: ShellLayout[] = [];
  readonly #cleanups: (() => void)[] = [];
  #pending: Pending | undefined;
  #drag: Active | undefined;
  #closeMenu: (() => void) | undefined;
  /** How many drops Undo can put back. */
  readonly undoCount = new State(0);
  /** Whether a drag (or Move to's preview) is on. */
  readonly dragging = new State(false);

  constructor(options: DockingOptions) {
    this.#o = options;
    const root = options.root;
    this.#doc = root.ownerDocument;
    root.setAttribute('data-docking-mock', '');
    this.#overlay = this.#el('div', 'data-dock-overlay');
    this.#overlay.hidden = true;
    this.#marks = this.#el('div', 'data-dock-marks');
    this.#preview = this.#el('div', 'data-dock-preview');
    this.#ghost = this.#el('div', 'data-dock-ghost');
    this.#pill = this.#el('div', 'data-dock-label');
    this.#overlay.append(this.#marks, this.#preview, this.#pill, this.#ghost);
    this.#live = this.#el('div', 'data-dock-live');
    this.#live.setAttribute('aria-live', 'polite');
    this.#live.setAttribute('role', 'status');
    root.append(this.#overlay, this.#live);
    this.#listen(root, 'pointerdown', (e) => this.#down(e as PointerEvent), true);
    this.#listen(root, 'contextmenu', (e) => this.#contextMenu(e as MouseEvent), true);
    this.#listen(root, 'keydown', (e) => this.#rootKey(e as KeyboardEvent), true);
    this.#listen(root, 'click', (e) => this.#closeClick(e as MouseEvent), true);
    // The hairline on each docked part's side toward the main area (draft Defaults), after each render.
    let queued = false;
    const hairline = () => {
      if (queued) return;
      queued = true;
      queueMicrotask(() => {
        queued = false;
        applyHairlines(root, options.shell.layout.value);
      });
    };
    const stopLayout = listen(options.shell.layout, hairline);
    const observer = new MutationObserver((records) => {
      if (records.some((r) => !this.#overlay.contains(r.target))) hairline();
    });
    observer.observe(root, { childList: true, subtree: true });
    this.#cleanups.push(stopLayout, () => observer.disconnect());
    hairline();
  }

  get #locked(): boolean {
    return !!this.#o.locked?.value;
  }

  dispose(): void {
    this.#cancel();
    this.#closeMenu?.();
    for (const c of this.#cleanups.splice(0)) c();
    this.#overlay.remove();
    this.#live.remove();
  }

  /** The last drop put back (the draft's `undoLayout`). */
  undo(): boolean {
    const s = this.#undo.pop();
    this.undoCount.set(this.#undo.length);
    if (!s) return false;
    this.#o.shell.restore(s);
    this.#say('Layout put back');
    return true;
  }

  // -------------------------------------------------------------------------------------------------------------------
  // Resets and named layouts (shell D11): each one undo step, as a drop is

  /** The app's default layout: its first named one, else none (the shell's own). */
  get #defaultLayout(): ShellLayout | undefined {
    return this.#o.layouts?.[0]?.layout;
  }

  /** Every view at its place in the default layout; undoable (Undo puts the layout as it was back). */
  resetLayout(): void {
    const shell = this.#o.shell;
    this.#remember();
    const d = this.#defaultLayout;
    if (d) shell.restore(d);
    else shell.resetLayout();
    this.#say('Layout reset: Undo puts it back');
  }

  /** A named layout taken (the draft's `applyLayout(id)`); undoable. */
  applyLayout(id: string): void {
    const l = this.#o.layouts?.find((x) => x.id === id);
    if (!l) return;
    this.#remember();
    this.#o.shell.restore(l.layout);
    this.#say(`Layout: ${l.label}`);
  }

  /** Whether a view is at its place in the default layout (its group's id and its index there), and shown. */
  atHome(ref: string): boolean {
    const d = this.#defaultLayout;
    const l = this.#o.shell.layout.value;
    const now = findView(l, ref);
    if (!d || !now || l.hidden.includes(ref)) return false;
    const home = findView(d, ref);
    return !!home && home.group.id === now.group.id && !now.window === !home.window;
  }

  /**
   * One view back to its place in the default layout, the rest kept (the draft's `resetLocation(ref)`): into its home
   * group when that group is still there, else to its def's home (the shell's `dock`); shown; undoable.
   */
  resetLocation(ref: string): void {
    const shell = this.#o.shell;
    const title = shell.view(ref)?.title ?? ref;
    if (this.atHome(ref)) return;
    this.#remember();
    const home = this.#defaultLayout ? findView(this.#defaultLayout, ref) : undefined;
    const l = shell.layout.value;
    if (home && findGroup(l, home.group.id)) {
      // Unfolded first: a view moved into a folded group after a `restore` shows its header without its body (a bug
      // on master, gate 0b's bugs; the slice fixes it).
      if (findGroup(l, home.group.id)!.group.fold) shell.collapse(home.group.id, false);
      const index = Math.min(home.group.views.indexOf(ref), findGroup(l, home.group.id)!.group.views.length);
      shell.move(ref, { kind: 'tab', group: home.group.id, index });
    } else shell.dock(ref);
    if (shell.layout.value.hidden.includes(ref)) shell.show(ref);
    this.#keepMain(ref);
    this.#say(`${title} back at its place`);
  }

  // -------------------------------------------------------------------------------------------------------------------
  // One close rule (draft L2): where a view is, is its home; ✕ hides it there, Put back returns it there

  /**
   * ✕ on a view's header, wherever the view is (a group, an edge, the region, a window): hidden in its place, kept
   * (the shell's own ✕ closes a group into the rail's, a pane out of the layout, a window back home). The rail's
   * group keeps the shell's rule: its ✕ folds it to the rail, whose buttons open it again.
   */
  #closeClick(e: MouseEvent): void {
    const button = (e.target as Element).closest?.('button');
    const frame = button?.closest('[data-msui-view]');
    if (!button || !frame || button.closest('header')?.parentElement !== frame) return;
    const ref = frame.getAttribute('data-msui-view')!;
    const shell = this.#o.shell;
    const title = shell.view(ref)?.title;
    if (!title || button.getAttribute('aria-label') !== shell.labels.close(title)) return;
    const place = findView(shell.layout.value, ref);
    if (!place || (!place.window && place.group.id === railGroup(shell.layout.value)?.id)) return;
    e.preventDefault();
    e.stopPropagation();
    this.hide(ref);
  }

  /** Hides a view where it is: its place kept, a group or a window holding only hidden views kept with it. */
  hide(ref: string): void {
    const shell = this.#o.shell;
    if (!findView(shell.layout.value, ref) || shell.layout.value.hidden.includes(ref)) return;
    this.#remember();
    // The shell has no public write of a hide in place for every place: its layout value, hidden, restored.
    shell.restore(setHidden(shell.layout.value, ref, true));
    this.#say(`Closed ${shell.view(ref)?.title ?? ref}: Put back returns it here`);
  }

  /** Puts a hidden view back where it was hidden (the shell's `show`: a placed view shown in its place). */
  putBack(ref: string): void {
    const shell = this.#o.shell;
    if (!shell.layout.value.hidden.includes(ref)) return;
    this.#remember();
    shell.show(ref);
    this.#say(`Put back ${shell.view(ref)?.title ?? ref}`);
    this.#focusView(ref);
  }

  // -------------------------------------------------------------------------------------------------------------------
  // What a press is on

  /** The view a tab or a rail button shows, or the group a header's empty part drags; else nothing. */
  #source(target: Element): { dragged: Dragged; el: HTMLElement } | undefined {
    const root = this.#o.root;
    const l = this.#o.shell.layout.value;
    const rail = target.closest<HTMLElement>('[data-rail-button]');
    if (rail && root.contains(rail)) {
      const g = railGroup(l);
      const ref = g?.views.find((v) => this.#o.shell.view(v)?.title === rail.getAttribute('aria-label'));
      return ref ? { dragged: { kind: 'view', ref }, el: rail } : undefined;
    }
    const tab = target.closest<HTMLElement>('[role="tab"]');
    if (tab && root.contains(tab)) {
      const id = this.#groupIdOf(tab);
      const list = tab.closest('[role="tablist"]');
      if (!id || !list) return undefined;
      const index = [...list.querySelectorAll('[role="tab"]')].indexOf(tab);
      const ref = this.#shown(id)[index];
      return ref ? { dragged: { kind: 'view', ref }, el: tab } : undefined;
    }
    // A header's empty part (not a button, a field): the group when it shows tabs, else its view. A window's header
    // drags its window's group (draft L4: it moves the window, and docks it on a target).
    const header = target.closest<HTMLElement>('header');
    if (!header || !root.contains(header)) return undefined;
    if (target.closest('button, input, select, textarea, a')) return undefined;
    const id = this.#groupIdOf(header);
    if (!id) return undefined;
    if (header.closest('[data-window]')) return { dragged: { kind: 'group', id }, el: header };
    if (header.querySelector('[role="tablist"]')) return { dragged: { kind: 'group', id }, el: header };
    const ref = header.closest('[data-msui-view]')?.getAttribute('data-msui-view');
    return ref ? { dragged: { kind: 'view', ref }, el: header } : undefined;
  }

  #groupIdOf(el: Element): string | undefined {
    const w = el.closest('[data-window]');
    if (w) return w.getAttribute('data-window') ?? undefined;
    return el.closest('[data-group]')?.getAttribute('data-group') ?? undefined;
  }

  #shown(groupId: string): string[] {
    const g = findGroup(this.#o.shell.layout.value, groupId)?.group;
    return g ? g.views.filter((v) => this.#o.shell.shows(v)) : [];
  }

  // -------------------------------------------------------------------------------------------------------------------
  // The drag (draft L4)

  #down(e: PointerEvent): void {
    if (this.#drag) {
      // Another button pressed mid-drag cancels it.
      if (!this.#drag.keyboard) this.#cancel(true);
      return;
    }
    if (e.button !== 0 || this.#locked) return;
    const s = this.#source(e.target as Element);
    // A fixed view (draft L1: not chosen) starts no drag: its press stays a click.
    if (!s || !this.#movable(s.dragged)) return;
    // A window's header: the mock's drag, not the shell's move (it moves the window at the drop, or docks it).
    const win0 = s.el.closest('[data-window]');
    if (win0 && s.dragged.kind === 'group') {
      e.stopPropagation();
      this.#o.shell.raise(s.dragged.id);
    }
    const touch = e.pointerType === 'touch' || e.pointerType === 'pen';
    const p: Pending = { dragged: s.dragged, source: s.el, x: e.clientX, y: e.clientY, touch };
    this.#pending = p;
    if (touch) p.timer = setTimeout(() => this.#pending === p && this.#begin(p, p.x, p.y), LongPressMs);
    const win = this.#doc.defaultView!;
    const move = (ev: Event) => this.#move(ev as PointerEvent);
    const up = (ev: Event) => this.#up(ev as PointerEvent);
    const cancel = () => this.#cancel(true);
    const key = (ev: Event) => {
      if ((ev as KeyboardEvent).key !== 'Escape' || !this.#drag || this.#drag.keyboard) return;
      ev.preventDefault();
      ev.stopPropagation();
      this.#cancel(true);
    };
    const leave = (ev: Event) => {
      if (!(ev as MouseEvent).relatedTarget) this.#cancel(true);
    };
    win.addEventListener('pointermove', move, true);
    win.addEventListener('pointerup', up, true);
    win.addEventListener('pointercancel', cancel, true);
    win.addEventListener('keydown', key, true);
    win.addEventListener('blur', cancel);
    this.#doc.documentElement.addEventListener('mouseleave', leave);
    this.#endPointer = () => {
      win.removeEventListener('pointermove', move, true);
      win.removeEventListener('pointerup', up, true);
      win.removeEventListener('pointercancel', cancel, true);
      win.removeEventListener('keydown', key, true);
      win.removeEventListener('blur', cancel);
      this.#doc.documentElement.removeEventListener('mouseleave', leave);
    };
  }

  #endPointer: (() => void) | undefined;

  #move(e: PointerEvent): void {
    const p = this.#pending;
    if (p && !this.#drag) {
      const d = Math.hypot(e.clientX - p.x, e.clientY - p.y);
      if (p.touch) {
        // Moved before the long press: a scroll.
        if (d > TouchSlopPx) this.#cancel();
        return;
      }
      if (d < DragSlopPx) return;
      this.#begin(p, e.clientX, e.clientY);
    }
    if (!this.#drag || this.#drag.keyboard) return;
    e.preventDefault();
    this.#point(e.clientX, e.clientY);
  }

  #up(e: PointerEvent): void {
    const d = this.#drag;
    if (!d || d.keyboard) {
      this.#cancel();
      return;
    }
    this.#point(e.clientX, e.clientY);
    // The click the browser sends for this press is the drag's, not the tab's.
    this.#swallowClick();
    this.#drop();
  }

  #swallowClick(): void {
    const root = this.#o.root;
    const swallow = (ev: Event) => {
      ev.preventDefault();
      ev.stopPropagation();
    };
    root.addEventListener('click', swallow, true);
    setTimeout(() => root.removeEventListener('click', swallow, true), 0);
  }

  #begin(p: Pending, x: number, y: number): void {
    this.#pending = undefined;
    if (p.timer) clearTimeout(p.timer);
    this.#start(p.dragged, p.source, false, p);
    this.#point(x, y);
  }

  /** Reads every box once and computes the zones; the overlay on. */
  #start(dragged: Dragged, source: HTMLElement | undefined, keyboard: boolean, press?: Pending): void {
    const input = this.#input(dragged);
    const shell = this.#o.shell;
    const ref = dragged.kind === 'view' ? dragged.ref : findGroup(shell.layout.value, dragged.id)?.group.active;
    const def = ref ? shell.view(ref) : undefined;
    const title = dragged.kind === 'view' ? (def?.title ?? ref ?? '') : `${def?.title ?? ''} and its group`;
    const draggedGroup = dragged.kind === 'group' ? dragged.id : undefined;
    const outlines = input.groups
      .filter((g) => g.id !== draggedGroup && g.box.width > 0 && g.box.height > 0)
      .map((g) => g.box);
    if (input.content) outlines.push(input.content);
    // The rail too (draft L3): its buttons take a view, so it is outlined as a place a drop can go.
    const rail = input.groups.find((g) => g.strip?.dir === 'column' && g.id !== draggedGroup)?.strip;
    if (rail) outlines.push(rail.box);
    this.#drag = {
      dragged,
      source,
      outlines,
      zones: dockZones(input),
      main: this.#mainBox(),
      shellBox: input.shell,
      title,
      icon: typeof def?.icon === 'string' ? def.icon : undefined,
      current: -1,
      keyboard,
      window: press ? this.#windowDrag(dragged, press) : undefined,
    };
    // A window moves itself (no ghost, not dimmed); anything else leaves its source dimmed where it was.
    if (!this.#drag.window) source?.setAttribute('data-dock-source', '');
    this.#o.root.setAttribute('data-dock-dragging', '');
    this.dragging.set(true);
    this.#overlay.hidden = false;
  }

  #mainBox(): Rect {
    const main = this.#o.root.querySelector('[data-msui-shell-main]');
    return main ? this.#measure(main) : { x: 0, y: 0, width: 0, height: 0 };
  }

  #measure(el: Element): Rect {
    if (this.#o.measure) return this.#o.measure(el);
    const r = el.getBoundingClientRect();
    return { x: r.left, y: r.top, width: r.width, height: r.height };
  }

  #input(dragged: Dragged): ZoneInput {
    const root = this.#o.root;
    const shell = this.#o.shell;
    const l = shell.layout.value;
    const groups: GroupBox[] = [];
    const title = (ref: string | undefined) => (ref ? (shell.view(ref)?.title ?? ref) : '');
    const strip = (list: Element | null, refs: readonly string[]): StripBox | undefined => {
      if (!list) return undefined;
      const tabs = [...list.querySelectorAll('[role="tab"]')].map((t) => this.#measure(t));
      return { dir: 'row', box: this.#measure(list), tabs, refs, titles: refs.map(title) };
    };
    const rail = railGroup(l);
    const lone = this.#o.standsAlone ?? (() => false);
    const loneIn = (views: readonly string[]) => {
      const v = views.find((r) => lone(r));
      return v ? title(v) : undefined;
    };
    for (const el of root.querySelectorAll<HTMLElement>('[data-group]')) {
      const id = el.getAttribute('data-group')!;
      const g = findGroup(l, id)?.group;
      if (!g) continue;
      const views = this.#shown(id);
      const box = this.#measure(el);
      groups.push({
        id,
        box,
        title: title(g.active),
        views,
        strip: strip(el.querySelector('[role="tablist"]'), views),
        alone: loneIn(views),
      });
    }
    // The rail: the rail group's strip (its buttons, a column), even while the group is folded.
    const nav = root.querySelector('nav');
    if (rail && nav) {
      // The buttons on screen (one under More measures nothing), each a view of the rail's group.
      const buttons = [...nav.querySelectorAll<HTMLElement>('[data-rail-button]')]
        .map((b) => ({ b, r: this.#measure(b) }))
        .filter(({ r }) => r.width > 0 && r.height > 0);
      // The views' buttons only: the tools' and the foot's take no view (the rail's slot goes under the views').
      const views = buttons
        .map(({ b, r }) => ({ r, ref: rail.views.find((v) => shell.view(v)?.title === b.getAttribute('aria-label')) }))
        .filter((x): x is { r: Rect; ref: string } => x.ref !== undefined);
      const refs = views.map((x) => x.ref);
      const st: StripBox = {
        dir: 'column',
        box: this.#measure(nav),
        tabs: views.map((x) => x.r),
        refs,
        titles: refs.map(title),
      };
      const at = groups.findIndex((g) => g.id === rail.id);
      const name = title(rail.active);
      if (at >= 0) groups[at] = { ...groups[at], strip: st };
      else
        groups.push({
          id: rail.id,
          box: { x: 0, y: 0, width: 0, height: 0 },
          title: name,
          views: this.#shown(rail.id),
          strip: st,
          alone: loneIn(this.#shown(rail.id)),
        });
    }
    // Windows over the main area, by stacking order.
    for (const w of [...l.windows].sort((a, b) => a.z - b.z)) {
      const el = root.querySelector(`[data-window="${w.group.id}"]`);
      if (!el || (el as HTMLElement).hidden) continue;
      const views = this.#shown(w.group.id);
      groups.push({
        id: w.group.id,
        box: this.#measure(el),
        title: title(w.group.active),
        views,
        strip: strip(el.querySelector('[role="tablist"]'), views),
        window: true,
        z: w.z,
        alone: loneIn(views),
      });
    }
    const shellEl = root.querySelector('[data-msui-shell]');
    const shellBox = shellEl ? this.#measure(shellEl) : this.#measure(root);
    const contentEl = root.querySelector('[data-mock-content]');
    const content = contentEl ? this.#measure(contentEl) : undefined;
    const may = this.#o.mayEnterRegion ?? (() => true);
    let from: ZoneInput['from'];
    let mayRegion = true;
    if (dragged.kind === 'view') {
      const place = findView(l, dragged.ref);
      if (place) {
        const views = this.#shown(place.group.id);
        from = { group: place.group.id, index: views.indexOf(dragged.ref), count: views.length };
      }
      mayRegion = may(dragged.ref);
    } else {
      mayRegion = this.#shown(dragged.id).every((v) => may(v));
    }
    const draggedViews = dragged.kind === 'view' ? [dragged.ref] : this.#shown(dragged.id);
    const bottom = bottomGroup(l);
    const bottomViews = bottom ? this.#shown(bottom.id) : [];
    const edgeLabels = {
      left: leftColumn(l) ? 'New group at the left' : 'New column at the left',
      right: rightColumn(l) ? 'New group at the right' : 'New column at the right',
      bottom: bottomGroup(l) ? 'Join the bottom group' : 'New group at the bottom',
    };
    return {
      dragged,
      from,
      groups,
      shell: shellBox,
      content,
      mayRegion,
      standsAlone: loneIn(draggedViews),
      bottomJoins: !!bottom,
      bottomAlone: loneIn(bottomViews),
      edges: this.#edgePreviews(l, shellBox),
      edgeLabels,
    };
  }

  /** What a drop on the shell's edge bands makes: a new column, a group at the end of one, a group under the main area. */
  #edgePreviews(l: ShellLayout, s: Rect): ZoneInput['edges'] {
    const root = this.#o.root;
    const nodeBox = (n: LayoutNode | undefined) => {
      const el = n && root.querySelector(`[data-node="${n.id}"]`);
      return el ? this.#measure(el) : undefined;
    };
    const lowerHalf = (b: Rect): Rect => ({ x: b.x, y: b.y + b.height / 2, width: b.width, height: b.height / 2 });
    const left = leftColumn(l);
    const leftBox = nodeBox(left);
    const rightBox = nodeBox(rightColumn(l));
    const main = this.#mainBox();
    return {
      left: leftBox ? lowerHalf(leftBox) : { x: s.x, y: s.y, width: DefaultGroupSize, height: s.height },
      right: rightBox
        ? lowerHalf(rightBox)
        : { x: s.x + s.width - DefaultGroupSize, y: s.y, width: DefaultGroupSize, height: s.height },
      bottom: {
        x: main.x,
        y: main.y + main.height - Math.min(DefaultSplitSize, main.height / 2),
        width: main.width,
        height: Math.min(DefaultSplitSize, main.height / 2),
      },
    };
  }

  /** Whether a view (every shown view of a group) may move: chosen (draft L1); every view without `mayMove`. */
  #movable(dragged: Dragged): boolean {
    const may = this.#o.mayMove;
    if (!may) return true;
    return dragged.kind === 'view' ? may(dragged.ref) : this.#shown(dragged.id).every((v) => may(v));
  }

  /** A window's header drag: its rect now, the press's offset in it. */
  #windowDrag(dragged: Dragged, press: Pending): WindowDrag | undefined {
    if (dragged.kind !== 'group') return undefined;
    const w = findGroup(this.#o.shell.layout.value, dragged.id)?.window;
    if (!w) return undefined;
    const m = this.#mainBox();
    return {
      id: dragged.id,
      start: w.rect,
      dx: press.x - (m.x + w.rect.x),
      dy: press.y - (m.y + w.rect.y),
      moved: false,
    };
  }

  /**
   * A window's drag (draft L4): over a guide, that guide's target (the preview, a drop docks it); anywhere else, the
   * window itself follows the pointer, and a drop leaves it there. Areas are not targets here: a window crosses groups
   * and edges on its way, and docked as soon as it touched one (the authors at gate 0b: "it will try to dock
   * immediately").
   */
  #pointWindow(d: Active, w: WindowDrag, x: number, y: number): void {
    const area = hitZone(d.zones, x, y);
    d.owner = area < 0 ? undefined : d.zones[area].group;
    const i = hitZone(d.zones, x, y, true);
    d.float = undefined;
    if (i >= 0 && !d.zones[i].atPointer) {
      d.current = i;
    } else {
      d.current = -1;
      if (!w.moved) {
        this.#remember();
        w.moved = true;
      }
      const m = d.main;
      this.#o.shell.setWindowRect(w.id, { ...w.start, x: x - w.dx - m.x, y: y - w.dy - m.y });
    }
    this.#paint(x, y);
  }

  /** The zone under the point; nowhere over the shell, or outside it, floats a window at the pointer. */
  #point(x: number, y: number): void {
    const d = this.#drag;
    if (!d) return;
    if (d.window) return this.#pointWindow(d, d.window, x, y);
    let i = hitZone(d.zones, x, y);
    if (i < 0 || d.zones[i].atPointer) {
      // Nowhere, or the content's centre: a window at the pointer.
      d.float = this.#floatZone(x, y, i < 0 ? undefined : d.zones[i]);
      i = d.zones.length;
    } else d.float = undefined;
    d.current = i;
    this.#paint(x, y);
  }

  #floatZone(x: number, y: number, from?: Zone): Zone {
    const d = this.#drag!;
    const l = this.#o.shell.layout.value;
    const ref = d.dragged.kind === 'view' ? d.dragged.ref : undefined;
    // A window dragged by its header keeps its size.
    const win = d.dragged.kind === 'group' ? findGroup(l, d.dragged.id)?.window?.rect : undefined;
    const size = win ?? ((ref && this.#o.shell.view(ref)?.size) || DefaultWindowSize);
    const m = d.main;
    // At the pointer, kept in the main area (the shell clamps it the same at the write).
    const w = Math.min(size.width, m.width);
    const h = Math.min(size.height, m.height);
    const rx = Math.max(m.x, Math.min(m.x + m.width - w, x - 24));
    const ry = Math.max(m.y, Math.min(m.y + m.height - h, y - 12));
    const r = { x: rx, y: ry, width: w, height: h };
    return { target: { kind: 'float', rect: r }, hit: r, preview: r, label: 'Window', rank: 0, group: from?.group };
  }

  get #zone(): Zone | undefined {
    const d = this.#drag;
    if (!d || d.current < 0) return undefined;
    return d.current === d.zones.length ? d.float : d.zones[d.current];
  }

  #drop(): void {
    const d = this.#drag;
    const z = this.#zone;
    this.#cancel();
    if (d?.window?.moved && (!z || z.refused)) {
      this.#say(`Moved the ${d.title.replace(/ and its group$/, '')} window`);
      return;
    }
    if (!d || !z) return;
    if (z.refused) {
      this.#say(z.reason ? `Cannot move ${d.title} there: ${z.reason}` : `Cannot move ${d.title} there`);
      return;
    }
    this.#remember();
    // The view that leads the move (a group's open one): its group, after the move, is the new place.
    const lead =
      d.dragged.kind === 'view' ? d.dragged.ref : findGroup(this.#o.shell.layout.value, d.dragged.id)?.group.active;
    if (d.dragged.kind === 'view') this.#moveView(d.dragged.ref, z.target, d.main);
    else this.#moveGroup(d.dragged.id, z.target, d.main);
    this.#keepMain(lead);
    this.#say(`Moved ${d.title}: ${lower(z.label)}`);
    if (d.dragged.kind === 'view') this.#focusView(d.dragged.ref);
  }

  /**
   * A drop that would push the main area under its least size: the new group at its least, the others give way (draft
   * Consequences). Each docked node beside the main area has its size written again through the shell's `resize`,
   * which clamps it to leave the main area `MinMainSize`: the one holding the moved view first, then the rest.
   */
  #keepMain(ref: string | undefined): void {
    const shell = this.#o.shell;
    const l = shell.layout.value;
    const place = ref ? findView(l, ref) : undefined;
    if (!place || place.window || inRegion(l, place.group.id)) return;
    const beside: LayoutNode[] = [];
    const walk = (n: LayoutNode) => {
      if (n.kind !== 'split' || !containsMain(n)) return;
      for (const c of n.children) {
        if (containsMain(c)) walk(c);
        else if (n.dir === 'row' && c.kind !== 'main' && c.kind !== 'content') beside.push(c);
      }
    };
    walk(l.root);
    const holds = (n: LayoutNode): boolean =>
      n.kind === 'group' ? n.id === place.group.id : n.kind === 'split' && n.children.some(holds);
    beside.sort((a, b) => Number(holds(b)) - Number(holds(a)));
    for (const n of beside) {
      const now = nodeOf(shell.layout.value, n.id);
      if (now && (now.kind === 'group' || now.kind === 'split')) shell.resize(n.id, now.size ?? DefaultGroupSize);
    }
  }

  #remember(): void {
    this.#undo.push(this.#o.shell.save());
    if (this.#undo.length > UndoDepth) this.#undo.shift();
    this.undoCount.set(this.#undo.length);
  }

  /** One drop: the real model's operation where it has one, the mock's fake where not. */
  #moveView(ref: string, t: MockTarget, main: Rect): void {
    const shell = this.#o.shell;
    const l = shell.layout.value;
    switch (t.kind) {
      case 'tab': {
        // Moving within its own group: the index counts the list without it.
        const place = findView(l, ref);
        let index = t.index;
        if (place?.group.id === t.group) {
          const own = place.group.views.indexOf(ref);
          if (own < index) index--;
        }
        return void shell.move(ref, { kind: 'tab', group: t.group, index });
      }
      case 'split':
        return void shell.move(ref, { kind: 'split', node: t.group, side: t.side });
      case 'region':
        return shell.split(ref, t.side, 'content');
      case 'float': {
        const r = t.rect;
        return void shell.move(ref, { kind: 'float', rect: { ...r, x: r.x - main.x, y: r.y - main.y } });
      }
      case 'edge':
        return this.#toEdge(ref, t.home);
    }
  }

  /** The edge containers, approximated: the left column (or a new one), the right column's end, a group under the main area. */
  #toEdge(ref: string, home: 'left' | 'right' | 'bottom'): void {
    const shell = this.#o.shell;
    const l = shell.layout.value;
    if (home === 'left') {
      const left = leftColumn(l);
      if (left) return void shell.move(ref, { kind: 'split', node: left.id, side: 'bottom' });
      return void shell.move(ref, { kind: 'split', node: l.root.id, side: 'left', size: DefaultGroupSize });
    }
    if (home === 'right') {
      const right = rightColumn(l);
      if (right) return void shell.move(ref, { kind: 'split', node: right.id, side: 'bottom' });
      return void shell.move(ref, { kind: 'split', node: l.root.id, side: 'right', size: DefaultGroupSize });
    }
    const bottom = bottomGroup(l);
    if (bottom && !bottom.views.includes(ref)) return void shell.move(ref, { kind: 'tab', group: bottom.id });
    return void shell.move(ref, { kind: 'split', node: 'main', side: 'bottom', size: DefaultSplitSize });
  }

  /** A group dragged by its header: every view of it, its open one kept open (the draft's `moveGroup`). */
  #moveGroup(id: string, t: MockTarget, main: Rect): void {
    const shell = this.#o.shell;
    const place = findGroup(shell.layout.value, id);
    const g = place?.group;
    if (!g) return;
    // A window dropped as a window: moved there (its rect in the main area's px).
    if (place.window && t.kind === 'float') {
      const r = t.rect;
      shell.setWindowRect(id, { ...r, x: r.x - main.x, y: r.y - main.y });
      return;
    }
    const views = this.#shown(id);
    const active = g.active;
    const [first, ...rest] = views;
    if (!first) return;
    this.#moveView(first, t, main);
    const into = findView(shell.layout.value, first)?.group.id;
    if (!into) return;
    let index =
      t.kind === 'tab' ? (findGroup(shell.layout.value, into)?.group.views.indexOf(first) ?? 0) + 1 : undefined;
    for (const v of rest) {
      shell.move(v, { kind: 'tab', group: into, index });
      if (index !== undefined) index++;
    }
    if (active) shell.show(active);
  }

  #focusView(ref: string): void {
    queueMicrotask(() => {
      const root = this.#o.root;
      const frame = root.querySelector(`[data-msui-view="${ref}"]`);
      const tab = frame?.querySelector<HTMLElement>('[role="tab"][aria-selected="true"]');
      const title = this.#o.shell.view(ref)?.title;
      const rail = title ? root.querySelector<HTMLElement>(`[data-rail-button][aria-label="${title}"]`) : null;
      (tab ?? rail ?? frame?.querySelector<HTMLElement>('header'))?.focus?.();
    });
  }

  /** Ends a drag (or Move to's preview) without dropping; the layout as it was. */
  #cancel(said = false): void {
    if (this.#pending?.timer) clearTimeout(this.#pending.timer);
    this.#pending = undefined;
    this.#endPointer?.();
    this.#endPointer = undefined;
    const d = this.#drag;
    this.#drag = undefined;
    if (!d) return;
    // A window moved by a drag that is cancelled: back where it was (its undo step dropped with it).
    if (said && d.window?.moved) {
      this.#o.shell.setWindowRect(d.window.id, d.window.start);
      this.#undo.pop();
      this.undoCount.set(this.#undo.length);
    }
    d.source?.removeAttribute('data-dock-source');
    this.#o.root.removeAttribute('data-dock-dragging');
    this.#o.root.removeAttribute('data-dock-refused');
    this.#overlay.hidden = true;
    this.#marks.replaceChildren();
    this.dragging.set(false);
    if (said) this.#say('Move cancelled');
  }

  // -------------------------------------------------------------------------------------------------------------------
  // The overlay (draft L3, L4): outlines, edge guides, the compass under the pointer, the preview, its label, the ghost

  #paint(x: number, y: number): void {
    const d = this.#drag!;
    const z = this.#zone;
    const parts: HTMLElement[] = [];
    const box = (attr: string, r: Rect) => {
      const el = this.#el('div', attr);
      place(el, r);
      parts.push(el);
      return el;
    };
    // From the drag's start: a faint outline on every group and the content (where a drop can go at all).
    // Move to's preview: the place alone (its preview and label), no outlines or guides: nothing to aim at.
    if (!d.keyboard) for (const r of d.outlines) box('data-dock-outline', r);
    // The guides: the edge guides always; over a group or the content, its compass (draft L3).
    const owner = z?.group ?? d.owner;
    for (const k of d.keyboard ? [] : d.zones) {
      if (!k.guide || (k.group !== undefined && k.group !== owner)) continue;
      const on = k === z || (k.atPointer === true && z === d.float && z !== undefined);
      const el = box('data-dock-guide', k.guide);
      if (k.pictogram) el.innerHTML = pictogramSvg(k.pictogram);
      el.setAttribute('data-pictogram', k.pictogram ?? '');
      el.setAttribute('title', k.reason ? `${k.label}: ${k.reason}` : k.label);
      setFlag(el, 'data-on', on);
      setFlag(el, 'data-refused', !!k.refused);
    }
    // The preview (never for a refused target) and its label's pill, kept across frames (they move with a transition).
    const p = this.#preview;
    const pill = this.#pill;
    const shown = !!z && !z.refused;
    // A refused target with a reason (a lock's: "Plot stands alone"): no preview, its reason in a quiet pill under it.
    const why = !!z?.refused && !!z.reason;
    // Shown again: placed at once (the transition is for moving between targets, not from a stale place).
    const appearing = shown && p.hidden;
    p.hidden = !shown;
    pill.hidden = !shown && !why;
    setFlag(pill, 'data-refused', why);
    if (appearing) {
      p.style.transition = 'none';
      pill.style.transition = 'none';
    }
    if (z && shown) {
      place(p, z.preview);
      const caret = z.target.kind === 'tab' && (z.preview.width <= 2 || z.preview.height <= 2);
      setFlag(p, 'data-caret', caret);
      p.setAttribute('data-kind', z.target.kind);
      pill.textContent = z.label;
      pill.style.left = `${z.preview.x + z.preview.width / 2}px`;
      pill.style.top = `${caret ? Math.max(0, z.preview.y - 26) : z.preview.y + 6}px`;
    } else if (z && why) {
      // Above its guide (a compass's: above the compass), clear of the other guides and of the ghost under the pointer.
      const at = z.guide ?? z.preview;
      const lift = z.group !== undefined ? GuidePx + GuideGapPx : 0;
      pill.textContent = `${z.label}: ${z.reason!}`;
      pill.style.left = `${at.x + at.width / 2}px`;
      pill.style.top = `${Math.max(0, at.y - lift - 26)}px`;
    }
    if (appearing) {
      // One read so the place is taken without the transition, then the transition back.
      void p.offsetWidth;
      p.style.transition = '';
      pill.style.transition = '';
    }
    setFlag(this.#o.root, 'data-dock-refused', !!z?.refused);
    this.#ghost.hidden = d.keyboard || !!d.window;
    if (!d.keyboard) {
      this.#ghost.style.left = `${x + 12}px`;
      this.#ghost.style.top = `${y + 16}px`;
      this.#ghost.textContent = d.title;
    }
    this.#marks.replaceChildren(...parts);
    this.#overlay.setAttribute('data-zone', z ? (z.refused ? 'refused' : z.target.kind) : 'none');
    this.#overlay.setAttribute('aria-label', z ? (z.refused ? `${z.label}: ${z.reason ?? 'not here'}` : z.label) : '');
  }

  // -------------------------------------------------------------------------------------------------------------------
  // Move to (draft L5): the places a drag offers, as a submenu in words; the row under the pointer or the keys previewed

  /**
   * The Move to rows for a view: the shell's edges, the rail, each group (join, and its splits in a submenu), beside the
   * content, a window. Every place the drag offers, named as the drag names it; one a lock forbids greyed with its
   * reason; one that changes nothing left out. The row the pointer or the keys rest on shows the drag's preview.
   */
  moveToItems(ref: string): ContextMenuItem[] {
    const dragged: Dragged = { kind: 'view', ref };
    const zones = dockZones(this.#input(dragged));
    const m = this.#mainBox();
    const size = this.#o.shell.view(ref)?.size ?? DefaultWindowSize;
    const fr = { x: m.x + (m.width - size.width) / 2, y: m.y + (m.height - size.height) / 2, ...size };
    const win: Zone = { target: { kind: 'float', rect: fr }, hit: fr, preview: fr, label: 'Window', rank: 0 };
    const row = (z: Zone, label = z.label): ContextMenuItem => ({
      id: `move:${z.label}`,
      label,
      disabled: z.refused ? (z.reason ?? 'Not here') : undefined,
      onActive: () => this.#previewZone(dragged, z),
      run: () => this.#moveTo(dragged, z),
    });
    // A refused zone with no reason (its own place: no change) is not a place to offer.
    const offered = zones.filter((z) => !z.refused || z.reason);
    const edges = offered.filter((z) => z.target.kind === 'edge');
    const rail = offered.find((z) => z.pictogram === 'rail');
    const railId = rail?.target.kind === 'tab' ? rail.target.group : undefined;
    const joins = offered.filter((z) => z.pictogram === 'join' && z.group !== railId);
    const groups = [...new Set(offered.filter((z) => z.target.kind === 'split').map((z) => z.group!))];
    const content = offered.filter((z) => z.target.kind === 'region' && !z.refused);
    const items: ContextMenuItem[] = [...edges.map((z) => row(z))];
    if (rail) items.push(row(rail));
    joins.forEach((z, k) => items.push({ ...row(z), separated: k === 0 }));
    for (const [k, g] of groups.entries()) {
      const splits = offered.filter((z) => z.target.kind === 'split' && z.group === g);
      const name =
        joins.find((z) => z.group === g)?.label.replace(/^Join /, '') ??
        splits[0].label.replace(/^Split \S+ (of )?/, '');
      // its own group (it holds other views): a split takes it out, beside them
      const own = findView(this.#o.shell.layout.value, ref)?.group.id === g;
      items.push({
        id: `move:beside:${g}`,
        label: own ? 'Out of its group' : `Beside ${name}`,
        separated: k === 0 && !joins.length,
        items: splits.map((z) => row(z)),
        run: () => {},
      });
    }
    if (content.length)
      items.push({
        id: 'move:content',
        label: 'Beside the content',
        separated: true,
        items: content.map((z) => row(z)),
        run: () => {},
      });
    items.push({ ...row(win), separated: !content.length });
    return items;
  }

  /** The drag's overlay for one place, while its row is active (the drag started without a pointer on first use). */
  #previewZone(dragged: Dragged, z: Zone): void {
    if (!this.#drag) this.#start(dragged, undefined, true);
    const d = this.#drag!;
    if (!d.keyboard) return;
    // the same place (the rail's slot and its strip's end caret share a label: the pictogram tells them apart)
    const i = d.zones.findIndex(
      (x) => x.label === z.label && x.target.kind === z.target.kind && x.pictogram === z.pictogram,
    );
    if (i >= 0) d.current = i;
    else {
      // the window in the main area's middle: not one of the drag's zones
      d.zones.push(z);
      d.current = d.zones.length - 1;
    }
    this.#paint(0, 0);
  }

  /** Moves the view to a place chosen in Move to: one undo step, as a drop. */
  #moveTo(dragged: Dragged, z: Zone): void {
    if (this.#drag?.keyboard) this.#cancel();
    if (z.refused || dragged.kind !== 'view') return;
    this.#remember();
    this.#moveView(dragged.ref, z.target, this.#mainBox());
    this.#keepMain(dragged.ref);
    const title = this.#o.shell.view(dragged.ref)?.title ?? dragged.ref;
    this.#say(`Moved ${title}: ${lower(z.label)}`);
    this.#focusView(dragged.ref);
  }

  // -------------------------------------------------------------------------------------------------------------------
  // Menus and keys

  /** The mock's own menu for a tab or a rail button (the shell's menus cannot take a row): Move to, and the short ways. */
  #menuItems(ref: string): ContextMenuItem[] {
    const shell = this.#o.shell;
    if (this.#locked) return [];
    const items: ContextMenuItem[] = [];
    // A fixed view (draft L1: not chosen) has no move rows: it stays where the app put it.
    if (this.#movable({ kind: 'view', ref })) {
      items.push(
        { id: 'move-to', label: 'Move to', items: this.moveToItems(ref), run: () => {} },
        { id: 'float', label: 'Float', run: () => this.#act(() => shell.float(ref)) },
      );
      if (findView(shell.layout.value, ref)?.group.id !== RightGroup) {
        // Dock right joins the rail's group: refused, with its reason, for a view that stands alone (draft L1).
        const alone = this.#o.standsAlone?.(ref) ? `${shell.view(ref)?.title ?? ref} stands alone` : undefined;
        items.push({
          id: 'dock',
          label: 'Dock right',
          disabled: alone,
          run: () => this.#act(() => shell.dock(ref, RightGroup)),
        });
      }
    }
    items.push({ id: 'hide', label: 'Hide', separated: items.length > 0, run: () => this.hide(ref) });
    // Reset location (shell D11): this view back at its place in the default layout, the rest kept.
    const title = shell.view(ref)?.title ?? ref;
    items.push({
      id: 'reset-location',
      label: 'Reset location',
      disabled: this.atHome(ref) ? `${title} is at its place` : undefined,
      run: () => this.resetLocation(ref),
    });
    // The rail's menu: Put back for every hidden view (where it was hidden).
    for (const h of shell.layout.value.hidden) {
      const def = shell.view(h);
      if (def) items.push({ id: `put-back:${h}`, label: `Put back ${def.title}`, run: () => this.putBack(h) });
    }
    items.push(...this.layoutItems());
    if (this.#undo.length)
      items.push({ id: 'undo', label: 'Undo layout change', shortcut: 'mod+alt+Z', run: () => this.undo() });
    return items;
  }

  /** The layout rows (shell D11): Layouts › (the named ones), Reset layout. None while locked. */
  layoutItems(): ContextMenuItem[] {
    if (this.#locked) return [];
    const named = this.#o.layouts ?? [];
    const items: ContextMenuItem[] = [];
    if (named.length > 1)
      items.push({
        id: 'layouts',
        label: 'Layouts',
        separated: true,
        items: named.map((n) => ({ id: `layout:${n.id}`, label: n.label, run: () => this.applyLayout(n.id) })),
        run: () => {},
      });
    items.push({
      id: 'reset-layout',
      label: 'Reset layout',
      separated: named.length <= 1,
      run: () => this.resetLayout(),
    });
    return items;
  }

  #act(fn: () => void): void {
    this.#remember();
    fn();
  }

  #openMenu(ref: string, at: { x: number; y: number }, anchor: Element): void {
    this.#closeMenu?.();
    const items = this.#menuItems(ref);
    if (!items.length) {
      this.#say('The layout is locked');
      return;
    }
    const menuRoot = anchor.closest<HTMLElement>('.msui-root') ?? this.#doc.body;
    const close = openContextMenu(menuRoot, at, items, () => {
      // Move to's preview ends with the menu.
      if (this.#drag?.keyboard) this.#cancel();
      if (this.#closeMenu === close) this.#closeMenu = undefined;
    });
    this.#closeMenu = close;
  }

  #contextMenu(e: MouseEvent): void {
    const target = e.target as Element;
    const s = this.#source(target);
    // Locked: no layout rows anywhere (the shell's own header menus are layout rows too).
    if (this.#locked && (s || target.closest('header'))) {
      e.preventDefault();
      e.stopPropagation();
      this.#say('The layout is locked');
      return;
    }
    if (!s) return;
    // A tab's or a rail button's view; a header's only for a group of one view (its title, no tabs: the view's menu).
    const lone = s.dragged.kind === 'group' ? this.#shown(s.dragged.id) : [];
    const ref = s.dragged.kind === 'view' ? s.dragged.ref : lone.length === 1 ? lone[0] : undefined;
    if (!ref) return;
    e.preventDefault();
    e.stopPropagation();
    this.#openMenu(ref, { x: e.clientX, y: e.clientY }, s.el);
  }

  #rootKey(e: KeyboardEvent): void {
    // Undo: mod+alt+Z (the code: Alt changes the key on a Mac).
    if ((e.metaKey || e.ctrlKey) && e.altKey && e.code === 'KeyZ') {
      e.preventDefault();
      this.undo();
      return;
    }
    if (!((e.key === 'F10' && e.shiftKey) || e.key === 'ContextMenu')) return;
    const target = e.target as Element;
    const s = this.#source(target);
    if (this.#locked && (s || target.closest('header'))) {
      e.preventDefault();
      e.stopPropagation();
      this.#say('The layout is locked');
      return;
    }
    if (!s || s.dragged.kind !== 'view' || s.el.tagName === 'HEADER') return;
    e.preventDefault();
    e.stopPropagation();
    const r = s.el.getBoundingClientRect();
    this.#openMenu(s.dragged.ref, { x: r.left, y: r.bottom }, s.el);
  }

  // -------------------------------------------------------------------------------------------------------------------

  #say(text: string): void {
    this.#live.textContent = text;
    this.#o.onStatus?.(text);
  }

  #el(tag: string, attr: string): HTMLElement {
    const el = this.#doc.createElement(tag);
    el.setAttribute(attr, '');
    return el;
  }

  #listen(el: EventTarget, type: string, fn: (e: Event) => void, capture = false): void {
    el.addEventListener(type, fn, capture);
    this.#cleanups.push(() => el.removeEventListener(type, fn, capture));
  }
}

/**
 * A guide's pictogram (draft L3): a 20 px frame with the landing part filled (a split's half, the whole for a join with
 * its tab, a small window, an edge's column or band). Drawn in `currentColor`: the surface's ink, the accent when hit.
 */
function pictogramSvg(p: Pictogram): string {
  const fill = (x: number, y: number, w: number, h: number) =>
    `<rect x="${x}" y="${y}" width="${w}" height="${h}" rx="1" fill="currentColor" fill-opacity="0.55"/>`;
  const part =
    p === 'left'
      ? fill(2, 2, 8, 16)
      : p === 'right'
        ? fill(10, 2, 8, 16)
        : p === 'top'
          ? fill(2, 2, 16, 8)
          : p === 'bottom'
            ? fill(2, 10, 16, 8)
            : p === 'join'
              ? `${fill(2, 6, 16, 12)}<rect x="3" y="3" width="6" height="3" rx="1" fill="currentColor"/>`
              : p === 'window'
                ? `${fill(6, 6, 9, 8)}<rect x="6" y="6" width="9" height="2" fill="currentColor"/>`
                : p === 'rail'
                  ? // The rail: its buttons, and the slot under them (dashed): where the view goes.
                    `<rect x="13.5" y="3" width="3" height="3" rx="0.5" fill="currentColor"/><rect x="13.5" y="7.5" width="3" height="3" rx="0.5" fill="currentColor"/><rect x="13" y="12" width="4" height="4" rx="0.5" fill="none" stroke="currentColor" stroke-width="1" stroke-dasharray="1.5 1"/><line x1="12" y1="2" x2="12" y2="18" stroke="currentColor" stroke-width="1"/>`
                  : p === 'edge-left'
                    ? fill(2, 2, 5, 16)
                    : p === 'edge-right'
                      ? fill(13, 2, 5, 16)
                      : fill(2, 13, 16, 5);
  const dash = p === 'window' ? ' stroke-dasharray="2 2"' : '';
  return `<svg viewBox="0 0 20 20" width="20" height="20" aria-hidden="true"><rect x="1.5" y="1.5" width="17" height="17" rx="2" fill="none" stroke="currentColor" stroke-width="1.2"${dash}/>${part}</svg>`;
}

function setFlag(el: HTMLElement, attr: string, on: boolean): void {
  if (on) el.setAttribute(attr, '');
  else el.removeAttribute(attr);
}

function place(el: HTMLElement, r: Rect): void {
  el.style.left = `${r.x}px`;
  el.style.top = `${r.y}px`;
  el.style.width = `${r.width}px`;
  el.style.height = `${r.height}px`;
}

const lower = (s: string) => s.charAt(0).toLowerCase() + s.slice(1);

/** The left column: the root row's first child when the main area is not in it. */
function leftColumn(l: ShellLayout): LayoutNode | undefined {
  const r = l.root;
  if (r.kind !== 'split' || r.dir !== 'row') return undefined;
  const first = r.children[0];
  return first && !containsMain(first) ? first : undefined;
}

/** The group under the main area: the main area's column's last child, when it is a group. */
function bottomGroup(l: ShellLayout) {
  const walk = (n: LayoutNode): LayoutNode | undefined => {
    if (n.kind !== 'split') return undefined;
    const i = n.children.findIndex((c) => c.kind === 'main');
    if (i >= 0 && n.dir === 'column') {
      const last = n.children[n.children.length - 1];
      return i < n.children.length - 1 && last.kind === 'group' ? last : undefined;
    }
    for (const c of n.children) {
      const f = walk(c);
      if (f) return f;
    }
    return undefined;
  };
  const g = walk(l.root);
  return g?.kind === 'group' ? g : undefined;
}
