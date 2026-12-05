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
  type Direction,
  dockZones,
  type GroupBox,
  hitZone,
  type MockTarget,
  nearestZone,
  type Pictogram,
  readingOrder,
  type StripBox,
  type Zone,
  type ZoneInput,
} from './zones.js';

// A mock of the docking draft (L3 the targets, L4 the drag, L5 the move mode, undo and the lock): crude on purpose. It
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
  /** Where an element is (client px); `getBoundingClientRect` by default (the twin gives a fixed geometry). */
  measure?(el: Element): Rect;
  /** The story's status line: what a drop did, the move mode's place. */
  onStatus?(text: string): void;
}

type Dragged = ZoneInput['dragged'];

interface Pending {
  readonly dragged: Dragged;
  readonly source: HTMLElement;
  readonly x: number;
  readonly y: number;
  readonly touch: boolean;
  timer?: ReturnType<typeof setTimeout>;
}

interface Active {
  readonly dragged: Dragged;
  readonly source?: HTMLElement;
  readonly zones: Zone[];
  readonly main: Rect;
  readonly shellBox: Rect;
  readonly title: string;
  readonly icon?: string;
  /** The zone the pointer (or the move mode) is on; -1 none (outside the shell: no drop). */
  current: number;
  /** The move mode (the keyboard's drag), not a pointer's. */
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
  /** Whether a drag (or the move mode) is on. */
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
    if (!s) return;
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
    this.#start(p.dragged, p.source, false);
    this.#point(x, y);
  }

  /** Reads every box once and computes the zones; the overlay on. */
  #start(dragged: Dragged, source: HTMLElement | undefined, keyboard: boolean): void {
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
    };
    source?.setAttribute('data-dock-source', '');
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
      });
    }
    // The rail: the rail group's strip (its buttons, a column), even while the group is folded.
    const nav = root.querySelector('nav');
    if (rail && nav) {
      // The buttons on screen (one under More measures nothing), each a view of the rail's group.
      const buttons = [...nav.querySelectorAll<HTMLElement>('[data-rail-button]')]
        .map((b) => ({ b, r: this.#measure(b) }))
        .filter(({ r }) => r.width > 0 && r.height > 0);
      const refs = buttons.map(
        ({ b }) => rail.views.find((v) => shell.view(v)?.title === b.getAttribute('aria-label')) ?? '',
      );
      const st: StripBox = {
        dir: 'column',
        box: this.#measure(nav),
        tabs: buttons.map(({ r }) => r),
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

  /** The zone under the point; nowhere over the shell, or outside it, floats a window at the pointer. */
  #point(x: number, y: number): void {
    const d = this.#drag;
    if (!d) return;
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
    if (!d || !z) return;
    if (z.refused) {
      this.#say(`Cannot move ${d.title} there`);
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
        return shell.move(ref, { kind: 'group', id: t.group, index });
      }
      case 'split':
        return shell.move(ref, { kind: 'edge', of: t.group, side: t.side });
      case 'region':
        return shell.split(ref, t.side, 'content');
      case 'float': {
        const r = t.rect;
        return shell.move(ref, { kind: 'float', rect: { ...r, x: r.x - main.x, y: r.y - main.y } });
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
      if (left) return shell.move(ref, { kind: 'edge', of: left.id, side: 'bottom' });
      return shell.move(ref, { kind: 'edge', of: l.root.id, side: 'left', size: DefaultGroupSize });
    }
    if (home === 'right') {
      const right = rightColumn(l);
      if (right) return shell.move(ref, { kind: 'edge', of: right.id, side: 'bottom' });
      return shell.move(ref, { kind: 'edge', of: l.root.id, side: 'right', size: DefaultGroupSize });
    }
    const bottom = bottomGroup(l);
    if (bottom && !bottom.views.includes(ref)) return shell.move(ref, { kind: 'group', id: bottom.id });
    return shell.move(ref, { kind: 'edge', of: 'main', side: 'bottom', size: DefaultSplitSize });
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
      shell.move(v, { kind: 'group', id: into, index });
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

  /** Ends a drag (or the move mode) without dropping; the layout as it was. */
  #cancel(said = false): void {
    if (this.#pending?.timer) clearTimeout(this.#pending.timer);
    this.#pending = undefined;
    this.#endPointer?.();
    this.#endPointer = undefined;
    this.#endKeys?.();
    this.#endKeys = undefined;
    const d = this.#drag;
    this.#drag = undefined;
    if (!d) return;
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
    for (const r of d.outlines) box('data-dock-outline', r);
    // The guides: the edge guides always; over a group or the content, its compass (draft L3).
    const owner = z?.group;
    for (const k of d.zones) {
      if (!k.guide || (k.group !== undefined && k.group !== owner)) continue;
      const on = k === z || (k.atPointer === true && z === d.float && z !== undefined);
      const el = box('data-dock-guide', k.guide);
      if (k.pictogram) el.innerHTML = pictogramSvg(k.pictogram);
      el.setAttribute('data-pictogram', k.pictogram ?? '');
      el.setAttribute('title', k.label);
      setFlag(el, 'data-on', on);
      setFlag(el, 'data-refused', !!k.refused);
    }
    // The preview (never for a refused target) and its label's pill, kept across frames (they move with a transition).
    const p = this.#preview;
    const pill = this.#pill;
    const shown = !!z && !z.refused;
    // Shown again: placed at once (the transition is for moving between targets, not from a stale place).
    const appearing = shown && p.hidden;
    p.hidden = !shown;
    pill.hidden = !shown;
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
    }
    if (appearing) {
      // One read so the place is taken without the transition, then the transition back.
      void p.offsetWidth;
      p.style.transition = '';
      pill.style.transition = '';
    }
    setFlag(this.#o.root, 'data-dock-refused', !!z?.refused);
    this.#ghost.hidden = d.keyboard;
    if (!d.keyboard) {
      this.#ghost.style.left = `${x + 12}px`;
      this.#ghost.style.top = `${y + 16}px`;
      this.#ghost.textContent = d.title;
    }
    this.#marks.replaceChildren(...parts);
    this.#overlay.setAttribute('data-zone', z ? (z.refused ? 'refused' : z.target.kind) : 'none');
    this.#overlay.setAttribute('aria-label', z ? (z.refused ? `${z.label}: not here` : z.label) : '');
  }

  // -------------------------------------------------------------------------------------------------------------------
  // The move mode (draft L5): the same overlay, the zones in reading order, the arrows and Tab, Enter, Escape

  #endKeys: (() => void) | undefined;

  /** Enters the move mode for a view (the menu's Move…, or M after Shift+F10 on its tab). */
  startMoveMode(ref: string): void {
    if (this.#locked || this.#drag) return;
    const source = this.#doc.activeElement instanceof HTMLElement ? this.#doc.activeElement : undefined;
    this.#start({ kind: 'view', ref }, undefined, true);
    const d = this.#drag!;
    const m = d.main;
    const size = this.#o.shell.view(ref)?.size ?? DefaultWindowSize;
    const fr = { x: m.x + (m.width - size.width) / 2, y: m.y + (m.height - size.height) / 2, ...size };
    // A window: the content's centre when it is offered, else one in the middle of the main area.
    const window: Zone[] = d.zones.some((z) => z.atPointer)
      ? []
      : [{ target: { kind: 'float', rect: fr }, hit: fr, preview: fr, label: 'Window', rank: 0 }];
    const zones = readingOrder([...d.zones.filter((z) => !z.refused), ...window]);
    d.zones.splice(0, d.zones.length, ...zones);
    d.current = 0;
    this.#paint(0, 0);
    this.#say(`Move ${d.title}: ${d.zones[0]?.label ?? ''}`);
    const key = (e: KeyboardEvent) => {
      const dd = this.#drag;
      if (!dd?.keyboard) return;
      const dirs: Record<string, Direction> = {
        ArrowLeft: 'left',
        ArrowRight: 'right',
        ArrowUp: 'up',
        ArrowDown: 'down',
      };
      if (dirs[e.key]) dd.current = nearestZone(dd.zones, dd.current, dirs[e.key]);
      else if (e.key === 'Tab') dd.current = (dd.current + (e.shiftKey ? dd.zones.length - 1 : 1)) % dd.zones.length;
      else if (e.key === 'Enter') {
        e.preventDefault();
        e.stopPropagation();
        this.#drop();
        return;
      } else if (e.key === 'Escape') {
        e.preventDefault();
        e.stopPropagation();
        this.#cancel(true);
        source?.focus();
        return;
      } else return;
      e.preventDefault();
      e.stopPropagation();
      this.#paint(0, 0);
      this.#say(dd.zones[dd.current].label);
    };
    const win = this.#doc.defaultView!;
    win.addEventListener('keydown', key as EventListener, true);
    this.#endKeys = () => win.removeEventListener('keydown', key as EventListener, true);
  }

  // -------------------------------------------------------------------------------------------------------------------
  // Menus and keys

  /** The mock's own menu for a tab or a rail button (the shell's menus cannot take a row): Move…, and the short ways. */
  #menuItems(ref: string): ContextMenuItem[] {
    const shell = this.#o.shell;
    if (this.#locked) return [];
    const items: ContextMenuItem[] = [
      { id: 'move', label: 'Move…', shortcut: 'M', run: () => this.startMoveMode(ref) },
      { id: 'float', label: 'Float', run: () => this.#act(() => shell.float(ref)) },
    ];
    if (findView(shell.layout.value, ref)?.group.id !== RightGroup)
      items.push({ id: 'dock', label: 'Dock right', run: () => this.#act(() => shell.dock(ref, RightGroup)) });
    items.push({ id: 'hide', label: 'Hide', separated: true, run: () => this.hide(ref) });
    // The rail's menu: Put back for every hidden view (where it was hidden).
    for (const h of shell.layout.value.hidden) {
      const def = shell.view(h);
      if (def) items.push({ id: `put-back:${h}`, label: `Put back ${def.title}`, run: () => this.putBack(h) });
    }
    if (this.#undo.length)
      items.push({ id: 'undo', label: 'Undo layout change', shortcut: 'mod+alt+Z', run: () => this.undo() });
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
    // M moves (the draft: Shift+F10 on a tab, then M).
    const win = this.#doc.defaultView!;
    const m = (e: KeyboardEvent) => {
      if (e.key !== 'm' && e.key !== 'M') return;
      e.preventDefault();
      e.stopPropagation();
      this.#closeMenu?.();
      (anchor as HTMLElement).focus?.();
      this.startMoveMode(ref);
    };
    win.addEventListener('keydown', m, true);
    const close = openContextMenu(menuRoot, at, items, () => {
      win.removeEventListener('keydown', m, true);
      if (this.#closeMenu === done) this.#closeMenu = undefined;
    });
    const done = () => {
      win.removeEventListener('keydown', m, true);
      close();
    };
    this.#closeMenu = done;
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
    if (!s || s.dragged.kind !== 'view' || s.el.tagName === 'HEADER') return;
    e.preventDefault();
    e.stopPropagation();
    this.#openMenu(s.dragged.ref, { x: e.clientX, y: e.clientY }, s.el);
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
