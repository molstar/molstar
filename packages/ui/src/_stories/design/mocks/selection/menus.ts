/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// One context menu by kind (draft M1): the app declares the kind of a target and rows per kind; the mock's own
// model and routes. A menu shows nine rows, the rest under More…; its title row names the thing, with widen and
// narrow along a path; the selection's menu where the thing is selected.

import { type ContextMenuItem, openContextMenu } from '../../../../components/context-menu/context-menu.js';
import { h } from './dom.js';
import { PickPath } from './grammar.js';

export interface Target {
  readonly kind: string;
  readonly id: string;
}

export interface Route {
  rows(target: Target): ContextMenuItem[];
  /** Rows after the first ones: past nine in all, they go under More…. */
  more?(target: Target): ContextMenuItem[];
}

export const MenuMostRows = 9;
export const SelectionKind = 'selection';

export interface ContextMenusOptions {
  kindOf(target: Target): string;
  /** The title row's words for the thing at the path's step, or for the selection. */
  title(target: Target, path?: PickPath<Target>): string;
  /** A pick's path from the root, where the app has one. */
  steps?(target: Target): PickPath<Target> | undefined;
  inSelection(target: Target): boolean;
  /** What the menu acts on now (a hover on the thing), and `undefined` once it closes. */
  onTarget?(target: Target | undefined): void;
}

export class ContextMenus {
  private readonly routes = new Map<string, Route>();
  private readonly extra = new Map<string, { rows: ContextMenuItem[]; after?: string }[]>();
  private close: (() => void) | undefined;
  private token = 0;
  constructor(private readonly o: ContextMenusOptions) {}

  route(kind: string, route: Route) {
    this.routes.set(kind, route);
  }
  /** Another contributor's rows into a kind, after a row (the end by default); merged in registration order. */
  contribute(kind: string, rows: ContextMenuItem[], after?: string) {
    (this.extra.get(kind) ?? this.extra.set(kind, []).get(kind)!).push({ rows, after });
  }

  /** The menu's rows for a target: its route's, the contributors' merged in, past nine under More…. */
  items(target: Target): ContextMenuItem[] {
    const kind = this.o.kindOf(target);
    const route = this.routes.get(kind);
    if (!route) return [];
    let all = [...route.rows(target), ...(route.more?.(target) ?? [])];
    for (const c of this.extra.get(kind) ?? []) {
      const at = c.after ? all.findIndex((r) => r.id === c.after) : -1;
      all = at < 0 ? [...all, ...c.rows] : [...all.slice(0, at + 1), ...c.rows, ...all.slice(at + 1)];
    }
    if (all.length <= MenuMostRows) return all;
    return [
      ...all.slice(0, MenuMostRows),
      { id: 'more', label: 'More…', separated: true, run() {}, items: all.slice(MenuMostRows) },
    ];
  }

  open(root: HTMLElement, at: { x: number; y: number }, target: Target) {
    const inSelection = target.kind === SelectionKind || this.o.inSelection(target);
    this.show(
      root,
      at,
      inSelection ? { kind: SelectionKind, id: '*' } : target,
      inSelection ? undefined : this.o.steps?.(target),
    );
  }

  private show(root: HTMLElement, at: { x: number; y: number }, target: Target, path?: PickPath<Target>) {
    const token = ++this.token;
    this.close?.();
    const now = path ? path.current : target;
    const title = this.o.title(now, path);
    let off = () => {};
    const close = openContextMenu(
      root,
      at,
      this.items(now),
      () => {
        off();
        if (this.token !== token) return;
        this.close = undefined;
        this.o.onTarget?.(undefined);
      },
      { title },
    );
    this.close = close;
    this.o.onTarget?.(now);
    if (!path || path.steps.length < 2) return;
    // widen and narrow, in the title row and on Alt+↑ ↓: the same menu, one step up or down, at the same point
    const go = (dir: -1 | 1) => {
      const next = new PickPath(path.steps, path.at);
      if (dir < 0) next.widen();
      else next.narrow();
      if (next.at !== path.at) this.show(root, at, target, next);
    };
    const keys = (e: KeyboardEvent) => {
      if (!e.altKey || (e.key !== 'ArrowUp' && e.key !== 'ArrowDown')) return;
      e.preventDefault();
      e.stopPropagation();
      go(e.key === 'ArrowUp' ? -1 : 1);
    };
    // the capture phase: before the menu's own arrows
    document.addEventListener('keydown', keys, true);
    off = () => document.removeEventListener('keydown', keys, true);
    const menus = document.querySelectorAll('[role="menu"]');
    const titleEl = menus[menus.length - 1]?.querySelector<HTMLElement>('[role="presentation"][title]');
    if (!titleEl) return;
    const text = h('span', { style: 'flex: 1; min-width: 0; overflow: hidden; text-overflow: ellipsis;' }, title);
    titleEl.replaceChildren(text);
    titleEl.style.display = 'flex';
    titleEl.style.alignItems = 'center';
    titleEl.style.gap = '4px';
    const button = (dir: -1 | 1, glyph: string) => {
      const to = path.steps[path.at + dir];
      const label = to
        ? `${dir < 0 ? 'Widen' : 'Narrow'} to ${to.kind} (Alt+${dir < 0 ? '↑' : '↓'})`
        : `Nothing to ${dir < 0 ? 'widen' : 'narrow'} to`;
      return h(
        'button',
        {
          type: 'button',
          class: 'mk-btn',
          'aria-label': label,
          title: label,
          'aria-disabled': to ? undefined : 'true',
          'data-step': dir < 0 ? 'widen' : 'narrow',
          style: 'height: 16px; padding: 0 4px;' + (to ? '' : ' opacity: .4;'),
          onclick: (e: Event) => {
            e.stopPropagation();
            go(dir);
          },
        },
        glyph,
      );
    };
    titleEl.append(button(-1, '↑'), button(1, '↓'));
  }
}

/** A thing found under an event: its target and the element a key-opened menu hangs under. */
export interface Found {
  readonly target: Target;
  readonly anchor: HTMLElement;
}

export const HoldMs = 500;
export const DragSlopPx = 4;

/**
 * The routes (M1), delegated on a container: `contextmenu` at the pointer; the menu key and Shift+F10 under the
 * anchor; a held press on touch (and on a mouse with `hold`), its ending click swallowed so it picks nothing.
 */
export function installMenuRoutes(
  el: HTMLElement,
  open: (at: { x: number; y: number }, target: Target) => void,
  find: (from: EventTarget | null) => Found | undefined,
  options: { hold?: boolean; holdMs?: number } = {},
): () => void {
  let timer: ReturnType<typeof setTimeout> | undefined;
  let start = { x: 0, y: 0 };
  let heldAt = -Infinity;
  let swallow = false;
  const stop = () => {
    clearTimeout(timer);
    timer = undefined;
  };
  const ac = new AbortController();
  const on = <E extends Event>(type: string, fn: (e: E) => void, capture = false) =>
    el.addEventListener(type, fn as EventListener, { signal: ac.signal, capture });

  on<MouseEvent>('contextmenu', (e) => {
    const found = find(e.target);
    if (!found) return;
    e.preventDefault();
    // the long press of a touch screen may send one after the hold opened the menu
    if (performance.now() - heldAt < 800) return;
    open({ x: e.clientX, y: e.clientY }, found.target);
  });
  on<KeyboardEvent>('keydown', (e) => {
    if (e.key !== 'ContextMenu' && !(e.shiftKey && e.key === 'F10')) return;
    const found = find(e.target);
    if (!found) return;
    e.preventDefault();
    const r = found.anchor.getBoundingClientRect();
    open({ x: r.left + 12, y: r.bottom }, found.target);
  });
  on<PointerEvent>('pointerdown', (e) => {
    swallow = false;
    stop();
    const touch = e.pointerType === 'touch';
    if (!touch && !(options.hold && e.pointerType === 'mouse' && e.button === 0)) return;
    const found = find(e.target);
    if (!found) return;
    start = { x: e.clientX, y: e.clientY };
    timer = setTimeout(() => {
      timer = undefined;
      heldAt = performance.now();
      swallow = true;
      open(start, found.target);
    }, options.holdMs ?? HoldMs);
  });
  on<PointerEvent>('pointermove', (e) => {
    if (timer !== undefined && Math.hypot(e.clientX - start.x, e.clientY - start.y) > DragSlopPx) stop();
  });
  on('pointerup', stop);
  on('pointercancel', stop);
  // the ending click picks nothing
  on<MouseEvent>(
    'click',
    (e) => {
      if (!swallow) return;
      swallow = false;
      e.preventDefault();
      e.stopImmediatePropagation();
    },
    true,
  );
  return () => {
    stop();
    ac.abort();
  };
}
