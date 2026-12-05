/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A list of rows for the mocks (a tree's or a flat one's): the grammar's pointer and keys, members lit, a hover both
// ways. Plain DOM; rows made again only when the rows change, members and hover set in place.

import { h } from './dom.js';
import type { ListSelection } from './grammar.js';
import type { Store } from './store.js';

export interface RowSpec {
  readonly key: string;
  readonly kind: string;
  readonly label: string;
  readonly level: number;
  readonly color?: string;
  /** A row that opens: its chevron; `open` its state. */
  readonly expandable?: boolean;
  readonly open?: boolean;
}

export interface RowsViewOptions {
  readonly role: 'tree' | 'listbox';
  readonly label: string;
  readonly store: Store;
  readonly selection: ListSelection<string>;
  /** A press on a chevron, or Right and Left. */
  readonly onToggle?: (key: string, open: boolean) => void;
}

/** A menu is open: the pointer over it says nothing about the lists. */
export const menuIsOpen = () => !!document.querySelector('[role="menu"]');

export class RowsView {
  readonly el: HTMLElement;
  private specs: readonly RowSpec[] = [];
  private focus: string | undefined;
  /** The ring is the keyboard's: set by a key moving the focus, cleared by a pointer press. */
  private ring = false;
  constructor(private readonly o: RowsViewOptions) {
    this.el = h('div', {
      class: 'mk-rows',
      role: o.role,
      'aria-label': o.label,
      'aria-multiselectable': 'true',
      tabindex: 0,
    });
    this.el.addEventListener('click', (e) => this.click(e));
    this.el.addEventListener('keydown', (e) => this.onKeys(e));
    // a Tab into the list puts the ring on a row (the first, when none is the cursor); a press has its own rule
    this.el.addEventListener('focus', () => {
      if (!this.el.matches(':focus-visible')) return;
      if (!this.focus && this.specs.length) this.focus = this.specs[0].key;
      this.ring = true;
      this.refresh();
    });
    this.el.addEventListener('pointerover', (e) => {
      const key = (e.target as Element).closest<HTMLElement>('[data-key]')?.dataset.key;
      if (key && !menuIsOpen()) o.store.hover(key);
    });
    this.el.addEventListener('pointerleave', () => {
      if (!menuIsOpen()) o.store.hover(undefined);
    });
    o.store.subscribe(() => this.refresh());
  }

  get rowKeys(): string[] {
    return this.specs.map((s) => s.key);
  }

  setRows(specs: readonly RowSpec[]) {
    this.specs = specs;
    const tree = this.o.role === 'tree';
    this.el.replaceChildren(
      ...specs.map((s) =>
        h(
          'div',
          {
            class: 'mk-row',
            role: tree ? 'treeitem' : 'option',
            'data-key': s.key,
            'data-kind': s.kind,
            'aria-level': tree ? s.level + 1 : undefined,
            'aria-expanded': s.expandable ? String(!!s.open) : undefined,
            style: `padding-inline-start: ${4 + s.level * 14}px`,
          },
          h(
            'span',
            { class: 'mk-chev', 'data-chevron': s.expandable ? '' : undefined },
            s.expandable ? (s.open ? '▾' : '▸') : '',
          ),
          h('span', {
            class: 'mk-dot',
            style: `background: ${s.color ?? 'var(--msui-text-subtle)'}; ${s.kind === 'folder' ? '' : 'border-radius: 50%;'}`,
          }),
          h('span', { class: 'mk-label' }, s.label),
        ),
      ),
    );
    if (this.focus && !specs.some((s) => s.key === this.focus)) this.focus = undefined;
    this.refresh();
  }

  private rowOf(key: string): HTMLElement | undefined {
    return [...this.el.children].find((c) => (c as HTMLElement).dataset.key === key) as HTMLElement | undefined;
  }

  refresh() {
    const { store } = this.o;
    for (const row of this.el.children as unknown as Iterable<HTMLElement>) {
      const item = store.items.get(row.dataset.key!);
      const picked = store.selection.has(item.id);
      row.setAttribute('aria-selected', String(picked));
      // lit: held by a selected folder (a file of it), not itself picked
      toggle(row, 'data-lit', !picked && store.isMember(item));
      toggle(row, 'data-hover', store.isHovered(item));
      toggle(row, 'data-cursor', this.focus === item.id);
      toggle(row, 'data-focus', this.ring && this.focus === item.id);
    }
  }

  private setFocus(key: string | undefined) {
    this.focus = key;
    this.ring = true;
    this.refresh();
    if (key) this.rowOf(key)?.scrollIntoView?.({ block: 'nearest' });
  }

  private click(e: MouseEvent) {
    const t = e.target as Element;
    const row = t.closest<HTMLElement>('[data-key]');
    if (!row) return;
    const key = row.dataset.key!;
    this.el.focus({ preventScroll: true });
    this.focus = key;
    this.ring = false;
    this.refresh();
    if (t.closest('[data-chevron]') && row.hasAttribute('aria-expanded')) {
      this.o.onToggle?.(key, row.getAttribute('aria-expanded') !== 'true');
      return;
    }
    this.o.selection.fromPointer(e, key);
  }

  private onKeys(e: KeyboardEvent) {
    const { selection } = this.o;
    if (selection.fromKey(e)) return e.preventDefault();
    const keys = this.rowKeys;
    const at = this.focus ? keys.indexOf(this.focus) : -1;
    const move = (i: number) => {
      e.preventDefault();
      if (keys.length) this.setFocus(keys[Math.max(0, Math.min(keys.length - 1, i))]);
    };
    switch (e.key) {
      case 'ArrowDown':
        return move(at + 1);
      case 'ArrowUp':
        return move(at < 0 ? 0 : at - 1);
      case 'Home':
        return move(0);
      case 'End':
        return move(keys.length - 1);
      case 'Enter':
      case ' ':
        if (this.focus) {
          e.preventDefault();
          selection.fromPointer(e, this.focus);
        }
        return;
      case 'ArrowRight':
      case 'ArrowLeft': {
        const spec = this.specs.find((s) => s.key === this.focus);
        if (spec?.expandable && spec.open !== (e.key === 'ArrowRight')) {
          e.preventDefault();
          this.o.onToggle?.(spec.key, e.key === 'ArrowRight');
        }
      }
    }
  }
}

function toggle(el: HTMLElement, attr: string, on: boolean) {
  if (on) el.setAttribute(attr, '');
  else el.removeAttribute(attr);
}
