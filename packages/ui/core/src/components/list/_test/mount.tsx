/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A grouped list mounted for a test (jsdom): groups of rows named by key and count, and the parts a test reads.

import type { State } from '@molstar/core/reactive';
import { vi } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { GroupedList, type GroupedListProps, type ListGroup } from '../grouped-list.js';

export interface Row {
  readonly id: string;
}

export function groupsOf(spec: Record<string, number>): ListGroup<Row>[] {
  return Object.entries(spec).map(([key, n]) => ({
    key,
    label: `Group ${key}`,
    rows: Array.from({ length: n }, (_, i) => ({ id: `${key}${i}` })),
  }));
}

export function mountList(
  spec: Record<string, number>,
  extra: Partial<GroupedListProps<Row>> = {},
): {
  groups: State<readonly ListGroup<Row>[]>;
  list: HTMLElement;
  head: (key: string) => HTMLElement | null;
  item: (id: string) => HTMLElement | null;
  detail: (id: string) => HTMLElement | null;
  shown: () => string[];
  dispose: () => void;
} {
  const groups = state<readonly ListGroup<Row>[]>(groupsOf(spec));
  const container = document.createElement('div');
  document.body.append(container);
  const dispose = render(
    () => (
      <GroupedList
        groups={groups}
        rowKey={(r) => r.id}
        render={(r) => ({ label: r.id })}
        aria-label="Test list"
        {...extra}
      />
    ),
    container,
  );
  flush();
  const list = container.querySelector<HTMLElement>('[role="tree"]')!;
  const head = (key: string) => container.querySelector<HTMLElement>(`[data-entry="g:${key}"]`);
  const item = (id: string) => container.querySelector<HTMLElement>(`[data-entry="r:${id}"] [role="treeitem"]`);
  const detail = (id: string) => container.querySelector<HTMLElement>(`[data-entry="d:${id}"]`);
  // the heads and rows in the DOM, in its order (not the bodies)
  const shown = () =>
    [...container.querySelectorAll<HTMLElement>('[data-entry]')]
      .map((el) => el.dataset.entry!)
      .filter((k) => !k.startsWith('d:'));
  return { groups, list, head, item, detail, shown, dispose };
}

export const click = (el: Element | null): void => {
  el!.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
  flush();
};

/**
 * A `ResizeObserver` for jsdom (which has none), installed as the global for the file's test: it records what is
 * observed and unobserved, and `resize(el, height)` tells every observer of `el` its new border box.
 */
export function fakeResizeObserver(): {
  observed: Set<Element>;
  unobserved: Element[];
  resize(el: Element, height: number): void;
} {
  const observers = new Set<{ fn: ResizeObserverCallback; els: Set<Element>; self: ResizeObserver }>();
  const observed = new Set<Element>();
  const unobserved: Element[] = [];
  class Fake {
    readonly #o: { fn: ResizeObserverCallback; els: Set<Element>; self: ResizeObserver };
    constructor(fn: ResizeObserverCallback) {
      this.#o = { fn, els: new Set(), self: this as unknown as ResizeObserver };
      observers.add(this.#o);
    }
    observe(el: Element) {
      this.#o.els.add(el);
      observed.add(el);
    }
    unobserve(el: Element) {
      this.#o.els.delete(el);
      observed.delete(el);
      unobserved.push(el);
    }
    disconnect() {
      for (const el of this.#o.els) observed.delete(el);
      this.#o.els.clear();
      observers.delete(this.#o);
    }
  }
  vi.stubGlobal('ResizeObserver', Fake);
  return {
    observed,
    unobserved,
    resize(el, height) {
      for (const o of observers) {
        if (!o.els.has(el)) continue;
        const entry = { target: el, borderBoxSize: [{ blockSize: height, inlineSize: 300 }] };
        o.fn([entry as unknown as ResizeObserverEntry], o.self);
      }
      flush();
    },
  };
}
