/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The quick allocation tier (`test:perf`) of a tree's Shift+↓ (tree §1, selection §1): a step is the key on the focused
// row (the navigation's capture and its own listener: the move asked for the frame, the selection ranged to the row
// moved to) and the frame that lands it (the rows' `tabindex` written, the row focused). Warm, it allocates nothing but
// the ids array the port receives (`ListSelection.extend`'s slice). The tree's DOM is stand-ins: a DOM's attribute
// reads and focus are the browser's, not this code's.

import { quickCase } from '@molstar/test-harness/quick';
import { expect, it } from 'vitest';
import { createRoot, DomHost, TreeNavigation } from '../../../dom/index.js';
import { ListSelection, type SelectionPort } from '../../../selection/list-selection.js';

const N = 1_000;
/** An array of `n` keys as V8 makes it on a 64-bit Node (its object's 32 bytes, its elements' header, a slot a key). */
const arrayBytes = (n: number) => 32 + 16 + 8 * n;

/** A stand-in element: what the navigation reads and writes on a tree and a row. */
function element(key?: string) {
  const listeners: { type: string; fn: (e: unknown) => void; capture: boolean }[] = [];
  const el = {
    tabIndex: -1,
    dataset: key === undefined ? {} : { treeKey: key },
    focused: 0,
    listeners,
    addEventListener: (type: string, fn: (e: unknown) => void, o?: AddEventListenerOptions) =>
      listeners.push({ type, fn, capture: !!o?.capture }),
    removeEventListener: () => {},
    matches: (sel: string) => key !== undefined && sel === '[role="treeitem"]',
    closest: () => el,
    querySelector: () => null,
    getAttribute: () => null,
    contains: () => false,
    // a row leaving (the tree disposed) asks where the focus is: nowhere here
    getRootNode: () => ({ activeElement: null }),
    focus: () => {
      el.focused++;
    },
  };
  return el;
}

it('Shift+↓ on a tree, its frame included', ({ task }) => {
  const keys = Array.from({ length: N }, (_, i) => `row ${i}`);
  const empty: ReadonlySet<string> = new Set();
  let sets = 0;
  let size = 0;
  const port: SelectionPort<string> = {
    // The selection's state is the app's: a stand-in that never changes.
    value: { value: empty } as SelectionPort<string>['value'],
    set: (ids) => {
      sets++;
      size = ids.length;
    },
    clear: () => {},
  };
  const selection = new ListSelection({ port, rows: () => keys });
  // The frame run by hand: the page's one tick, asked for by the navigation's move.
  let tick: ((t: number) => void) | undefined;
  const host = DomHost.requestAnimationFrame;
  DomHost.requestAnimationFrame = (f) => {
    tick = f;
    return 1;
  };
  const tree = element();
  const rows = keys.map((k) => element(k));
  const dispose = createRoot((dispose) => {
    const nav = new TreeNavigation<string>({
      rows: () => keys,
      key: (k) => k,
      level: () => 1,
      scrollTo: () => {},
      inFrame: true,
      extend: (from, to) => selection.extendFrom(from, to),
    });
    nav.tree(tree as unknown as HTMLElement);
    for (let i = 0; i < N; i++) nav.row(keys[i])(rows[i] as unknown as HTMLElement);
    return dispose;
  });
  const capture = tree.listeners.find((l) => l.type === 'keydown' && l.capture)!.fn;
  const bubble = tree.listeners.find((l) => l.type === 'keydown' && !l.capture)!.fn;
  // One key event, sent again each step (its target the focused row).
  const e = {
    key: 'ArrowDown',
    shiftKey: true,
    altKey: false,
    ctrlKey: false,
    metaKey: false,
    target: rows[0] as unknown,
    currentTarget: tree,
    defaultPrevented: false,
    preventDefault() {
      e.defaultPrevented = true;
    },
  };
  selection.click(keys[0]);
  sets = 0;
  // Down from the anchor and back up: the range two keys, then one.
  const step = (i: number) => {
    const at = i & 1;
    e.key = at ? 'ArrowUp' : 'ArrowDown';
    e.target = rows[at];
    // a new key each step (a key taken is left: `defaultPrevented`)
    e.defaultPrevented = false;
    capture(e);
    bubble(e);
    tick?.(0);
  };
  step(0);
  expect(sets).toBe(1);
  expect(size).toBe(2);
  expect(rows[1].focused).toBe(1);
  expect(rows[1].tabIndex).toBe(0);
  step(1);
  expect(size).toBe(1);
  expect(rows[0].focused).toBe(1);
  const { r } = quickCase(task, 'tree: extend by Shift+↓, its frame', step, {
    warmSteps: 2_000,
    steps: 1_000,
    maxWarmSteps: 20_000,
  });
  // the ids arrays the port receives, a step's mean (60 B); nothing else: the key and its frame 0 B
  expect(r.bytesPerStep).toBeLessThanOrEqual((arrayBytes(2) + arrayBytes(1)) / 2 + 1);
  dispose();
  DomHost.requestAnimationFrame = host;
});
