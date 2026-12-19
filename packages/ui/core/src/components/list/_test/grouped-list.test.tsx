/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import path from 'node:path';
import { derive } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { applyGeneratedSheet } from '../../../testing/sheet.js';
import { GroupedList } from '../grouped-list.js';
import { click, mountList } from './mount.js';

// The grouped list (list §1): groups under heads (a label, a count, a fold chevron), open by default and folding; rows
// that open a body in place, one at a time unless `openMany`.

/** A Web Animation that plays until finished by hand. */
class FakeAnimation {
  static all: FakeAnimation[] = [];
  reversed = false;
  cancelled = false;
  readonly finished: Promise<FakeAnimation>;
  #resolve!: () => void;
  constructor(
    readonly el: Element,
    readonly frames: Keyframe[],
  ) {
    this.finished = new Promise((r) => {
      this.#resolve = () => r(this);
    });
    FakeAnimation.all.push(this);
  }
  reverse() {
    this.reversed = !this.reversed;
  }
  cancel() {
    this.cancelled = true;
  }
  finish() {
    this.#resolve();
  }
}

const animate = vi.fn(function (this: Element, frames: Keyframe[]) {
  return new FakeAnimation(this, frames) as unknown as Animation;
});

afterEach(() => {
  document.body.innerHTML = '';
  delete (Element.prototype as Partial<Element>).animate;
  animate.mockClear();
  FakeAnimation.all = [];
});

describe('GroupedList', () => {
  it('draws a head per group (its label, its count, a chevron) and its rows under it, open by default', () => {
    const t = mountList({ a: 2, b: 3 });
    expect(t.shown()).toEqual(['g:a', 'r:a0', 'r:a1', 'g:b', 'r:b0', 'r:b1', 'r:b2']);
    const head = t.head('a')!;
    expect(head.getAttribute('role')).toBe('treeitem');
    expect(head.getAttribute('aria-level')).toBe('1');
    expect(head.getAttribute('aria-expanded')).toBe('true');
    expect(head.textContent).toBe('Group a2');
    expect(head.querySelector('[data-tree-toggle] svg, [data-tree-toggle] [class*="icon"]')).not.toBeNull();
    expect(t.item('a0')!.getAttribute('aria-level')).toBe('2');
    t.dispose();
  });

  it('a head shows the count it is given (a filter of a larger whole)', () => {
    const t = mountList({});
    t.groups.set([{ key: 'x', label: 'Hits', rows: [{ id: 'x0' }], count: 12 }]);
    flush();
    expect(t.head('x')!.textContent).toBe('Hits12');
    t.dispose();
  });

  it('a press on a head folds its group and opens it again', () => {
    const t = mountList({ a: 2, b: 1 });
    click(t.head('a'));
    expect(t.head('a')!.getAttribute('aria-expanded')).toBe('false');
    expect(t.shown()).toEqual(['g:a', 'g:b', 'r:b0']);
    click(t.head('a'));
    expect(t.head('a')!.getAttribute('aria-expanded')).toBe('true');
    expect(t.shown()).toEqual(['g:a', 'r:a0', 'r:a1', 'g:b', 'r:b0']);
    t.dispose();
  });

  it('the folds are the host’s when it gives them', () => {
    const folded = state<ReadonlySet<string>>(new Set(['b']));
    const t = mountList({ a: 1, b: 1 }, { folded });
    expect(t.shown()).toEqual(['g:a', 'r:a0', 'g:b']);
    click(t.head('a'));
    expect([...folded.value].sort()).toEqual(['a', 'b']);
    t.dispose();
  });

  it('a row opens its body in place, under it; one open at a time', () => {
    const t = mountList({ a: 3 }, { detail: (r) => <p>About {derive(r, (x) => x.id)}</p> });
    const row = t.item('a1')!;
    expect(row.getAttribute('aria-expanded')).toBe('false');
    click(row.querySelector('[data-tree-toggle]'));
    expect(row.getAttribute('aria-expanded')).toBe('true');
    expect(t.detail('a1')!.textContent).toBe('About a1');
    // under its row, in the DOM's order too
    const order = [...t.list.querySelectorAll<HTMLElement>('[data-entry^="r:"], [data-entry^="d:"]')].map(
      (el) => el.dataset.entry,
    );
    expect(order).toEqual(['r:a0', 'r:a1', 'd:a1', 'r:a2']);
    click(t.item('a2')!.querySelector('[data-tree-toggle]'));
    expect(t.detail('a1')).toBeNull();
    expect(t.detail('a2')).not.toBeNull();
    // the press on the chevron opened, it did not press the row
    click(t.item('a2')!.querySelector('[data-tree-toggle]'));
    expect(t.detail('a2')).toBeNull();
    t.dispose();
  });

  it('a chevron turns by its own row’s aria-expanded: down while open, to the side while closed, whatever holds the list', () => {
    const remove = applyGeneratedSheet(path.resolve(import.meta.dirname, '../_generated/grouped-list.module.css.ts'));
    try {
      const t = mountList({ a: 2 }, { detail: (r) => r.value.id });
      const turn = (el: HTMLElement) => getComputedStyle(el.querySelector('[data-tree-toggle] > svg')!).transform;
      const closed = 'rotate(-90deg)';
      expect([turn(t.head('a')!), turn(t.item('a0')!), turn(t.item('a1')!)]).toEqual(['none', closed, closed]);
      click(t.item('a0')!.querySelector('[data-tree-toggle]'));
      expect(t.item('a0')!.getAttribute('aria-expanded')).toBe('true');
      expect([turn(t.item('a0')!), turn(t.item('a1')!)]).toEqual(['none', closed]);
      // an element around the list that says it is closed (a disclosure holding it) turns no open row's chevron
      t.list.closest('body > *')!.setAttribute('aria-expanded', 'false');
      expect([turn(t.head('a')!), turn(t.item('a0')!), turn(t.item('a1')!)]).toEqual(['none', 'none', closed]);
      click(t.head('a'));
      expect(turn(t.head('a')!)).toBe(closed);
      t.dispose();
    } finally {
      remove();
    }
  });

  it('openMany keeps every opened row open', () => {
    const t = mountList({ a: 3 }, { detail: (r) => r.value.id, openMany: true });
    click(t.item('a0')!.querySelector('[data-tree-toggle]'));
    click(t.item('a2')!.querySelector('[data-tree-toggle]'));
    expect(t.detail('a0')).not.toBeNull();
    expect(t.detail('a2')).not.toBeNull();
    t.dispose();
  });

  it('a row that does not open has no chevron and no aria-expanded', () => {
    const t = mountList({ a: 2 }, { detail: (r) => r.value.id, opens: (r) => r.id === 'a0' });
    expect(t.item('a0')!.getAttribute('aria-expanded')).toBe('false');
    expect(t.item('a1')!.hasAttribute('aria-expanded')).toBe(false);
    expect(t.item('a1')!.querySelector('[data-tree-toggle]')).toBeNull();
    t.dispose();
  });

  it('a row keeps its element while its group folds and opens around other groups', () => {
    const t = mountList({ a: 1, b: 1 });
    const b0 = t.item('b0');
    click(t.head('a'));
    click(t.head('a'));
    expect(t.item('b0')).toBe(b0);
    t.dispose();
  });

  it('a fold pressed plays: the rows come out from under the head, the groups below move with them', async () => {
    Element.prototype.animate = animate as unknown as Element['animate'];
    const t = mountList({ a: 3, b: 1 }, { folded: state<ReadonlySet<string>>(new Set(['a'])) });
    expect(animate).not.toHaveBeenCalled();
    click(t.head('a'));
    // the block of three rows (72 px) from under the head; group b's box the same distance, from where it was
    const [rows, below] = FakeAnimation.all;
    expect(rows.el.contains(t.item('a0'))).toBe(true);
    expect(rows.frames).toEqual([{ translate: '0 -72px' }, { translate: '0 0' }]);
    expect(below.el.contains(t.head('b'))).toBe(true);
    expect(below.frames).toEqual([{ translate: '0 -72px' }, { translate: '0 0' }]);
    rows.finish();
    await rows.finished;
    expect(rows.cancelled).toBe(true);
    t.dispose();
  });

  it('closing keeps the rows until the fold ends; toggled back mid-way, it plays back', async () => {
    Element.prototype.animate = animate as unknown as Element['animate'];
    const t = mountList({ a: 3, b: 1 });
    click(t.head('a'));
    const [rows, below] = FakeAnimation.all;
    expect(rows.frames).toEqual([{ translate: '0 0' }, { translate: '0 -72px' }]);
    expect(below.frames).toEqual([{ translate: '0 72px' }, { translate: '0 0' }]);
    // the rows stay while they go back under the head
    expect(t.item('a0')).not.toBeNull();
    click(t.head('a'));
    expect(rows.reversed).toBe(true);
    expect(FakeAnimation.all).toHaveLength(2);
    rows.finish();
    await rows.finished;
    expect(t.shown()).toEqual(['g:a', 'r:a0', 'r:a1', 'r:a2', 'g:b', 'r:b0']);
    // closed again and ended: the rows leave
    click(t.head('a'));
    const closing = FakeAnimation.all[2];
    closing.finish();
    await closing.finished;
    expect(t.shown()).toEqual(['g:a', 'g:b', 'r:b0']);
    t.dispose();
  });

  it('a change of the groups that is not a fold pressed is instant', () => {
    Element.prototype.animate = animate as unknown as Element['animate'];
    const t = mountList({ a: 3 });
    t.groups.set([{ key: 'a', label: 'A', rows: [{ id: 'x' }] }]);
    flush();
    expect(animate).not.toHaveBeenCalled();
    t.dispose();
  });
});

describe('GroupedList body', () => {
  it('keeps a body while its row’s key stays: a new record updates it, its field, value and focus stay', () => {
    interface Note {
      readonly id: string;
      readonly text: string;
    }
    const groups = state<readonly { key: string; label: string; rows: readonly Note[] }[]>([
      {
        key: 'a',
        label: 'A',
        rows: [
          { id: 'n0', text: '' },
          { id: 'n1', text: '' },
        ],
      },
    ]);
    const write = (id: string, text: string) =>
      groups.set([{ ...groups.value[0], rows: groups.value[0].rows.map((n) => (n.id === id ? { id, text } : n)) }]);
    const container = document.createElement('div');
    document.body.append(container);
    const dispose = render(
      () => (
        <GroupedList
          groups={groups}
          rowKey={(n) => n.id}
          render={(n) => ({ label: n.text || n.id })}
          opened={state<ReadonlySet<string>>(new Set(['n0']))}
          detail={(n) => (
            <div>
              <input
                aria-label="Text"
                value={derive(n, (x) => x.text)}
                onInput={(e: Event) => write(n.value.id, (e.target as HTMLInputElement).value)}
              />
              <span data-echo="">{derive(n, (x) => x.text)}</span>
            </div>
          )}
        />
      ),
      container,
    );
    flush();
    const input = container.querySelector('input')!;
    input.focus();
    input.value = 'hello';
    input.dispatchEvent(new Event('input', { bubbles: true }));
    flush();
    // the app made a new record: the same field, its value and the focus stay; the body shows the new record
    expect(container.querySelector('input')).toBe(input);
    expect(input.value).toBe('hello');
    expect(document.activeElement).toBe(input);
    expect(container.querySelector('[data-echo]')!.textContent).toBe('hello');
    dispose();
  });
});
