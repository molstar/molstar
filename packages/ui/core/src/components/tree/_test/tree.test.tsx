/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { derive } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, onTestFinished, vi } from 'vitest';
import { DomHost, flush, render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { flattenTree, keepRows } from '../../virtual-list/virtual-list.js';
import { foldOf } from '../fold.js';
import type { MenuAt } from '../../context-menu/context-menu.js';
import { RowMore } from '../../view/row-more.js';
import { selectionOfOne, Tree, type TreeProps } from '../tree.js';

// The tree (tree §1–§3): the chevron is the row's toggle and never picks it; `aria-expanded` follows the host; only a
// fold the person asked for plays, from rows made before it starts, and a fold toggled back mid-way ends as the list is.

interface N {
  readonly id: string;
  readonly kids?: readonly N[];
}

interface Row {
  readonly id: string;
  readonly depth: number;
  readonly kids: boolean;
  /** The search it was made for: a filter makes every row anew (as a place among siblings would). */
  readonly q: string;
}

const tree: readonly N[] = [
  { id: 'a', kids: [{ id: 'a1' }, { id: 'a2' }, { id: 'a3' }] },
  { id: 'b', kids: [{ id: 'b1' }] },
  { id: 'c' },
];

/** A fake Web Animation: it plays until `finish()`, `reverse()` flips it, `cancel()` drops it. */
class FakeAnimation {
  static all: FakeAnimation[] = [];
  reversed = false;
  cancelled = false;
  #resolve!: () => void;
  readonly finished: Promise<FakeAnimation>;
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

function mount(options: { open?: string[]; motion?: boolean; extra?: Partial<TreeProps<Row>> } = {}) {
  if (options.motion) Element.prototype.animate = animate as unknown as Element['animate'];
  const expanded = state<ReadonlySet<string>>(new Set(options.open ?? []));
  const query = state('');
  const picked = state<string | undefined>(undefined);
  const keep = keepRows<Row>(
    (r) => r.id,
    (a, b) => a.depth === b.depth && a.kids === b.kids && a.q === b.q,
  );
  const rows = derive([expanded, query], (open, q) => {
    const flat = flattenTree(
      tree,
      (n) => n.kids,
      (n) => open.has(n.id),
    ).map((f) => ({ id: f.node.id, depth: f.depth, kids: !!f.node.kids, q }));
    return keep(q ? flat.filter((r) => r.id.includes(q)) : flat);
  });
  const toggled: [string, boolean][] = [];
  const container = document.createElement('div');
  document.body.append(container);
  const dispose = render(
    () => (
      <Tree
        rows={rows}
        rowKey={(r) => r.id}
        level={(r) => r.depth}
        expandable={(r) => r.kids}
        expanded={expanded}
        onToggle={(r, open) => {
          toggled.push([r.id, open]);
          const next = new Set(expanded.value);
          if (open) next.add(r.id);
          else next.delete(r.id);
          expanded.set(next);
        }}
        selection={selectionOfOne(picked, {
          rows: () => rows.value.map((r) => r.id),
          pick: (k) => picked.set(k),
          unpick: () => picked.set(undefined),
        })}
        onPick={(r) => picked.set(r.id)}
        render={(r) => ({ label: r.id, icon: 'box' })}
        aria-label="Test tree"
        {...options.extra}
      />
    ),
    container,
  );
  flush();
  const item = (id: string) => container.querySelector<HTMLElement>(`[data-tree-key="${id}"] [role="treeitem"]`);
  const shown = () => [...container.querySelectorAll<HTMLElement>('[data-tree-key]')].map((el) => el.dataset.treeKey);
  const press = (id: string) => {
    item(id)!.querySelector<HTMLElement>('[data-tree-toggle]')!.click();
    flush();
  };
  return { container, expanded, query, picked, toggled, item, shown, press, dispose };
}

describe('foldOf', () => {
  const k = (r: { id: string }) => r.id;
  const l = (r: { d: number }) => r.d;
  const rows = (s: string) =>
    s.split(' ').map((t) => ({ id: t.replace(/\./g, ''), d: t.length - t.replace(/\./g, '').length }));
  it('reads one node opened or closed as a block under it', () => {
    expect(foldOf(rows('a b c'), rows('a .a1 .a2 b c'), 'a', k, l)).toEqual({ at: 0, count: 2, open: true });
    expect(foldOf(rows('a .a1 .a2 b c'), rows('a b c'), 'a', k, l)).toEqual({ at: 0, count: 2, open: false });
    expect(foldOf(rows('a b'), rows('a b .b1'), 'b', k, l)).toEqual({ at: 1, count: 1, open: true });
  });
  it('reads anything else as no fold', () => {
    // Rows of another node, a filter, two nodes opened at once (an expand-all).
    expect(foldOf(rows('a b c'), rows('a .a1 .a2 b c'), 'b', k, l)).toBeUndefined();
    expect(foldOf(rows('a b c'), rows('a c'), 'a', k, l)).toBeUndefined();
    expect(foldOf(rows('a b c'), rows('a .a1 b .b1 c'), 'a', k, l)).toBeUndefined();
    expect(foldOf(rows('a b'), rows('a b'), 'a', k, l)).toBeUndefined();
  });
});

describe('Tree', () => {
  it('draws one chevron per opening row, turned by aria-expanded; a leaf keeps its icon', () => {
    const t = mount();
    expect(t.shown()).toEqual(['a', 'b', 'c']);
    expect(t.item('a')!.getAttribute('aria-expanded')).toBe('false');
    expect(t.item('a')!.querySelectorAll('[data-tree-toggle] svg')).toHaveLength(1);
    expect(t.item('c')!.hasAttribute('aria-expanded')).toBe(false);
    expect(t.item('c')!.querySelector('[data-tree-toggle]')).toBeNull();
    expect(t.item('a')!.getAttribute('aria-level')).toBe('1');
    t.dispose();
  });

  it('a press on the chevron toggles without picking; the same element turns, aria-expanded follows', () => {
    const t = mount();
    const a = t.item('a')!;
    const chevron = a.querySelector('[data-tree-toggle] svg');
    t.press('a');
    expect(t.toggled).toEqual([['a', true]]);
    expect(t.picked.value).toBeUndefined();
    expect(t.item('a')).toBe(a);
    expect(a.querySelector('[data-tree-toggle] svg')).toBe(chevron);
    expect(a.getAttribute('aria-expanded')).toBe('true');
    expect(t.shown()).toEqual(['a', 'a1', 'a2', 'a3', 'b', 'c']);
    expect(t.item('a2')!.getAttribute('aria-level')).toBe('2');
    t.press('a');
    expect(a.getAttribute('aria-expanded')).toBe('false');
    expect(t.shown()).toEqual(['a', 'b', 'c']);
    // A click on the row picks it.
    a.click();
    expect(t.picked.value).toBe('a');
    expect(a.getAttribute('aria-selected')).toBe('true');
    t.dispose();
  });

  it('plays nothing on a first render, a filter or a change it was not asked for', () => {
    const t = mount({ motion: true, open: ['a'] });
    expect(t.shown()).toEqual(['a', 'a1', 'a2', 'a3', 'b', 'c']);
    t.query.set('a');
    flush();
    // Every row made anew: the old ones gone, the new ones in screen order.
    expect(t.shown()).toEqual(['a', 'a1', 'a2', 'a3']);
    t.query.set('2');
    flush();
    expect(t.shown()).toEqual(['a2']);
    t.query.set('');
    t.expanded.set(new Set(['a', 'b']));
    flush();
    expect(t.shown()).toContain('b1');
    expect(animate).not.toHaveBeenCalled();
    expect(t.container.querySelector('[data-tree-key] [data-tree-key]')).toBeNull();
    t.dispose();
  });

  it('opening: the block is made before it plays, in one clip, and the rows below move with it', async () => {
    const t = mount({ motion: true });
    t.press('a');
    // Every row of the block is in the DOM from the first frame (nothing stands in for one).
    expect(t.shown()).toEqual(expect.arrayContaining(['a1', 'a2', 'a3', 'b', 'c']));
    const block = t.item('a1')!.closest('[data-tree-key]')!.parentElement!;
    expect(block).toBe(t.item('a3')!.closest('[data-tree-key]')!.parentElement);
    expect(block.parentElement!.style.height).toBe('72px');
    // One animation for the block, one per row below, the same move.
    const targets = FakeAnimation.all.map((a) => a.el);
    expect(targets[0]).toBe(block);
    expect(FakeAnimation.all[0].frames).toEqual([{ translate: '0 -72px' }, { translate: '0 0' }]);
    expect(FakeAnimation.all.slice(1).map((a) => (a.el as HTMLElement).dataset.treeKey)).toEqual(['b', 'c']);
    for (const a of FakeAnimation.all.slice(1)) expect(a.frames[0]).toEqual({ translate: '0 -72px' });
    FakeAnimation.all[0].finish();
    await new Promise((r) => setTimeout(r, 0));
    expect(FakeAnimation.all.every((a) => a.cancelled)).toBe(true);
    // Laid out as a list again: no clip left, the block's rows among the others.
    expect(t.item('a1')!.closest('[data-tree-key]')!.parentElement).toBe(
      t.item('a')!.closest('[data-tree-key]')!.parentElement,
    );
    expect(t.shown()).toEqual(['a', 'a1', 'a2', 'a3', 'b', 'c']);
    t.dispose();
  });

  it('closing keeps the rows until the block has played back, then removes them', async () => {
    const t = mount({ motion: true, open: ['a'] });
    t.press('a');
    expect(t.item('a')!.getAttribute('aria-expanded')).toBe('false');
    expect(t.shown()).toEqual(expect.arrayContaining(['a1', 'a2', 'a3']));
    expect(FakeAnimation.all[0].frames).toEqual([{ translate: '0 0' }, { translate: '0 -72px' }]);
    FakeAnimation.all[0].finish();
    await new Promise((r) => setTimeout(r, 0));
    expect(t.shown()).toEqual(['a', 'b', 'c']);
    t.dispose();
  });

  it('toggled back mid-fold, it plays back from where it is and ends closed', async () => {
    const t = mount({ motion: true });
    t.press('a');
    const opening = [...FakeAnimation.all];
    t.press('a');
    // The same animations reversed: no second fold, no jump.
    expect(FakeAnimation.all).toHaveLength(opening.length);
    expect(opening.every((a) => a.reversed)).toBe(true);
    expect(t.item('a')!.getAttribute('aria-expanded')).toBe('false');
    opening[0].finish();
    await new Promise((r) => setTimeout(r, 0));
    expect(t.shown()).toEqual(['a', 'b', 'c']);
    expect(t.container.querySelector('[data-tree-key] ~ div:not([data-tree-key])')).toBeNull();
    // And a toggle of another node mid-fold ends the first at once (its final state), then plays its own.
    t.press('a');
    t.press('b');
    expect(t.shown()).toEqual(expect.arrayContaining(['a1', 'a2', 'a3', 'b1']));
    expect(t.expanded.value).toEqual(new Set(['a', 'b']));
    t.dispose();
  });

  it('a focused row keeps the focus as a closing fold moves it into its clip and, toggled back, out again', async () => {
    const t = mount({ motion: true, open: ['a'] });
    t.item('a2')!.focus();
    // Chrome blurs a focused element it moves (a `blur`, a `focusout` with no related target, the focus to the page):
    // as it does here, on every move of a node holding the focus
    const insert = Node.prototype.insertBefore;
    const append = Element.prototype.append;
    const blurIfFocused = (n: unknown) => {
      const a = document.activeElement;
      if (n instanceof Node && a instanceof HTMLElement && a !== document.body && n.contains(a)) a.blur();
    };
    Node.prototype.insertBefore = function <T extends Node>(this: Node, n: T, ref: Node | null): T {
      blurIfFocused(n);
      return insert.call(this, n, ref) as T;
    };
    Element.prototype.append = function (this: Element, ...ns: (Node | string)[]) {
      for (const n of ns) blurIfFocused(n);
      return append.apply(this, ns);
    };
    onTestFinished(() => {
      Node.prototype.insertBefore = insert;
      Element.prototype.append = append;
    });
    t.press('a');
    const row = t.item('a2')!.closest<HTMLElement>('[data-tree-key]')!;
    const content = t.item('a')!.closest('[data-tree-key]')!.parentElement;
    // in the closing fold's clip, the focus kept
    expect(row.parentElement).not.toBe(content);
    expect(document.activeElement).toBe(t.item('a2'));
    // toggled back mid-fold: when it ends, the rows go back among the others, the focus kept (dom §7)
    t.press('a');
    FakeAnimation.all[0].finish();
    await new Promise((r) => setTimeout(r, 0));
    expect(t.shown()).toEqual(['a', 'a1', 'a2', 'a3', 'b', 'c']);
    expect(t.item('a2')!.closest('[data-tree-key]')!.parentElement).toBe(content);
    expect(document.activeElement).toBe(t.item('a2'));
    // a key from there moves on from the kept row
    t.item('a2')!.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowDown', bubbles: true, cancelable: true }));
    flush();
    await new Promise((r) => setTimeout(r, 50));
    expect(document.activeElement?.closest<HTMLElement>('[data-tree-key]')?.dataset.treeKey).toBe('a3');
    t.dispose();
  });

  it('without Web Animations, a fold is instant', () => {
    const t = mount();
    t.press('a');
    expect(t.item('a1')!.closest('[data-tree-key]')!.parentElement).toBe(
      t.item('a')!.closest('[data-tree-key]')!.parentElement,
    );
    t.dispose();
  });
});

// tree §2: a link row (a pager over the tree's own rows, never data): marked, drawn in the action's color, still a row
describe('an empty row (tree §2)', () => {
  const extra = { expandable: (r: Row) => (r.id === 'c' ? ('empty' as const) : r.kids) };
  const key = (el: HTMLElement, k: string) => {
    el.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true }));
    flush();
  };

  it('keeps the chevron’s slot on its siblings’ column, dimmed', () => {
    const t = mount({ extra });
    const c = t.item('c')!;
    const slot = c.querySelector<HTMLElement>('[data-tree-empty]')!;
    expect(slot.querySelector('.msui-tree-chevron')).not.toBeNull();
    // the label stays on the opening rows' column: the slot is the same element class as theirs
    expect(slot.className).toBe(t.item('a')!.querySelector('[data-tree-toggle]')!.className);
    t.dispose();
  });

  it('opens and closes as any group: Right and Left, aria-expanded, onToggle; it holds nothing', () => {
    const t = mount({ extra });
    const c = t.item('c')!;
    expect(c.getAttribute('aria-expanded')).toBe('false');
    c.focus();
    key(c, 'ArrowRight');
    expect(t.toggled).toEqual([['c', true]]);
    expect(t.item('c')!.getAttribute('aria-expanded')).toBe('true');
    // open, it holds nothing: Right again goes nowhere, Left closes it
    key(t.item('c')!, 'ArrowRight');
    expect(t.toggled).toEqual([['c', true]]);
    expect(document.activeElement).toBe(t.item('c'));
    key(t.item('c')!, 'ArrowLeft');
    expect(t.toggled).toEqual([
      ['c', true],
      ['c', false],
    ]);
    expect(t.item('c')!.getAttribute('aria-expanded')).toBe('false');
    // a press on its chevron opens it, without picking the row
    t.press('c');
    expect(t.item('c')!.getAttribute('aria-expanded')).toBe('true');
    expect(t.picked.value).toBeUndefined();
    t.dispose();
  });

  it('without `expanded` it stays inert: no aria-expanded, no toggle for a press or Right', () => {
    const t = mount({ extra: { ...extra, expanded: undefined } });
    const c = t.item('c')!;
    const slot = c.querySelector<HTMLElement>('[data-tree-empty]')!;
    expect(slot).not.toBeNull();
    expect(c.hasAttribute('aria-expanded')).toBe(false);
    expect(c.querySelector('[data-tree-toggle]')).toBeNull();
    slot.click();
    c.focus();
    key(c, 'ArrowRight');
    expect(t.toggled).toEqual([]);
    t.dispose();
  });

  it('open, the next ↓ goes to the row after it', () => {
    // a key's move lands in the next frame (tree §1): frames run by hand
    const frames: FrameRequestCallback[] = [];
    const host = DomHost.requestAnimationFrame;
    DomHost.requestAnimationFrame = (f) => void frames.push(f);
    onTestFinished(() => {
      DomHost.requestAnimationFrame = host;
    });
    const row = (id: string): Row => ({ id, depth: 0, kids: false, q: '' });
    const t = mount({
      extra: { rows: state<readonly Row[]>([row('e'), row('f')]), expandable: (r) => (r.id === 'e' ? 'empty' : false) },
    });
    const e = t.item('e')!;
    e.focus();
    key(e, 'ArrowRight');
    expect(t.toggled).toEqual([['e', true]]);
    expect(t.item('e')!.getAttribute('aria-expanded')).toBe('true');
    key(t.item('e')!, 'ArrowDown');
    for (const f of frames.splice(0)) f(0);
    flush();
    expect(document.activeElement).toBe(t.item('f'));
    t.dispose();
  });
});

describe('a link row', () => {
  it('marked `data-link`, in the accent, underlined on hover; a click still picks it (the host acts)', () => {
    const t = mount({
      extra: { render: (r) => ({ label: r.id, ...(r.id === 'c' ? { link: true } : { icon: 'box' }) }) },
    });
    expect(t.item('c')!.hasAttribute('data-link')).toBe(true);
    expect(t.item('b')!.hasAttribute('data-link')).toBe(false);
    t.item('c')!.click();
    flush();
    expect(t.picked.value).toBe('c');
    t.dispose();
    const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/tree.module.css.ts'), 'utf8');
    const at = css.slice(css.indexOf('&[data-link]'));
    expect(at.slice(0, at.indexOf('}'))).toContain('color: var(--msui-accent)');
    // a pointer as on the footer's action; underlined on hover and on a key's focus alike
    expect(at.slice(0, at.indexOf('}'))).toContain('cursor: pointer');
    const hover = css.slice(css.indexOf('&[data-link]:hover'));
    expect(hover.slice(0, hover.indexOf('{'))).toContain('&[data-link]:focus-visible');
    expect(hover.slice(0, hover.indexOf('}'))).toContain('text-decoration: underline');
  });
});

// a tree in a part that fits its content (shell §3.1): its rows' height, not a zero basis (Scene's tree was clipped away)
describe('a tree in a fit part (Scene’s) and in a fill part (the State tree’s)', () => {
  const css = readFileSync(path.resolve(import.meta.dirname, '../_generated/tree.module.css.ts'), 'utf8');
  const rule = (selector: string) => {
    const at = css.slice(css.indexOf(selector));
    return at.slice(0, at.indexOf('}'));
  };
  it('in a fit part: its rows’ height (an auto basis), shrinking to scroll, at least five rows', () => {
    expect(rule('[data-view-part="fit"] > .msui-tree-tree')).toMatch(/flex: 0 (1 )?auto/);
    expect(rule('[data-view-part="fit"] > .msui-tree-tree')).toContain('min-height: calc(5 * var(--msui-row)');
    // and the part holds it (a short sheet shrank the part to nothing, the tree under the next part)
    expect(rule('[data-view-part="fit"]:has( > .msui-tree-tree)')).toContain('min-height: calc(5 * var(--msui-row)');
  });
  it('in either: a step of padding below its last row, on top of the rows’ height', () => {
    const content = rule('.msui-tree-content {');
    expect(content).toContain('padding-bottom: var(--msui-space-2)');
    expect(content).toContain('box-sizing: content-box');
  });
});

describe('a tree row’s keys and menu (Scene, the State tree)', () => {
  it('Space shows or hides a row with an eye, picks one without; Enter picks only (never opens), Shift+Enter adds; a right-click opens the row’s menu', () => {
    const shownOrHidden: string[] = [];
    const opened: string[] = [];
    const menus: [string, MenuAt | undefined][] = [];
    const t = mount({
      extra: {
        // a and b have an eye; c does not
        onShowHide: (r) => (r.id === 'c' ? false : void shownOrHidden.push(r.id)),
        onActivate: (r) => opened.push(r.id),
        onMenu: (r, at) => menus.push([r.id, at]),
        render: (r) => ({
          label: r.id,
          icon: 'box',
          trailing: <RowMore label={`More for ${r.id}`} open={() => menus.push([r.id, undefined])} />,
        }),
      },
    });
    const key = (id: string, k: string, init: KeyboardEventInit = {}) =>
      t.item(id)!.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true, ...init }));
    key('a', ' ');
    key('c', ' ');
    expect(shownOrHidden).toEqual(['a']);
    expect(t.picked.value).toBe('c');
    // Space is the eye here: Enter is the keyboard's pick, as a click, and opens nothing; Shift+Enter adds (Shift)
    key('b', 'Enter');
    expect(opened).toEqual([]);
    expect(t.picked.value).toBe('b');
    key('a', 'Enter', { shiftKey: true });
    expect(opened).toEqual([]);
    expect(t.picked.value).toBe('a');
    t.item('b')!.dispatchEvent(
      new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 5, clientY: 6 }),
    );
    key('b', 'F10', { shiftKey: true });
    // the row's "…": a menu button (it opens on the press), its press never picks the row
    const more = t.item('a')!.querySelector<HTMLElement>('[data-row-more] button')!;
    expect(more.getAttribute('aria-haspopup')).toBe('menu');
    more.click();
    expect(menus.map((m) => m[0])).toEqual(['b', 'b', 'a']);
    expect(menus[0][1]).toEqual({ x: 5, y: 6 });
    // by a key, by the row (under it, over it near the window's end), not at a point of it
    const by = menus[1][1] as { below: () => Element | undefined };
    expect(by.below()).toBe(t.item('b'));
    expect(t.picked.value).toBe('a');
    t.dispose();
  });
});

describe('a row made again for a new value (tree §1)', () => {
  it('keeps the focus on the same control of the new row, by its name', () => {
    const rows = state<readonly { id: string; on: boolean }[]>([
      { id: 'a', on: false },
      { id: 'b', on: false },
    ]);
    const container = document.createElement('div');
    document.body.append(container);
    const dispose = render(
      () => (
        <Tree
          rows={rows}
          rowKey={(r) => r.id}
          level={() => 0}
          render={(r) => ({
            label: r.id,
            trailing: <RowMore label={`More for ${r.id}`} open={() => {}} />,
          })}
          aria-label="Test tree"
        />
      ),
      container,
    );
    flush();
    const more = () => container.querySelector<HTMLButtonElement>('button[aria-label="More for b"]')!;
    const before = more();
    before.focus();
    rows.set([rows.value[0], { id: 'b', on: true }]);
    flush();
    expect(more()).not.toBe(before);
    expect(document.activeElement).toBe(more());
    dispose();
    container.remove();
  });
});

describe('a row on its way out (tree §2)', () => {
  it('takes no key and no pick until it is back; the arrows still pass over it', async () => {
    const removed = state(true);
    const activated: string[] = [];
    const t = mount({
      extra: {
        onActivate: (r) => void activated.push(r.id),
        render: (r) => ({ label: r.id, ...(r.id === 'b' ? { removed } : {}) }),
      },
    });
    const key = (id: string, k: string) =>
      t.item(id)!.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true }));
    t.item('b')!.focus();
    for (const k of ['Enter', ' ', 'Delete', 'ArrowRight']) key('b', k);
    t.item('b')!.click();
    flush();
    expect([t.picked.value, activated, t.toggled]).toEqual([undefined, [], []]);
    key('b', 'ArrowDown');
    await new Promise((r) => requestAnimationFrame(() => setTimeout(r)));
    expect(document.activeElement).toBe(t.item('c'));
    removed.set(false);
    flush();
    key('b', 'Enter');
    expect(activated).toEqual(['b']);
    t.dispose();
  });
});
