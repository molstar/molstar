/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { flushAnnouncements } from '../../../dom/announce.js';
import { DomHost, flush, getScope, render, type ViewScope } from '../../../dom/index.js';
import type { MenuItem } from '../../context-menu/context-menu.js';
import { ListSelection } from '../../selection/list-selection.js';
import { state } from '../../../state.js';
import { announcerRegion } from '../../../testing/announcer.js';
import { lostReleases, pointer, stubPointerCapture } from '../../../testing/gestures.js';
import { flattenTree } from '../../virtual-list/virtual-list.js';
import { classes } from '../_generated/tree.module.css.js';
import { Tree, type TreeDropWhere, type TreeMenuMore, type TreeMove, type TreeProps } from '../tree.js';

// Rows moved between rows of a tree (tree §5): a drag's marks, a refusal, one call to `move`, Escape.

beforeAll(stubPointerCapture);
const host = DomHost.requestAnimationFrame;
let frames: ((t: number) => void)[] = [];
/** Runs the frames asked for (a drag reads its target once a frame). */
const runFrames = () => {
  for (let i = 0; i < 10 && frames.length; i++) for (const f of frames.splice(0)) f(0);
  flush();
};
beforeEach(() => {
  frames = [];
  DomHost.requestAnimationFrame = (f) => {
    frames.push(f);
  };
});
/** A row's submenu rows, built now as its opening builds them. */
const rowsOf = (item: MenuItem): readonly MenuItem[] =>
  typeof item.items === 'function' ? item.items() : (item.items ?? []);

afterEach(() => {
  DomHost.requestAnimationFrame = host;
  vi.useRealTimers();
  document.body.innerHTML = '';
});

interface N {
  readonly id: string;
  readonly kids?: readonly N[];
}

interface Row {
  readonly id: string;
  readonly depth: number;
  readonly kids: boolean;
}

const Nodes: readonly N[] = [
  { id: 'a', kids: [{ id: 'a1' }, { id: 'a2' }] },
  { id: 'b' },
  { id: 'c', kids: [{ id: 'c1' }] },
  { id: 'd' },
];

/** Rows 24 px tall from y = 0 (jsdom lays nothing out: the content's box is stubbed). */
/** The nodes with `ids` taken out and put before, after or into `target` (a host's move). */
function moved(nodes: readonly N[], ids: readonly string[], target: string, where: TreeDropWhere): N[] {
  const taken: N[] = [];
  const take = (ns: readonly N[]): N[] =>
    ns.flatMap((n) => {
      if (ids.includes(n.id)) {
        taken.push(n);
        return [];
      }
      return [n.kids ? { ...n, kids: take(n.kids) } : n];
    });
  const put = (ns: readonly N[]): N[] =>
    ns.flatMap((n) => {
      const self = n.kids ? { ...n, kids: put(n.kids) } : n;
      if (n.id !== target) return [self];
      if (where === 'into') return [{ ...self, kids: [...taken, ...(self.kids ?? [])] }];
      return where === 'before' ? [...taken, self] : [self, ...taken];
    });
  return put(take(nodes));
}

function mount(extra: Partial<TreeProps<Row>> = {}, open: readonly string[] = ['a'], start: readonly N[] = Nodes) {
  const nodes = state<readonly N[]>(start);
  let scope: ViewScope | undefined;
  const expanded = state<ReadonlySet<string>>(new Set(open));
  const rows = derive([nodes, expanded], (ns, o) =>
    flattenTree(
      ns,
      (n) => n.kids,
      (n) => o.has(n.id),
    ).map((f) => ({ id: f.node.id, depth: f.depth, kids: !!f.node.kids })),
  );
  const selected = state<ReadonlySet<string>>(new Set());
  const selection = new ListSelection<string>({
    port: { value: selected, set: (k) => selected.set(new Set(k)), clear: () => selected.set(new Set()) },
    rows: () => rows.value.map((r) => r.id),
  });
  const container = document.createElement('div');
  document.body.append(container);
  const onToggle = vi.fn((r: Row, o: boolean) => {
    const next = new Set(expanded.value);
    if (o) next.add(r.id);
    else next.delete(r.id);
    expanded.set(next);
  });
  const renders = vi.fn();
  const dispose = render(() => {
    scope = getScope();
    return (
      <Tree
        rows={rows}
        rowKey={(r) => r.id}
        level={(r) => r.depth}
        expandable={(r) => r.kids}
        expanded={expanded}
        onToggle={onToggle}
        selection={selection}
        aria-label="Things"
        render={(r) => {
          renders(r.id);
          return { label: `Row ${r.id}` };
        }}
        {...extra}
      />
    );
  }, container);
  flush();
  const content = container.querySelector<HTMLElement>(`.${classes.content}`)!;
  content.getBoundingClientRect = () =>
    ({ top: 0, left: 0, right: 200, bottom: 24 * 10, width: 200, height: 240 }) as DOMRect;
  const wrapper = (id: string) => container.querySelector<HTMLElement>(`[data-tree-key="${id}"]`)!;
  const item = (id: string) => wrapper(id).querySelector<HTMLElement>('[role="treeitem"]')!;
  const press = (id: string, y: number) => {
    t0 = y;
    item(id).dispatchEvent(pointer('pointerdown', { x: 20, y }));
  };
  let t0 = 0;
  const moveTo = (y: number) => {
    document.dispatchEvent(pointer('pointermove', { x: 20, y }));
    runFrames();
  };
  const release = (y = t0) => {
    document.dispatchEvent(pointer('pointerup', { x: 20, y }));
    flush();
  };
  const marks = () =>
    [...container.querySelectorAll<HTMLElement>('[data-drop]')].map(
      (el) => `${el.dataset.treeKey}:${el.dataset.drop}${el.hasAttribute('data-drop-refused') ? ':refused' : ''}`,
    );
  return {
    scope: scope!,
    renders,
    container,
    content,
    nodes,
    expanded,
    selected,
    rows,
    onToggle,
    wrapper,
    item,
    press,
    moveTo,
    release,
    marks,
    dispose,
  };
}

describe('a tree without `move` (what stands)', () => {
  it('a press dragged across rows moves nothing and marks nothing; its click picks the row', () => {
    const t = mount();
    const a = t.item('a');
    a.dispatchEvent(pointer('pointerdown', { x: 10, y: 12 }));
    document.dispatchEvent(pointer('pointermove', { x: 10, y: 60 }));
    flush();
    expect(t.container.querySelector('[data-drop]')).toBeNull();
    document.dispatchEvent(pointer('pointerup', { x: 10, y: 60 }));
    a.dispatchEvent(new MouseEvent('click', { bubbles: true }));
    flush();
    expect([...t.selected.value]).toEqual(['a']);
    t.dispose();
  });
});

/** A move that records its calls and moves the host's nodes; `refuse` says why where it should not. */
function recorder(refuse: (target: string, where: TreeDropWhere) => string | undefined = () => undefined) {
  const calls: string[] = [];
  let apply: ((ids: string[], target: string, where: TreeDropWhere) => void) | undefined;
  const move: TreeMove<Row> = {
    can: (_rows, target, where) => refuse(target.id, where),
    move: (rows, target, where) => {
      calls.push(`${rows.map((r) => r.id).join(',')}→${where} ${target.id}`);
      apply?.(
        rows.map((r) => r.id),
        target.id,
        where,
      );
    },
  };
  return {
    calls,
    move,
    bind: (t: ReturnType<typeof mount>) => {
      apply = (ids, target, where) => t.nodes.set(moved(t.nodes.value, ids, target, where));
    },
  };
}

// rows: a 0, a1 24, a2 48, b 72, c 96 (folded, holds c1), d 120; each 24 px
describe('Tree’s move: a drag', () => {
  it('marks where the row would go (a line before or after, a box into), and a release is one call to `move`', () => {
    const r = recorder();
    const t = mount({ move: r.move });
    t.press('b', 80);
    t.moveTo(82);
    // within the click slop: no drag yet
    expect(t.marks()).toEqual([]);
    t.moveTo(5 * 24 + 18);
    expect(t.marks()).toEqual(['d:after']);
    expect(t.wrapper('b').hasAttribute('data-dragging')).toBe(true);
    t.moveTo(5 * 24 + 4);
    expect(t.marks()).toEqual(['d:before']);
    t.moveTo(4 * 24 + 12);
    expect(t.marks()).toEqual(['c:into']);
    t.release(4 * 24 + 12);
    expect(r.calls).toEqual(['b→into c']);
    expect(t.marks()).toEqual([]);
    expect(t.container.querySelector('[data-dragging]')).toBeNull();
    t.dispose();
  });

  it('a refused place: the mark struck, the reason in a tip at the pointer; its release moves nothing', () => {
    const r = recorder((target) => (target === 'd' ? 'Not beside the last one' : undefined));
    const t = mount({ move: r.move });
    t.press('b', 80);
    t.moveTo(5 * 24 + 18);
    expect(t.marks()).toEqual(['d:after:refused']);
    const tip = document.querySelector<HTMLElement>('[data-move-tip]')!;
    expect(tip.getAttribute('role')).toBe('tooltip');
    expect(tip.hidden).toBe(false);
    expect(tip.textContent).toBe('Not beside the last one');
    t.moveTo(4 * 24 + 4);
    expect(t.marks()).toEqual(['c:before']);
    expect(tip.hidden).toBe(true);
    t.moveTo(5 * 24 + 18);
    t.release(5 * 24 + 18);
    expect(r.calls).toEqual([]);
    expect(document.querySelector('[data-move-tip]')).toBeNull();
    t.dispose();
  });

  it('the reason’s tip stays in the window: past the pointer, before it at the window’s edge', () => {
    const r = recorder((target) => (target === 'd' ? 'Not beside the last one' : undefined));
    const t = mount({ move: r.move });
    vi.spyOn(HTMLElement.prototype, 'offsetWidth', 'get').mockReturnValue(200);
    vi.spyOn(HTMLElement.prototype, 'offsetHeight', 'get').mockReturnValue(20);
    t.press('b', 80);
    const at = () => document.querySelector<HTMLElement>('[data-move-tip]')!.style.transform;
    t.moveTo(5 * 24 + 18);
    const [x, y] = at()
      .match(/[\d.]+/g)!
      .map(Number);
    expect(y).toBe(5 * 24 + 18 + 16);
    expect(x).toBeGreaterThanOrEqual(12);
    vi.stubGlobal('innerHeight', 5 * 24 + 30);
    t.moveTo(5 * 24 + 17);
    // above the pointer, where the window ends under it
    expect(at()).toBe(`translate(${x}px, ${5 * 24 + 17 - 16 - 20}px)`);
    t.release(5 * 24 + 17);
    t.dispose();
  });

  it('Escape cancels: the marks go, the release after moves nothing, the selection keeps its members', () => {
    const r = recorder();
    const t = mount({ move: r.move });
    t.selected.set(new Set(['b']));
    t.press('b', 80);
    t.moveTo(5 * 24 + 18);
    expect(t.marks()).toEqual(['d:after']);
    t.item('b').dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    flush();
    expect(t.marks()).toEqual([]);
    expect([...t.selected.value]).toEqual(['b']);
    t.release(5 * 24 + 18);
    expect(r.calls).toEqual([]);
    t.dispose();
  });

  it('moves the selection’s shown rows when the pressed row is in it; never onto itself or under itself', () => {
    const r = recorder();
    const t = mount({ move: r.move });
    t.selected.set(new Set(['a', 'b']));
    t.press('b', 80);
    // over a1, under the moving a: no place
    t.moveTo(24 + 12);
    expect(t.marks()).toEqual([]);
    t.moveTo(5 * 24 + 18);
    expect(t.wrapper('a').hasAttribute('data-dragging')).toBe(true);
    t.release(5 * 24 + 18);
    expect(r.calls).toEqual(['a,b→after d']);
    t.dispose();
  });

  it('a folded row rested on for 600 ms opens', () => {
    vi.useFakeTimers();
    const r = recorder();
    const t = mount({ move: r.move });
    t.press('b', 80);
    t.moveTo(4 * 24 + 12);
    vi.advanceTimersByTime(599);
    expect(t.onToggle).not.toHaveBeenCalled();
    vi.advanceTimersByTime(1);
    expect(t.onToggle).toHaveBeenCalledTimes(1);
    expect(t.onToggle.mock.calls[0][0].id).toBe('c');
    expect(t.onToggle.mock.calls[0][1]).toBe(true);
    t.release(4 * 24 + 12);
    t.dispose();
  });

  it('the target is read from the row under the pointer each frame: an edge scrolls, and the rows under it change', () => {
    const r = recorder();
    const t = mount({ move: r.move });
    const viewport = t.content.parentElement!;
    let top = 0;
    Object.defineProperty(viewport, 'scrollTop', {
      configurable: true,
      get: () => top,
      set: (v: number) => {
        top = Math.max(0, Math.min(48, v));
      },
    });
    viewport.getBoundingClientRect = () =>
      ({ top: 0, bottom: 100, height: 100, left: 0, right: 200, width: 200 }) as DOMRect;
    // the content's box moves up with the scroll, as a browser's
    t.content.getBoundingClientRect = () =>
      ({ top: -top, left: 0, right: 200, bottom: 144 - top, width: 200, height: 144 }) as DOMRect;
    t.press('a1', 30);
    t.moveTo(96);
    expect(top).toBe(48);
    // y 96 on the content scrolled by 48 is 144: past the rows, after the last one (d)
    expect(t.marks()).toEqual(['d:after']);
    t.release(96);
    t.dispose();
  });

  it('lost releases leave no listener behind, and the next whole drag moves the row (dom §6)', () => {
    const r = recorder();
    const t = mount({ move: r.move });
    const res = lostReleases({
      target: () => t.item('b'),
      from: { x: 20, y: 80 },
      to: { x: 20, y: 5 * 24 + 18 },
      reset: () => {
        r.calls.length = 0;
      },
      worked: () => r.calls.length === 1 && r.calls[0] === 'b→after d' && t.marks().length === 0,
    });
    expect(res.grown).toBe(0);
    expect(res.worked).toBe(true);
    t.dispose();
  });

  it('a press on a row’s chevron starts no move', () => {
    const r = recorder();
    const t = mount({ move: r.move });
    const chevron = t.item('a').querySelector<HTMLElement>('[data-tree-toggle]')!;
    chevron.dispatchEvent(pointer('pointerdown', { x: 20, y: 10 }));
    document.dispatchEvent(pointer('pointermove', { x: 20, y: 130 }));
    runFrames();
    expect(t.marks()).toEqual([]);
    document.dispatchEvent(pointer('pointerup', { x: 20, y: 130 }));
    expect(r.calls).toEqual([]);
    t.dispose();
  });
});

describe('Tree’s move: the keyboard', () => {
  it('Alt+↓ and Alt+↑ move a row after and before a sibling; the focus stays on the moved row', async () => {
    const r = recorder();
    const t = mount({ move: r.move });
    r.bind(t);
    t.item('b').focus();
    t.item('b').dispatchEvent(
      new KeyboardEvent('keydown', { key: 'ArrowDown', altKey: true, bubbles: true, cancelable: true }),
    );
    flush();
    await Promise.resolve();
    expect(r.calls).toEqual(['b→after c']);
    expect(t.rows.value.map((x) => x.id)).toEqual(['a', 'a1', 'a2', 'c', 'b', 'd']);
    expect(document.activeElement).toBe(t.item('b'));
    t.item('b').dispatchEvent(
      new KeyboardEvent('keydown', { key: 'ArrowUp', altKey: true, bubbles: true, cancelable: true }),
    );
    flush();
    await Promise.resolve();
    expect(r.calls).toEqual(['b→after c', 'b→before c']);
    expect(document.activeElement).toBe(t.item('b'));
    // a first child's Alt+↑: no sibling above, nothing moves, the focus stays
    t.item('a1').focus();
    t.item('a1').dispatchEvent(
      new KeyboardEvent('keydown', { key: 'ArrowUp', altKey: true, bubbles: true, cancelable: true }),
    );
    flush();
    expect(r.calls).toHaveLength(2);
    expect(document.activeElement).toBe(t.item('a1'));
    t.dispose();
  });

  it('the row’s menu has Move to…: the rows `can` takes, `where` by its submenu; the focus follows the moved row', async () => {
    const r = recorder((target, where) => (where === 'into' && target !== 'c' ? 'A leaf holds nothing' : undefined));
    let more: TreeMenuMore | undefined;
    const t = mount({ move: r.move, onMenu: (_row, _at, _anchor, m) => (more = m) });
    r.bind(t);
    t.item('d').focus();
    t.item('d').dispatchEvent(
      new KeyboardEvent('keydown', { key: 'F10', shiftKey: true, bubbles: true, cancelable: true }),
    );
    const item = more!.move!;
    expect(item.label).toBe('Move to…');
    // built when its submenu opens
    expect(item.items).toBeTypeOf('function');
    const targets = rowsOf(item);
    expect(targets.map((x) => x.label)).toEqual(['Row a', 'Row a1', 'Row a2', 'Row b', 'Row c']);
    expect(rowsOf(targets.find((x) => x.label === 'Row c')!).map((x) => x.label)).toEqual(['Before', 'Into', 'After']);
    expect(rowsOf(targets.find((x) => x.label === 'Row b')!).map((x) => x.label)).toEqual(['Before', 'After']);
    rowsOf(targets.find((x) => x.label === 'Row a1')!).find((x) => x.label === 'Before')!.run!();
    flush();
    await Promise.resolve();
    expect(r.calls).toEqual(['d→before a1']);
    expect(t.rows.value.map((x) => x.id)).toEqual(['a', 'd', 'a1', 'a2', 'b', 'c']);
    expect(document.activeElement).toBe(t.item('d'));
    t.dispose();
  });

  it('Move to… greyed when no row takes it; no `more` without a move', () => {
    const r = recorder(() => 'Locked');
    let more: TreeMenuMore | undefined;
    const t = mount({ move: r.move, onMenu: (_row, _at, _anchor, m) => (more = m) });
    t.item('d').dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true }));
    const sub = rowsOf(more!.move!);
    expect(sub.map((x) => [x.label, x.reason])).toEqual([['No place to move to', 'No other row takes these rows']]);
    t.dispose();
    let none: TreeMenuMore | undefined = {};
    const u = mount({ onMenu: (_row, _at, _anchor, m) => (none = m) });
    u.item('d').dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true }));
    expect(none).toBeUndefined();
    u.dispose();
  });
});

// A keyboard move is said (tree §5): what moved, where, once the host's rows hold it; a refusal says its reason.
describe('Tree’s move: what a keyboard move says', () => {
  /** What the document's announcer said, its frame run now. */
  const said = () => {
    flushAnnouncements();
    return announcerRegion()?.textContent ?? '';
  };
  const alt = (el: HTMLElement, key: string) => {
    el.dispatchEvent(new KeyboardEvent('keydown', { key, altKey: true, bubbles: true, cancelable: true }));
    flush();
  };

  it('a refused Alt+↓ says the reason and moves nothing', async () => {
    const r = recorder(() => 'Locked');
    const t = mount({ move: r.move });
    r.bind(t);
    t.item('b').focus();
    alt(t.item('b'), 'ArrowDown');
    await Promise.resolve();
    expect(r.calls).toEqual([]);
    expect(said()).toBe('Locked');
    t.dispose();
  });

  it('Alt+↓ says what moved and where, once the host’s rows hold it', async () => {
    const r = recorder();
    const t = mount({ move: r.move });
    // the host sets its rows on its own clock: nothing is said before
    let land = () => {};
    r.move.move = (rows, target, where) => {
      r.calls.push(`${rows.map((x) => x.id).join(',')}→${where} ${target.id}`);
      land = () => t.nodes.set(moved(t.nodes.value, ['b'], target.id, where));
    };
    t.item('b').focus();
    alt(t.item('b'), 'ArrowDown');
    await Promise.resolve();
    expect(r.calls).toEqual(['b→after c']);
    expect(said()).toBe('');
    land();
    flush();
    await Promise.resolve();
    expect(said()).toBe('Moved Row b after Row c');
    expect(document.activeElement).toBe(t.item('b'));
    t.dispose();
  });

  it('a host that never applies the move: nothing said, no focus jump on a later unrelated rows change', async () => {
    const r = recorder();
    const t = mount({ move: r.move });
    // `can` allows; the host's `move` does nothing
    r.move.move = (rows, target, where) =>
      void r.calls.push(`${rows.map((x) => x.id).join(',')}→${where} ${target.id}`);
    t.item('b').focus();
    alt(t.item('b'), 'ArrowDown');
    await Promise.resolve();
    expect(r.calls).toEqual(['b→after c']);
    // another row opened within the second: the rows change, b where it was
    t.item('d').focus();
    t.expanded.set(new Set(['a', 'c']));
    flush();
    await Promise.resolve();
    expect(said()).toBe('');
    expect(document.activeElement).toBe(t.item('d'));
    t.dispose();
  });

  it('a Move to… pick of several rows says their count and the target; the words are `labels.moved`', async () => {
    const r = recorder();
    let more: TreeMenuMore | undefined;
    const t = mount({ move: r.move, onMenu: (_row, _at, _anchor, m) => (more = m) });
    r.bind(t);
    t.selected.set(new Set(['b', 'd']));
    flush();
    t.item('d').dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true }));
    const to = rowsOf(more!.move!).find((x) => x.label === 'Row a1')!;
    rowsOf(to).find((x) => x.label === 'Before')!.run!();
    flush();
    await Promise.resolve();
    expect(r.calls).toEqual(['b,d→before a1']);
    expect(said()).toBe('Moved 2 rows before Row a1');
    t.dispose();
    // an app's own words
    const u = recorder();
    const v = mount({
      move: { ...u.move, labels: { moved: (rows, target, where) => `${rows.join('+')} ${where} ${target}` } },
    });
    u.bind(v);
    v.item('b').focus();
    alt(v.item('b'), 'ArrowUp');
    await Promise.resolve();
    expect(said()).toBe('Row b before Row a');
    v.dispose();
  });
});

describe('Tree’s move: the review’s cases', () => {
  const box = (t: ReturnType<typeof mount>) => {
    const viewport = t.content.parentElement!;
    viewport.getBoundingClientRect = () =>
      ({ top: 0, bottom: 144, height: 144, left: 0, right: 200, width: 200 }) as DOMRect;
    return viewport;
  };

  it('a release outside the viewport’s box moves nothing: no row is under the pointer there', () => {
    const r = recorder();
    const t = mount({ move: r.move });
    box(t);
    t.press('b', 80);
    t.moveTo(5 * 24 + 18);
    expect(t.marks()).toEqual(['d:after']);
    document.dispatchEvent(pointer('pointermove', { x: 320, y: 60 }));
    runFrames();
    expect(t.marks()).toEqual([]);
    document.dispatchEvent(pointer('pointerup', { x: 320, y: 60 }));
    flush();
    expect(r.calls).toEqual([]);
    t.dispose();
  });

  it('the scroll a press keeps is let go once a drag begins: the edge’s scroll stays after the release', async () => {
    const r = recorder();
    const t = mount({ move: r.move });
    const viewport = box(t);
    let top = 0;
    Object.defineProperty(viewport, 'scrollTop', {
      configurable: true,
      get: () => top,
      set: (v: number) => {
        top = Math.max(0, Math.min(48, v));
      },
    });
    Object.defineProperty(viewport, 'clientHeight', { configurable: true, get: () => 100 });
    t.content.getBoundingClientRect = () =>
      ({ top: -top, left: 0, right: 200, bottom: 144 - top, width: 200, height: 144 }) as DOMRect;
    t.item('a1').focus();
    t.press('a1', 30);
    t.moveTo(140);
    expect(top).toBe(48);
    document.dispatchEvent(pointer('pointerup', { x: 20, y: 140 }));
    await new Promise((done) => setTimeout(done, 5));
    runFrames();
    expect(top).toBe(48);
    t.dispose();
  });

  it('below the last row: after the last top-level row, not inside an open last group', () => {
    const r = recorder();
    const t = mount(
      { move: r.move },
      ['a', 'z'],
      [
        { id: 'a', kids: [{ id: 'a1' }] },
        { id: 'z', kids: [{ id: 'z1' }] },
      ],
    );
    t.press('a1', 30);
    t.moveTo(4 * 24 + 10);
    expect(t.marks()).toEqual(['z:after']);
    t.release(4 * 24 + 10);
    expect(r.calls).toEqual(['a1→after z']);
    t.dispose();
  });

  it('a selection of a parent and its child moves the top-most rows only', () => {
    const r = recorder();
    const t = mount({ move: r.move });
    t.selected.set(new Set(['a', 'a1', 'b']));
    t.press('b', 80);
    t.moveTo(5 * 24 + 18);
    t.release(5 * 24 + 18);
    expect(r.calls).toEqual(['a,b→after d']);
    t.dispose();
  });

  it('the drop’s click is the drag’s: no pick of the row under the release', () => {
    const r = recorder();
    const t = mount({ move: r.move });
    t.press('b', 80);
    t.moveTo(5 * 24 + 18);
    t.release(5 * 24 + 18);
    t.item('d').dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
    flush();
    expect(r.calls).toEqual(['b→after d']);
    expect([...t.selected.value]).toEqual([]);
    t.dispose();
  });

  it('a drag ends when its scope pauses: the marks go, the release after moves nothing', () => {
    const r = recorder();
    const t = mount({ move: r.move });
    t.press('b', 80);
    t.moveTo(5 * 24 + 18);
    expect(t.marks()).toEqual(['d:after']);
    t.scope.setActive(false);
    expect(t.marks()).toEqual([]);
    expect(t.container.querySelector('[data-dragging]')).toBeNull();
    t.scope.setActive(true);
    t.release(5 * 24 + 18);
    expect(r.calls).toEqual([]);
    t.dispose();
  });

  it('a drag selects no text: the selection the press began dropped, its moves’ defaults prevented', () => {
    const r = recorder();
    const t = mount({ move: r.move });
    const drop = vi.spyOn(document.getSelection()!, 'removeAllRanges');
    t.press('b', 80);
    const move = pointer('pointermove', { x: 20, y: 5 * 24 + 18 });
    document.dispatchEvent(move);
    expect(move.defaultPrevented).toBe(true);
    expect(drop).toHaveBeenCalled();
    t.release(5 * 24 + 18);
    t.dispose();
  });

  it('Alt+↓ with a selection passes over a sibling that moves too', () => {
    const r = recorder();
    const t = mount({ move: r.move });
    t.selected.set(new Set(['b', 'c']));
    t.item('b').focus();
    t.item('b').dispatchEvent(
      new KeyboardEvent('keydown', { key: 'ArrowDown', altKey: true, bubbles: true, cancelable: true }),
    );
    expect(r.calls).toEqual(['b,c→after d']);
    t.dispose();
  });

  it('Alt+↑ at a first child is taken: no plain arrow’s move of the focus', () => {
    const r = recorder();
    const t = mount({ move: r.move });
    t.item('a1').focus();
    const e = new KeyboardEvent('keydown', { key: 'ArrowUp', altKey: true, bubbles: true, cancelable: true });
    t.item('a1').dispatchEvent(e);
    runFrames();
    expect(e.defaultPrevented).toBe(true);
    expect(r.calls).toEqual([]);
    expect(document.activeElement).toBe(t.item('a1'));
    t.dispose();
  });

  it('a keyboard move’s focus waits for rows the host sets later, and follows the row out of the window (scrolled to)', async () => {
    const many: N[] = Array.from({ length: 80 }, (_, i) => ({ id: `r${i}` }));
    const r = recorder();
    let more: TreeMenuMore | undefined;
    const t = mount({ move: r.move, onMenu: (_row, _at, _anchor, m) => (more = m) }, [], many);
    r.move.move = (rows, target, where) => {
      r.calls.push(`${rows.map((x) => x.id).join(',')}→${where} ${target.id}`);
      setTimeout(() => t.nodes.set(moved(t.nodes.value, ['r0'], target.id, where)), 20);
    };
    let top = 0;
    Object.defineProperty(t.content.parentElement!, 'scrollTop', {
      configurable: true,
      get: () => top,
      set: (v: number) => {
        top = v;
      },
    });
    t.item('r0').focus();
    t.item('r0').dispatchEvent(
      new KeyboardEvent('keydown', { key: 'F10', shiftKey: true, bubbles: true, cancelable: true }),
    );
    const to = rowsOf(more!.move!).find((x) => x.id === 'to:r79')!;
    rowsOf(to).find((x) => x.id === 'after')!.run!();
    // the host's rows not set yet: the focus waits where it was
    expect(document.activeElement).toBe(t.item('r0'));
    await new Promise((done) => setTimeout(done, 40));
    flush();
    await Promise.resolve();
    expect(t.rows.value.at(-1)!.id).toBe('r0');
    expect(r.calls).toEqual(['r0→after r79']);
    // the moved row, now last and out of the window, scrolled to (jsdom lays out no window: the scroll asked is read)
    expect(top).toBeGreaterThan(0);
    t.dispose();
  });

  it('Move to… is built when its submenu opens, its names a cheap read (no row drawn), a repeated name with its path', () => {
    const can = vi.fn(() => undefined);
    let more: TreeMenuMore | undefined;
    const t = mount({
      move: { can, move: () => {}, labelOf: (row) => (row.id === 'a1' || row.id === 'b' ? 'Notes' : `Row ${row.id}`) },
      onMenu: (_row, _at, _anchor, m) => (more = m),
    });
    const drawn = t.renders.mock.calls.length;
    t.item('d').dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true }));
    // the menu draws its row (a chevron): nothing built yet
    expect(more!.move!.items).toBeTypeOf('function');
    expect(can).not.toHaveBeenCalled();
    const labels = rowsOf(more!.move!).map((x) => x.label);
    expect(can).toHaveBeenCalled();
    expect(labels).toEqual(['Row a', 'Row a › Notes', 'Row a2', 'Notes', 'Row c']);
    expect(t.renders.mock.calls.length).toBe(drawn);
    t.dispose();
  });

  it('Move to…’s names without `labelOf`: the drawn row’s label, no row drawn for it', () => {
    let more: TreeMenuMore | undefined;
    const t = mount({ move: recorder().move, onMenu: (_row, _at, _anchor, m) => (more = m) });
    const drawn = t.renders.mock.calls.length;
    t.item('d').dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true }));
    expect(rowsOf(more!.move!).map((x) => x.label)).toEqual(['Row a', 'Row a1', 'Row a2', 'Row b', 'Row c']);
    expect(t.renders.mock.calls.length).toBe(drawn);
    t.dispose();
  });
});
