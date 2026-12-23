/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { DomHost, flush, flushFrame, timeSlicing } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { axeViolations } from '../../../testing/axe.js';
import type { TableLabels, TableSort } from '../table.js';
import { Columns, type Hit, hits, mountTable } from './mount.js';

// The bounded table (table §1): its roles and counts, the sort, the widths, the keys and the focus, the menu, the
// "First N of M" note, the empty line.

afterEach(() => {
  document.body.innerHTML = '';
});

/** The viewport (what scrolls) of a mounted table, its scroll position settable in jsdom. */
function scroller(grid: HTMLElement) {
  let el: HTMLElement | null = grid.parentElement;
  while (el && !el.className.includes('viewport')) el = el.parentElement;
  const viewport = el!;
  let top = 0;
  Object.defineProperty(viewport, 'scrollTop', { get: () => top, set: (v) => (top = v), configurable: true });
  return (to: number) => {
    top = to;
    viewport.dispatchEvent(new Event('scroll'));
    flushFrame();
    flush();
  };
}

describe('Table: a grid', () => {
  it('is a grid with the total in aria-rowcount (and the header), each row its index, the rows a window', () => {
    const t = mountTable({ rows: state<readonly Hit[]>(hits(1000)), total: state(50_000) });
    expect(t.grid.getAttribute('role')).toBe('grid');
    expect(t.grid.getAttribute('aria-rowcount')).toBe('50001');
    expect(t.grid.getAttribute('aria-colcount')).toBe('3');
    expect(t.header().getAttribute('aria-rowindex')).toBe('1');
    expect(t.heads().map((h) => h.textContent)).toEqual(['Id', 'Name', 'Score']);
    const made = t.made();
    // a screenful and its margins, not a thousand
    expect(made.length).toBeGreaterThan(30);
    expect(made.length).toBeLessThan(120);
    expect(made[0].getAttribute('aria-rowindex')).toBe('2');
    expect(made[3].getAttribute('aria-rowindex')).toBe('5');
    expect(made[0].querySelectorAll('[role="gridcell"]').length).toBe(3);
    t.dispose();
  });

  it('without a total, aria-rowcount is the rows and the header', () => {
    const t = mountTable({ rows: state<readonly Hit[]>(hits(12)) });
    expect(t.grid.getAttribute('aria-rowcount')).toBe('13');
    t.dispose();
  });

  it('axe finds nothing on a capped table with a selection, nor on an empty one', async () => {
    const selected = state<ReadonlySet<string>>(new Set(['r2']));
    const t = mountTable({
      rows: state<readonly Hit[]>(hits(40)),
      total: state(5000),
      selection: { value: selected, set: (k) => selected.set(new Set(k)), clear: () => selected.set(new Set()) },
    });
    expect(await axeViolations(t.container)).toBe('');
    const e = mountTable({ rows: state<readonly Hit[]>([]), empty: 'No hits' });
    expect(await axeViolations(e.container)).toBe('');
    t.dispose();
    e.dispose();
  });
});

describe('Table: the sort', () => {
  it('a header press cycles ascending, descending, none; the table sorts by the column, stable', () => {
    const t = mountTable({ rows: state<readonly Hit[]>(hits(20)) });
    const score = t.heads()[2];
    t.click(score);
    expect(score.getAttribute('aria-sort')).toBe('ascending');
    // scores repeat: equal ones keep their order (r0 before r10: both 0)
    expect(t.ids().slice(0, 2)).toEqual(['r0', 'r10']);
    expect(t.made()[0].getAttribute('aria-rowindex')).toBe('2');
    t.click(score);
    expect(score.getAttribute('aria-sort')).toBe('descending');
    // descending reverses the comparison, not the result: equal rows still in their order
    expect(t.ids().slice(0, 2)).toEqual(['r7', 'r17']);
    t.click(score);
    expect(score.hasAttribute('aria-sort')).toBe(false);
    expect(t.ids().slice(0, 3)).toEqual(['r0', 'r1', 'r2']);
    t.dispose();
  });

  it("the caller's sort: a column without `sort` cycles it and shows it, the rows as given", () => {
    const sort = state<TableSort | undefined>(undefined);
    const t = mountTable({ rows: state<readonly Hit[]>(hits(20)), sort });
    const name = t.heads()[1];
    t.click(name);
    expect(sort.value).toEqual({ id: 'name', dir: 'asc' });
    expect(name.getAttribute('aria-sort')).toBe('ascending');
    expect(t.ids().slice(0, 3)).toEqual(['r0', 'r1', 'r2']);
    // set from outside: the header follows
    sort.set({ id: 'score', dir: 'desc' });
    flush();
    expect(name.hasAttribute('aria-sort')).toBe(false);
    expect(t.heads()[2].getAttribute('aria-sort')).toBe('descending');
    t.dispose();
  });

  it('without a sort state, a column without `sort` is not sortable', () => {
    const t = mountTable({ rows: state<readonly Hit[]>(hits(5)) });
    t.click(t.heads()[1]);
    expect(t.heads()[1].hasAttribute('aria-sort')).toBe(false);
    t.dispose();
  });

  it('Enter and Space on a focused header cycle the sort', () => {
    const t = mountTable({ rows: state<readonly Hit[]>(hits(5)) });
    t.heads()[0].focus();
    expect(t.key('Enter').defaultPrevented).toBe(true);
    expect(t.heads()[0].getAttribute('aria-sort')).toBe('ascending');
    t.key(' ');
    expect(t.heads()[0].getAttribute('aria-sort')).toBe('descending');
    t.dispose();
  });
});

describe('Table: widths', () => {
  // the frames run by hand: a drag writes its width in the frame
  const host = DomHost.requestAnimationFrame;
  let frames: ((t: number) => void)[] = [];
  beforeEach(() => {
    frames = [];
    DomHost.requestAnimationFrame = (f) => {
      frames.push(f);
      return frames.length;
    };
  });
  afterEach(() => {
    DomHost.requestAnimationFrame = host;
  });
  const runFrames = () => {
    for (const f of frames.splice(0)) f(0);
    flush();
  };
  const pointer = (el: Element, type: string, x: number) =>
    el.dispatchEvent(
      new PointerEvent(type, { bubbles: true, cancelable: true, clientX: x, button: 0, buttons: 1, pointerId: 1 }),
    );

  it("a drag on a header's edge sets the column's width in the caller's widths, its least kept; no sort", () => {
    const widths = state<Readonly<Record<string, number>>>({});
    const t = mountTable({ rows: state<readonly Hit[]>(hits(5)), widths });
    expect(t.width(1)).toBe('160px');
    const edge = t.heads()[1].querySelector('[data-msui-edge]')!;
    pointer(edge, 'pointerdown', 100);
    pointer(edge, 'pointermove', 140);
    // nothing written until the frame: at most once a frame
    expect(widths.value).toEqual({});
    runFrames();
    expect(widths.value).toEqual({ name: 200 });
    expect(t.width(1)).toBe('200px');
    // under its least (60)
    pointer(edge, 'pointermove', -120);
    pointer(edge, 'pointermove', -100);
    runFrames();
    expect(widths.value).toEqual({ name: 60 });
    pointer(edge, 'pointerup', -100);
    // the press's click on a sortable column's edge sorts nothing
    const scoreEdge = t.heads()[2].querySelector('[data-msui-edge]')!;
    pointer(scoreEdge, 'pointerdown', 0);
    pointer(scoreEdge, 'pointermove', 10);
    pointer(scoreEdge, 'pointerup', 10);
    t.click(scoreEdge);
    expect(widths.value.score).toBe(130);
    expect(t.heads()[2].hasAttribute('aria-sort')).toBe(false);
    t.dispose();
  });

  it('a drag cancelled puts the width back', () => {
    const widths = state<Readonly<Record<string, number>>>({ name: 120 });
    const t = mountTable({ rows: state<readonly Hit[]>(hits(5)), widths });
    const edge = t.heads()[1].querySelector('[data-msui-edge]')!;
    pointer(edge, 'pointerdown', 100);
    pointer(edge, 'pointermove', 150);
    runFrames();
    expect(widths.value.name).toBe(170);
    pointer(edge, 'pointercancel', 150);
    expect(widths.value.name).toBe(120);
    t.dispose();
  });

  /** The header's menu opened by the menu key on a header, a row of it run by its label. */
  const runMenu = (t: ReturnType<typeof mountTable>, col: number, label: string) => {
    t.heads()[col].focus();
    expect(t.key('ContextMenu').defaultPrevented).toBe(true);
    const item = [...document.querySelectorAll<HTMLElement>('[role="menuitem"]')].find((i) =>
      i.textContent?.includes(label),
    );
    expect(item, label).toBeDefined();
    item!.click();
    flush();
  };

  it("the header's menu: Wider, Narrower (16 px), Narrower greyed at the least", () => {
    const widths = state<Readonly<Record<string, number>>>({});
    const t = mountTable({ rows: state<readonly Hit[]>(hits(5)), widths });
    runMenu(t, 0, 'Wider');
    expect(widths.value.id).toBe(96);
    runMenu(t, 0, 'Narrower');
    runMenu(t, 0, 'Narrower');
    expect(widths.value.id).toBe(64);
    // the focus back on the header after the menu
    expect(t.focused()).toEqual({ id: 'header', col: 0 });
    widths.set({ id: 40 });
    flush();
    t.heads()[0].focus();
    t.key('F10', { shiftKey: true });
    const narrower = [...document.querySelectorAll<HTMLElement>('[role="menuitem"]')].find((i) =>
      i.textContent?.includes('Narrower'),
    );
    expect(narrower?.getAttribute('aria-disabled')).toBe('true');
    t.dispose();
  });

  it('Fit: the widest of the header and the cells made, measured once', () => {
    const widths = state<Readonly<Record<string, number>>>({});
    const t = mountTable({ rows: state<readonly Hit[]>(hits(5)), widths });
    // jsdom lays nothing out: the widths fed
    const fed = new Map<Element, number>([[t.heads()[1], 70]]);
    t.made().forEach((r, i) => fed.set(r.children[1], 90 + i * 10.5));
    // measured at the content's width: the column's property `max-content` while it is read
    const spy = vi.spyOn(HTMLElement.prototype, 'offsetWidth', 'get').mockImplementation(function (this: HTMLElement) {
      return t.width(1) === 'max-content' ? (fed.get(this) ?? 0) : 0;
    });
    runMenu(t, 1, 'Fit');
    expect(widths.value.name).toBe(Math.ceil(90 + 4 * 10.5));
    // the column's property put back before the width is written
    expect(t.width(1)).toBe(`${widths.value.name}px`);
    spy.mockRestore();
    t.dispose();
  });

  it('a right-click on a header opens its menu at the pointer', () => {
    const t = mountTable({ rows: state<readonly Hit[]>(hits(5)) });
    t.heads()[2].dispatchEvent(
      new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 50, clientY: 5 }),
    );
    expect(document.querySelectorAll('[role="menuitem"]').length).toBe(3);
    t.dispose();
  });
});

describe('Table: keys and focus', () => {
  it("one Tab stop: the first row's cell, the grid itself never while it is made", () => {
    const t = mountTable();
    const stops = [...t.grid.querySelectorAll('[tabindex="0"]')];
    expect(stops).toEqual([t.cell('r0', 0)]);
    expect(t.grid.tabIndex).toBe(-1);
    t.dispose();
  });

  it('↑ ↓ Home End PageUp PageDown move the row; ← → the cell; ↑ from the first row to the header, ↓ back', () => {
    const t = mountTable({ rows: state<readonly Hit[]>(hits(1000)) });
    t.cell('r0', 0)!.focus();
    expect(t.key('ArrowDown').defaultPrevented).toBe(true);
    expect(t.focused()).toEqual({ id: 'r1', col: 0 });
    t.key('ArrowRight');
    t.key('ArrowRight');
    t.key('ArrowRight');
    expect(t.focused()).toEqual({ id: 'r1', col: 2 });
    t.key('ArrowLeft');
    expect(t.focused()).toEqual({ id: 'r1', col: 1 });
    t.key('End');
    expect(t.focused()).toEqual({ id: 'r999', col: 1 });
    t.key('PageUp');
    const up = t.focused()!;
    expect(Number(up.id.slice(1))).toBeLessThan(990);
    expect(Number(up.id.slice(1))).toBeGreaterThan(950);
    t.key('Home');
    expect(t.focused()).toEqual({ id: 'r0', col: 1 });
    t.key('PageDown');
    expect(Number(t.focused()!.id.slice(1))).toBeGreaterThan(10);
    t.key('Home');
    // Shift+↑ on the first row stays (no range to the header)
    t.key('ArrowUp', { shiftKey: true });
    expect(t.focused()).toEqual({ id: 'r0', col: 1 });
    t.key('ArrowUp');
    expect(t.focused()).toEqual({ id: 'header', col: 1 });
    t.key('ArrowRight');
    expect(t.focused()).toEqual({ id: 'header', col: 2 });
    t.key('ArrowDown');
    expect(t.focused()).toEqual({ id: 'r0', col: 2 });
    // the one stop follows the cursor
    expect([...t.grid.querySelectorAll('[tabindex="0"]')]).toEqual([document.activeElement]);
    t.dispose();
  });

  it('a focused row scrolled away gives the focus to the grid; the next key moves from the cursor', async () => {
    const t = mountTable({ rows: state<readonly Hit[]>(hits(1000)) });
    const scroll = scroller(t.grid);
    t.cell('r2', 1)!.focus();
    scroll(20_000);
    await Promise.resolve();
    expect(t.row('r2')).toBeUndefined();
    expect(document.activeElement).toBe(t.grid);
    expect(t.grid.tabIndex).toBe(0);
    t.key('ArrowDown');
    expect(t.focused()).toEqual({ id: 'r3', col: 1 });
    t.dispose();
  });

  it('a press focuses the cell pressed (the cursor there)', () => {
    const t = mountTable();
    t.click(t.cell('r4', 2)!);
    expect(t.focused()).toEqual({ id: 'r4', col: 2 });
    t.key('ArrowUp');
    expect(t.focused()).toEqual({ id: 'r3', col: 2 });
    t.dispose();
  });

  it("the menu key, Shift+F10 and a right-click open the row's menu, anchored on its cell", () => {
    const menu = vi.fn();
    const t = mountTable({ menu });
    t.cell('r3', 1)!.focus();
    expect(t.key('ContextMenu').defaultPrevented).toBe(true);
    expect(menu).toHaveBeenLastCalledWith(t.rows.value[3], t.cell('r3', 1));
    t.key('F10', { shiftKey: true });
    expect(menu).toHaveBeenCalledTimes(2);
    t.cell('r5', 2)!.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true }));
    expect(menu).toHaveBeenLastCalledWith(t.rows.value[5], t.cell('r5', 2));
    t.dispose();
  });

  it("Shift+↓ and Shift+End range the selection; Mod+A and Escape are the grammar's", () => {
    const selected = state<ReadonlySet<string>>(new Set());
    const t = mountTable({
      rows: state<readonly Hit[]>(hits(10)),
      selection: { value: selected, set: (k) => selected.set(new Set(k)), clear: () => selected.set(new Set()) },
    });
    t.click(t.cell('r2', 1)!);
    t.key('ArrowDown', { shiftKey: true });
    expect([...selected.value]).toEqual(['r2', 'r3']);
    expect(t.row('r3')!.getAttribute('aria-selected')).toBe('true');
    expect(t.row('r2')!.getAttribute('data-block')).toBe('first');
    t.key('End', { shiftKey: true });
    expect(selected.value.size).toBe(8);
    t.key('Escape');
    expect(selected.value.size).toBe(0);
    t.dispose();
  });
});

describe('Table: First N of M', () => {
  it('says "First N of M" in the header\'s trailing cell by formatCount, the exact in its tip', () => {
    const total = state(50_000);
    const t = mountTable({ rows: state<readonly Hit[]>(hits(1000)), total });
    const note = t.header().lastElementChild as HTMLElement;
    expect(note.textContent).toBe('First 1K of 50K');
    expect(note.getAttribute('data-tip')).toBe('First 1,000 of 50,000');
    expect(t.grid.getAttribute('aria-describedby')).toBe(note.id);
    // all of them: nothing said
    total.set(1000);
    flush();
    expect(note.textContent).toBe('');
    expect(note.hasAttribute('data-tip')).toBe(false);
    t.dispose();
  });

  it("in the app's words", () => {
    const t = mountTable({
      rows: state<readonly Hit[]>(hits(10)),
      total: state(24_512),
      labels: { first: (n, total) => `Showing ${n} of ${total}` },
    });
    expect((t.header().lastElementChild as HTMLElement).textContent).toBe('Showing 10 of 24.5K');
    t.dispose();
  });
});

describe('Table: empty', () => {
  it("no rows: the caller's empty line, the header kept", () => {
    const rows = state<readonly Hit[]>([]);
    const t = mountTable({ rows, empty: 'No hits' });
    const line = () => [...t.container.querySelectorAll<HTMLElement>('div')].find((d) => d.textContent === 'No hits');
    expect(line()).toBeDefined();
    expect(t.heads().length).toBe(Columns.length);
    rows.set(hits(3));
    flush();
    expect(line()).toBeUndefined();
    t.dispose();
  });

  it("the empty line is the grid's one row: a cell across the columns, ↓ from the header reaching it, ↑ back", () => {
    const rows = state<readonly Hit[]>([]);
    const t = mountTable({ rows, empty: 'No hits' });
    const row = t.grid.querySelector<HTMLElement>('[role="row"][aria-rowindex="2"]')!;
    const cells = row.querySelectorAll<HTMLElement>('[role="gridcell"]');
    expect(cells).toHaveLength(1);
    expect(cells[0].textContent).toBe('No hits');
    expect(cells[0].getAttribute('aria-colspan')).toBe(String(Columns.length));
    expect(t.grid.getAttribute('aria-rowcount')).toBe('2');
    t.heads()[1].focus();
    t.key('ArrowDown');
    expect(document.activeElement).toBe(cells[0]);
    // the other arrows go nowhere from it
    t.key('ArrowDown');
    t.key('ArrowRight');
    expect(document.activeElement).toBe(cells[0]);
    t.key('ArrowUp');
    expect(document.activeElement).toBe(t.heads()[1]);
    // rows come while it holds the focus: the grid takes it, ↓ goes to the first row
    t.key('ArrowDown');
    rows.set(hits(3));
    flush();
    expect(document.activeElement).toBe(t.grid);
    expect(t.grid.querySelector('[aria-colspan]')).toBeNull();
    t.key('ArrowDown');
    expect(t.focused()?.id).toBe('r0');
    t.dispose();
  });
});

describe('Table: the empty line, review fixes', () => {
  /** The grid's tab order: its elements a Tab reaches (tabindex 0), in document order. */
  const tabbable = (grid: HTMLElement) => [
    ...(grid.tabIndex === 0 ? [grid] : []),
    ...grid.querySelectorAll<HTMLElement>('[tabindex="0"]'),
  ];

  it('the empty line holding the focus is the one stop: Shift+Tab leaves the grid; out, the header’s again', () => {
    const t = mountTable({ rows: state<readonly Hit[]>([]), empty: 'No hits' });
    const cell = t.grid.querySelector<HTMLElement>('[aria-colspan]')!;
    t.heads()[0].focus();
    t.key('ArrowDown');
    expect(document.activeElement).toBe(cell);
    expect(tabbable(t.grid)).toEqual([cell]);
    const out = document.createElement('button');
    document.body.append(out);
    out.focus();
    expect(tabbable(t.grid)).toEqual([t.heads()[0]]);
    t.dispose();
  });

  it('↑ after a press on the empty line: the cursor’s column, not the first', () => {
    const t = mountTable({ rows: state<readonly Hit[]>([]), empty: 'No hits' });
    const cell = t.grid.querySelector<HTMLElement>('[aria-colspan]')!;
    t.heads()[2].focus();
    const out = document.createElement('button');
    document.body.append(out);
    out.focus();
    cell.focus();
    t.key('ArrowUp');
    expect(document.activeElement).toBe(t.heads()[2]);
    t.dispose();
  });

  it("no words ('') draw no empty row", () => {
    const empty = mountTable({ rows: state<readonly Hit[]>([]), empty: '' });
    expect(empty.grid.querySelector('[aria-colspan]')).toBeNull();
    expect(empty.grid.getAttribute('aria-rowcount')).toBe('1');
    empty.dispose();
  });
});

describe('Table: review fixes', () => {
  it('a reorder that moves the focused row keeps its focus: rows reversed, a sort set from outside', () => {
    const sort = state<TableSort | undefined>(undefined);
    const t = mountTable({ rows: state<readonly Hit[]>(hits(20)), sort });
    t.cell('r3', 1)!.focus();
    t.rows.set([...t.rows.value].reverse());
    flush();
    expect(t.ids()[0]).toBe('r19');
    expect(document.activeElement).toBe(t.cell('r3', 1));
    sort.set({ id: 'score', dir: 'asc' });
    flush();
    // stable over the reversed rows: r10 before r0 (both 0)
    expect(t.ids()[0]).toBe('r10');
    expect(document.activeElement).toBe(t.cell('r3', 1));
    t.dispose();
  });

  it('the focused row filtered out: the grid the one Tab stop; the next arrow moves from its place', async () => {
    const t = mountTable({ rows: state<readonly Hit[]>(hits(10)) });
    t.cell('r3', 2)!.focus();
    t.rows.set(t.rows.value.filter((r) => r.id !== 'r3'));
    flush();
    await Promise.resolve();
    flush();
    expect(document.activeElement).toBe(t.grid);
    const stops = [t.grid, ...t.grid.querySelectorAll<HTMLElement>('[tabindex]')].filter((e) => e.tabIndex === 0);
    expect(stops).toEqual([t.grid]);
    // ↓: the row now in its place
    t.key('ArrowDown');
    expect(t.focused()).toEqual({ id: 'r4', col: 2 });
    // and ↑ the row before it
    t.cell('r4', 2)!.focus();
    t.rows.set(t.rows.value.filter((r) => r.id !== 'r4'));
    flush();
    await Promise.resolve();
    t.key('ArrowUp');
    expect(t.focused()).toEqual({ id: 'r2', col: 2 });
    t.dispose();
  });

  it('right to left, a cell is brought into view by a negative scrollLeft, measured from the right edge', () => {
    const t = mountTable({ rows: state<readonly Hit[]>(hits(5)) });
    const real = window.getComputedStyle;
    const css = vi
      .spyOn(window, 'getComputedStyle')
      .mockImplementation((el: Element) =>
        el === t.grid ? ({ direction: 'rtl', getPropertyValue: () => '' } as unknown as CSSStyleDeclaration) : real(el),
      );
    // the columns laid right to left in a grid 1,000 px wide: Id at 920, Name at 760, Score at 640
    const lefts = [920, 760, 640];
    const widthsOf = [80, 160, 120];
    const left = vi.spyOn(HTMLElement.prototype, 'offsetLeft', 'get').mockImplementation(function (this: HTMLElement) {
      return lefts[Number(this.dataset.msuiCol)] ?? 0;
    });
    const width = vi.spyOn(HTMLElement.prototype, 'offsetWidth', 'get').mockImplementation(function (
      this: HTMLElement,
    ) {
      return this === t.grid ? 1000 : (widthsOf[Number(this.dataset.msuiCol)] ?? 0);
    });
    let viewport: HTMLElement | null = t.grid.parentElement;
    while (viewport && !viewport.className.includes('viewport')) viewport = viewport.parentElement;
    let scrollLeft = 0;
    Object.defineProperty(viewport!, 'scrollLeft', { get: () => scrollLeft, set: (v) => (scrollLeft = v) });
    Object.defineProperty(viewport!, 'clientWidth', { get: () => 300 });
    t.cell('r1', 0)!.focus();
    // ← moves on to the next column right to left
    t.key('ArrowLeft');
    expect(t.focused()).toEqual({ id: 'r1', col: 1 });
    expect(scrollLeft).toBe(0);
    t.key('ArrowLeft');
    expect(t.focused()).toEqual({ id: 'r1', col: 2 });
    // Score spans 240 to 360 from the right: the view (300 wide) moves 60 px leftward
    expect(scrollLeft).toBe(-60);
    css.mockRestore();
    left.mockRestore();
    width.mockRestore();
    t.dispose();
  });

  it('"First N of M" in the app\'s word order and locale', () => {
    const t = mountTableWith({ locale: 'de-DE', labels: { first: (n, total) => `${n} von ${total}` } });
    expect((t.header().lastElementChild as HTMLElement).getAttribute('data-tip')).toBe('10 von 24.512');
    t.dispose();
  });

  it('Fit that measures the width the column has writes nothing, and its property is put back', () => {
    const widths = state<Readonly<Record<string, number>>>({ name: 160 });
    const t = mountTable({ rows: state<readonly Hit[]>(hits(5)), widths });
    let fitting = false;
    const spy = vi.spyOn(HTMLElement.prototype, 'offsetWidth', 'get').mockImplementation(function (this: HTMLElement) {
      if (t.width(1) !== 'max-content') return 0;
      // the header measured with room for its arrow
      fitting ||= t.grid.hasAttribute('data-msui-fitting');
      return this.dataset.msuiCol === '1' ? 160 : 0;
    });
    t.heads()[1].focus();
    t.key('ContextMenu');
    [...document.querySelectorAll<HTMLElement>('[role="menuitem"]')]
      .find((i) => i.textContent?.includes('Fit'))!
      .click();
    flush();
    expect(widths.value).toEqual({ name: 160 });
    expect(t.width(1)).toBe('160px');
    expect(fitting).toBe(true);
    expect(t.grid.hasAttribute('data-msui-fitting')).toBe(false);
    spy.mockRestore();
    t.dispose();
  });

  it('each row numbered from its own index, rows made in a later slice too', async () => {
    timeSlicing(true);
    const now = DomHost.now;
    let clock = 0;
    DomHost.now = () => (clock += 100);
    try {
      const t = mountTable({ rows: state<readonly Hit[]>(hits(500)) });
      const before = t.made().length;
      for (let i = 0; i < 10; i++) {
        await new Promise((r) => setTimeout(r, 0));
        flush();
      }
      const made = t.made();
      expect(made.length).toBeGreaterThan(before);
      for (const row of made)
        expect(row.getAttribute('aria-rowindex'), row.firstElementChild!.textContent!).toBe(
          String(Number(row.firstElementChild!.textContent!.slice(1)) + 2),
        );
      t.dispose();
    } finally {
      DomHost.now = now;
      timeSlicing('auto');
    }
  });

  it('a scroll walks no selection: the Tab stop is found once a change of the selection or the rows', () => {
    let walks = 0;
    class Counted<K> extends Set<K> {
      override [Symbol.iterator]() {
        walks++;
        return super[Symbol.iterator]();
      }
      override values() {
        walks++;
        return super.values();
      }
    }
    const selected = state<ReadonlySet<string>>(new Counted(['r5', 'r6']));
    const t = mountTable({
      rows: state<readonly Hit[]>(hits(2000)),
      selection: {
        value: selected,
        set: (k) => selected.set(new Counted(k)),
        clear: () => selected.set(new Counted()),
      },
    });
    const scroll = scroller(t.grid);
    const was = walks;
    for (const y of [5000, 12_000, 30_000, 2000]) scroll(y);
    expect(walks).toBe(was);
    t.dispose();
  });

  it('a cancelled drag on a column with no kept width leaves none', () => {
    const widths = state<Readonly<Record<string, number>>>({});
    const t = mountTable({ rows: state<readonly Hit[]>(hits(5)), widths });
    const edge = t.heads()[1].querySelector('[data-msui-edge]')!;
    const p = (type: string, x: number) =>
      edge.dispatchEvent(new PointerEvent(type, { bubbles: true, clientX: x, button: 0, buttons: 1, pointerId: 1 }));
    p('pointerdown', 0);
    p('pointermove', 40);
    p('pointercancel', 40);
    expect(widths.value).toEqual({});
    t.dispose();
  });

  it('PageDown moves a screen under the header as measured', () => {
    const t = mountTable({ rows: state<readonly Hit[]>(hits(500)) });
    Object.defineProperty(t.header(), 'offsetHeight', { get: () => 100 });
    t.cell('r0', 0)!.focus();
    t.key('PageDown');
    // (800 - 100) / 24, less one
    expect(t.focused()).toEqual({ id: 'r28', col: 0 });
    t.dispose();
  });

  it('the grid is described by the note only while it says something', () => {
    const total = state(5000);
    const t = mountTable({ rows: state<readonly Hit[]>(hits(10)), total });
    expect(t.grid.hasAttribute('aria-describedby')).toBe(true);
    total.set(10);
    flush();
    expect(t.grid.hasAttribute('aria-describedby')).toBe(false);
    t.dispose();
  });
});

function mountTableWith(o: { locale: string; labels: TableLabels }) {
  return mountTable({ rows: state<readonly Hit[]>(hits(10)), total: state(24_512), ...o });
}

describe('Table: the row the pointer or the focus is on', () => {
  const setup = () => {
    const rows = state<readonly Hit[]>(hits(20));
    const said: (string | undefined)[] = [];
    const t = mountTable({
      rows,
      onOver: (row, el) => said.push(el && `${row?.id} ${el.getAttribute('aria-rowindex')}`),
    });
    let x = 0;
    const point = (at: Element, type = 'pointerover', moved = true) =>
      at.dispatchEvent(new MouseEvent(type, { bubbles: type !== 'pointerleave', clientX: moved ? ++x : x }));
    point(document.body);
    const cell = (i: number) => t.made()[i].firstElementChild as HTMLElement;
    return { rows, said, t, point, cell };
  };

  it('is told as the pointer comes to a row, once a row, and as it leaves', () => {
    const { said, t, point, cell } = setup();
    point(cell(2));
    point(t.made()[2].lastElementChild!);
    point(cell(3));
    point(cell(3).parentElement!.parentElement!, 'pointerleave');
    expect(said).toEqual(['r2 4', 'r3 5', undefined]);
    t.dispose();
  });

  it('is told of the focus too; the pointer gone, it is the focused row again; the header is no row', () => {
    const { said, t, point, cell } = setup();
    cell(1).focus();
    cell(1).dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowDown', bubbles: true }));
    point(cell(5));
    point(cell(5).parentElement!.parentElement!, 'pointerleave');
    t.heads()[0].focus();
    expect(said).toEqual(['r1 3', 'r2 4', 'r5 7', 'r2 4', undefined]);
    t.dispose();
  });

  it('a row that comes under a resting pointer is told once the pointer moves; a row gone is told', () => {
    const { rows, said, t, point, cell } = setup();
    point(cell(2), 'pointerover', false);
    expect(said).toEqual([]);
    point(cell(2), 'pointermove');
    rows.set(rows.value.filter((r) => r.id !== 'r2'));
    flush();
    expect(said).toEqual(['r2 4', undefined]);
    t.dispose();
  });

  it.each(['pointer', 'focus'])("the %s's row with a new record is told again, never as gone", async (by) => {
    const { rows, said, t, point, cell } = setup();
    if (by === 'pointer') point(cell(2));
    else cell(2).focus();
    const was = t.made()[2];
    rows.set(rows.value.map((r) => (r.id === 'r2' ? { ...r } : r)));
    flush();
    await Promise.resolve();
    expect(t.made()[2]).not.toBe(was);
    point(cell(2), 'pointerover', false);
    expect(said).toEqual(['r2 4', 'r2 4']);
    rows.set(rows.value.filter((r) => r.id !== 'r2'));
    flush();
    await Promise.resolve();
    expect(said).toEqual(['r2 4', 'r2 4', undefined]);
    t.dispose();
  });

  it('a touch tells nothing by itself: it would come and go with the finger', () => {
    const { said, t, cell } = setup();
    const touch = (type: string, at: Element) =>
      at.dispatchEvent(
        Object.assign(new MouseEvent(type, { bubbles: type !== 'pointerleave' }), { pointerType: 'touch' }),
      );
    touch('pointerover', cell(2));
    touch('pointerleave', cell(2).parentElement!.parentElement!);
    expect(said).toEqual([]);
    t.dispose();
  });
});
