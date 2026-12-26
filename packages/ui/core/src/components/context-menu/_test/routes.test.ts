/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { ContextMenus, MenuMostRows, MoreRowId } from '../routes.js';
import { type MenuItem, submenuRows } from '../context-menu.js';

interface Thing {
  readonly kind: string;
  readonly id: string;
}

const row = (id: string): MenuItem => ({ id, label: id, run() {} });
const rows = (prefix: string, n: number) => Array.from({ length: n }, (_, i) => row(`${prefix}${i + 1}`));
const ids = (list: readonly MenuItem[]) => list.map((r) => r.id);

const make = (selected: ReadonlySet<string> = new Set()) =>
  new ContextMenus<Thing>({
    kindOf: (t) => t.kind,
    inSelection: (t) => selected.has(t.id),
    selectionKind: 'selection',
  });

describe('ContextMenus', () => {
  it('routes by kind: the same rows for a thing wherever it is, none for a kind without a route', () => {
    const menus = make();
    menus.route('file', { rows: (t) => [row(`open:${t.id}`), row('rename')], title: (t) => t.id });
    const m = menus.resolve({ kind: 'file', id: 'a.txt' })!;
    expect(m.kind).toBe('file');
    expect(ids(m.rows)).toEqual(['open:a.txt', 'rename']);
    expect(m.title).toBe('a.txt');
    expect(menus.resolve({ kind: 'folder', id: 'docs' })).toBeUndefined();
    expect(() => menus.route('file', { rows: () => [] })).toThrow();
  });

  it('merges contributors after their row, in registration order; a missing row puts them at the end', () => {
    const menus = make();
    menus.route('file', { rows: () => [row('open'), row('rename'), row('delete')], more: () => [row('export')] });
    menus.contribute('file', { rows: () => [row('share')], after: 'rename' });
    menus.contribute('file', { rows: () => [row('share-link')], after: 'rename' });
    menus.contribute('file', { rows: () => [row('tail')] });
    menus.contribute('file', { rows: () => [row('lost')], after: 'nowhere' });
    const off = menus.contribute('file', { rows: () => [row('gone')] });
    off();
    // two after the same row keep their registration order
    expect(ids(menus.rows('file', { kind: 'file', id: 'x' }))).toEqual([
      'open',
      'rename',
      'share',
      'share-link',
      'delete',
      'tail',
      'lost',
      MoreRowId,
    ]);
    // a contributor after a More… row goes into More…
    menus.contribute('file', { rows: () => [row('print')], after: 'export' });
    menus.contribute('file', { rows: () => [row('print-2')], after: 'export' });
    const more = menus.rows('file', { kind: 'file', id: 'x' }).at(-1)!;
    expect(ids(submenuRows(more))).toEqual(['export', 'print', 'print-2']);
  });

  it('cuts at nine: the rest under More…, a submenu with a hairline above it, then the route’s own more', () => {
    const menus = make();
    expect(MenuMostRows).toBe(9);
    menus.route('file', { rows: () => rows('r', 8), more: () => [row('m1')] });
    menus.contribute('file', { rows: () => rows('c', 3), after: 'r2' });
    const list = menus.rows('file', { kind: 'file', id: 'x' });
    expect(list).toHaveLength(MenuMostRows + 1);
    expect(ids(list.slice(0, 4))).toEqual(['r1', 'r2', 'c1', 'c2']);
    const more = list[MenuMostRows];
    expect(more.id).toBe(MoreRowId);
    expect(more.label).toBe('More…');
    expect(more.separated).toBe(true);
    expect(ids(submenuRows(more))).toEqual(['r7', 'r8', 'm1']);
    // nine exactly: no More…
    menus.route('folder', { rows: () => rows('f', 9) });
    expect(ids(menus.rows('folder', { kind: 'folder', id: 'y' }))).toEqual(ids(rows('f', 9)));
    // a cut of the app's
    const small = new ContextMenus<Thing>({ kindOf: (t) => t.kind, mostRows: 2, labels: { more: 'Further' } });
    small.route('file', { rows: () => rows('r', 4) });
    const cut = small.rows('file', { kind: 'file', id: 'x' });
    expect(ids(cut)).toEqual(['r1', 'r2', MoreRowId]);
    expect(cut[2].label).toBe('Further');
    // one row past the cut is itself, not a More… of one
    small.route('folder', { rows: () => rows('f', 3) });
    expect(ids(small.rows('folder', { kind: 'folder', id: 'y' }))).toEqual(['f1', 'f2', 'f3']);
  });

  it('is the selection’s menu on a selected thing, its own otherwise or when asked for its own', () => {
    const selected = new Set(['a']);
    const menus = make(selected);
    menus.route('file', { rows: () => [row('open')] });
    expect(menus.resolve({ kind: 'file', id: 'a' })?.kind).toBe('file');
    menus.route('selection', { rows: () => [row('archive-all')] });
    const m = menus.resolve({ kind: 'file', id: 'a' })!;
    expect(m.selection).toBe(true);
    expect(m.kind).toBe('selection');
    expect(ids(m.rows)).toEqual(['archive-all']);
    expect(menus.resolve({ kind: 'file', id: 'b' })?.kind).toBe('file');
    expect(menus.resolve({ kind: 'file', id: 'a' }, true)?.kind).toBe('file');
    // no selection kind: a selected thing's menu is its own
    const plain = new ContextMenus<Thing>({ kindOf: (t) => t.kind, inSelection: () => true });
    plain.route('file', { rows: () => [row('open')] });
    expect(plain.inSelection({ kind: 'file', id: 'a' })).toBe(false);
  });

  it('gives a path only when it has somewhere to go', () => {
    const menus = make();
    const steps = [
      { level: 'folder', id: 'docs', label: 'docs' },
      { level: 'file', id: 'a', label: 'a.txt' },
    ];
    menus.route('file', {
      rows: () => [row('open')],
      steps: (t) => ({ steps: t.id === 'a' ? steps : steps.slice(0, 1), at: t.id === 'a' ? 1 : 0, target: () => t }),
    });
    expect(menus.resolve({ kind: 'file', id: 'a' })?.path?.at).toBe(1);
    expect(menus.resolve({ kind: 'file', id: 'b' })?.path).toBeUndefined();
  });

  it('opens nothing with no rows', () => {
    const menus = make();
    menus.route('file', { rows: () => [] });
    expect(menus.resolve({ kind: 'file', id: 'a' })).toBeUndefined();
  });
});
