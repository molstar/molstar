/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Contributions by state (shell §2): `order` as a state moves the view's tab and rail button only (its group's active
// view, its fold and its size kept); a view whose `visible` turns false and back comes back at its place, its fold, its
// size and its body's scroll kept.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { afterEach, describe, expect, expectTypeOf, it } from 'vitest';
import { flush, render } from '../../dom/index.js';
import { OrderDemo } from '../_stories/contributions.js';
import { findGroup, findView, type Side } from '../layout.js';
import type { BandOptions, ShellModel, ShellViewDef } from '../shell-model.js';
import { type Mounted, mountShell, probeView } from './fixture.js';

let m: Mounted | undefined;
afterEach(() => {
  m?.dispose();
  m = undefined;
});

const railTitles = (m: Mounted) =>
  m.qa<HTMLButtonElement>('nav button[aria-label]').map((b) => b.getAttribute('aria-label'));
const tabs = (m: Mounted, group: string) =>
  m.qa(`[data-group="${group}"] [role="tab"][data-ref]`).map((t) => t.getAttribute('data-ref'));

describe('order as a state', () => {
  it('moves the view’s rail button among its group’s; the active view, the fold and the size kept', () => {
    const order = new State(1);
    m = mountShell([probeView('alpha', { order }), probeView('beta', { order: 2 }), probeView('gamma', { order: 3 })]);
    const s = m.shell;
    s.show('gamma');
    s.resize('right', 400);
    flush();
    const before = findGroup(s.layout.value, 'right')!.group;
    expect(before.views).toEqual(['alpha', 'beta', 'gamma']);
    expect(railTitles(m).slice(0, 3)).toEqual(['Alpha', 'Beta', 'Gamma']);
    order.set(2.5);
    flush();
    const after = findGroup(s.layout.value, 'right')!.group;
    expect(after.views).toEqual(['beta', 'alpha', 'gamma']);
    expect(railTitles(m).slice(0, 3)).toEqual(['Beta', 'Alpha', 'Gamma']);
    expect(after.active).toBe('gamma');
    expect(after.size).toBe(400);
    expect(after.fold).toBe(before.fold);
    // folded, it stays folded
    s.fold('right');
    order.set(9);
    flush();
    expect(findGroup(s.layout.value, 'right')!.group).toMatchObject({ views: ['beta', 'gamma', 'alpha'] });
    expect(findGroup(s.layout.value, 'right')!.group.fold).toEqual({ by: 'person' });
    expect(findGroup(s.layout.value, 'right')!.group.active).toBe('gamma');
  });

  it('moves its tab in a group of tabs; registered again under its id, the old state is no longer followed', () => {
    const order = new State(0);
    m = mountShell([probeView('files', { home: 'left', order }), probeView('outline', { home: 'left', order: 1 })]);
    const s = m.shell;
    s.show('outline');
    flush();
    expect(tabs(m, 'left')).toEqual(['files', 'outline']);
    order.set(2);
    flush();
    expect(tabs(m, 'left')).toEqual(['outline', 'files']);
    expect(findGroup(s.layout.value, 'left')!.group.active).toBe('outline');
    const undo = s.registerViews([probeView('notes', { home: 'left', order: 3 }).def]);
    expect(findGroup(s.layout.value, 'left')!.group.views).toEqual(['outline', 'files', 'notes']);
    undo();
    const late = s.registerViews([probeView('files', { home: 'left', order: 5 }).def]);
    order.set(-1);
    expect(findGroup(s.layout.value, 'left')!.group.views).toEqual(['outline', 'files', 'notes']);
    late();
  });

  it('unregistered, its order state is no longer followed: its kept place stays where it was', () => {
    const order = new State(1);
    m = mountShell([probeView('files', { home: 'left', order: 0 }), probeView('notes', { home: 'left', order: 2 })]);
    const s = m.shell;
    const undo = s.registerViews([probeView('outline', { home: 'left', order }).def]);
    expect(findGroup(s.layout.value, 'left')!.group.views).toEqual(['files', 'outline', 'notes']);
    undo();
    const before = s.layout.value;
    order.set(-1);
    order.set(9);
    expect(s.layout.value).toBe(before);
    expect(findGroup(s.layout.value, 'left')!.group.views).toEqual(['files', 'outline', 'notes']);
  });

  it('takes a number or a state only (no other stream: no subscription a view)', () => {
    expectTypeOf<ShellViewDef['order']>().toEqualTypeOf<number | ReadonlyState<number> | undefined>();
    expectTypeOf<NonNullable<BandOptions['maxOpen']>>().toEqualTypeOf<
      Partial<Record<Side, number>> | ReadonlyState<Partial<Record<Side, number>>>
    >();
  });
});

describe('a view hidden by its flag and shown again', () => {
  it('a band: back at its edge with its fold and its kept size', () => {
    const shown = new State(true);
    m = mountShell([probeView('track', { region: { size: 40 }, moves: true, visible: shown })], { moves: 'all' });
    const s = m.shell;
    s.setArea(800, 600);
    s.place('track', 'band', 'top');
    s.bands.setSize('track', 90);
    s.bands.fold('track', true);
    shown.set(false);
    flush();
    expect(m.qa('[data-band-stack] [data-band-fold="unfold"]')).toEqual([]);
    shown.set(true);
    flush();
    expect(s.bands.of('track')).toMatchObject({ edge: 'top', size: 90, folded: true });
    s.bands.fold('track', false);
    expect(s.bands.boxOf('track')!.size).toBe(90);
  });

  it('a docked view: back at its place, its group folded as it was', () => {
    const shown = new State(true);
    m = mountShell([probeView('a'), probeView('b', { visible: shown }), probeView('c')]);
    const s = m.shell;
    s.show('b');
    s.fold('right');
    shown.set(false);
    shown.set(true);
    flush();
    const g = findView(s.layout.value, 'b')!.group;
    expect(g.views).toEqual(['a', 'b', 'c']);
    expect(g.fold).toEqual({ by: 'person' });
  });
});

describe('the Order by state story', () => {
  it('First, Between and Last move Inspect’s rail button; Notes stays open', () => {
    let shell!: ShellModel;
    const container = document.createElement('div');
    container.className = 'msui-root';
    document.body.append(container);
    const dispose = render(() => <OrderDemo setup={(s) => (shell = s)} />, container);
    flush();
    try {
      const rail = () =>
        [...container.querySelectorAll('nav button[aria-label]')].map((b) => b.getAttribute('aria-label')).slice(0, 3);
      expect(rail()).toEqual(['Layers', 'Inspect', 'Notes']);
      container.querySelector<HTMLButtonElement>('[data-order="4"]')!.click();
      flush();
      expect(rail()).toEqual(['Layers', 'Notes', 'Inspect']);
      container.querySelector<HTMLButtonElement>('[data-order="0"]')!.click();
      flush();
      expect(rail()).toEqual(['Inspect', 'Layers', 'Notes']);
      expect(findGroup(shell.layout.value, 'right')!.group.active).toBe('notes');
    } finally {
      dispose();
      container.remove();
    }
  });
});
