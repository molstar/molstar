// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeAll, describe, expect, it } from 'vitest';
import { flush } from '../../dom/index.js';
import { dockLoader } from '../dock-load.js';
import { findView } from '../layout.js';
import { ShellModel, type ShellOptions } from '../shell-model.js';
import { paneMenu, railMenu, viewMenu } from '../view-menu.js';
import { mountDocked } from './dock-geometry.js';
import { type Mounted, probeView } from './fixture.js';
import { submenuRows } from '../../components/context-menu/context-menu.js';
import { standardParts } from '../standard-parts.js';

// ⋯'s layout rows (shell D2, D11): the order, each row the person's operation, gated by what the person may arrange.

// The drag's chunk loads on first use: the menus below list Move to from a loaded one.
beforeAll(() => dockLoader.load());

let mounted: Mounted | undefined;
afterEach(() => {
  mounted?.dispose();
  mounted = undefined;
});

// the arrangements an app would offer: the shell's own default, and Notes at the left edge
const arrange = (fn?: (s: ShellModel) => void) => {
  const s = new ShellModel({ parts: standardParts(), moves: 'all' });
  const views = ['files', 'properties', 'notes', 'outline'];
  s.registerViews(views.map((id) => probeView(id, id === 'files' || id === 'properties' ? { home: 'left' } : {}).def));
  s.show('files');
  s.show('notes');
  fn?.(s);
  return s.save();
};
const two = [
  { id: 'default', label: 'Default', layout: arrange() },
  {
    id: 'notes-left',
    label: 'Notes at the left',
    layout: arrange((s) => s.move('notes', { kind: 'edge', home: 'left' })),
  },
];
const mount = (options: ShellOptions = {}, extra: Record<string, object> = {}) =>
  (mounted = mountDocked({ moves: 'all', layouts: two, ...options }, extra));
const ids = (m: Mounted, ref = 'files') => viewMenu(m.shell, ref).map((i) => i.id);
const row = (m: Mounted, id: string, ref = 'files') => viewMenu(m.shell, ref).find((i) => i.id === id)!;
const groupOf = (m: Mounted, ref: string) => findView(m.shell.layout.value, ref)!.group;

describe('⋯’s layout rows', () => {
  it('in the header’s order: Fold, Move to, Float, Dock right, Remove from layout, Reset location, Layouts, Reset layout, Put back', () => {
    const m = mount();
    m.shell.move('outline', { kind: 'float', rect: { x: 10, y: 10, width: 200, height: 150 } });
    m.shell.close('outline');
    flush();
    const order = ['fold', 'move-to', 'float', 'dock', 'hide', 'reset-location', 'layouts', 'reset', 'put-back'];
    expect(ids(m).filter((i) => order.includes(i))).toEqual(order);
    const labels = viewMenu(m.shell, 'files')
      .filter((i) => order.includes(i.id))
      .map((i) => i.label);
    expect(labels).toEqual([
      'Fold',
      'Move to',
      'Float',
      'Dock right',
      'Remove from layout',
      'Reset location',
      'Layouts',
      'Reset layout',
      'Put back',
    ]);
  });

  it('the same rows in a tab’s and a rail button’s menu, in a pane’s', () => {
    const m = mount();
    const rail = railMenu(m.shell, 'outline').map((i) => i.id);
    expect(rail.slice(rail.indexOf('hide-rail'))).toEqual(['hide-rail', 'reset-location', 'layouts', 'reset']);
    m.shell.move('files', { kind: 'region', side: 'right' });
    flush();
    const pane = paneMenu(m.shell, 'files').map((i) => i.id);
    expect(pane.slice(pane.indexOf('close'))).toEqual(['close', 'reset-location', 'layouts', 'reset']);
  });

  it('Reset location is greyed with its reason at its place, and runs as the person’s, one undo step, once it is not', () => {
    const m = mount();
    expect(row(m, 'reset-location').reason).toBe(m.shell.labels.atHome('Files'));
    m.shell.move('files', { kind: 'float', rect: { x: 10, y: 10, width: 200, height: 150 } });
    flush();
    const r = row(m, 'reset-location');
    expect(r.reason).toBeUndefined();
    const undoable = m.shell.canUndoLayout.value;
    r.run!();
    expect(findView(m.shell.layout.value, 'files')!.window).toBeUndefined();
    expect(m.shell.canUndoLayout.value).toBe(true);
    m.shell.undoLayout();
    expect(findView(m.shell.layout.value, 'files')!.window).toBeDefined();
    expect(undoable).toBe(false);
  });

  it('Layouts › lists the app’s named layouts, each applying one, undoable; Reset layout resets', () => {
    const m = mount();
    const layouts = row(m, 'layouts');
    expect(submenuRows(layouts).map((i) => i.label)).toEqual(['Default', 'Notes at the left']);
    const before = m.shell.layout.value;
    submenuRows(layouts)[1].run!();
    expect(m.shell.layout.value).not.toBe(before);
    expect(m.shell.canUndoLayout.value).toBe(true);
    m.shell.undoLayout();
    expect(m.shell.layout.value).toEqual(before);
    m.shell.move('files', { kind: 'float', rect: { x: 10, y: 10, width: 200, height: 150 } });
    flush();
    row(m, 'reset').run!();
    expect(findView(m.shell.layout.value, 'files')!.window).toBeUndefined();
    m.shell.undoLayout();
    expect(findView(m.shell.layout.value, 'files')!.window).toBeDefined();
    expect(groupOf(m, 'notes')).toBeDefined();
  });

  const marked = (m: Mounted) =>
    submenuRows(row(m, 'layouts'))
      .filter((i) => i.on)
      .map((i) => i.id);

  it('Layouts › marks the layout applied (a radio row checked) until the person edits the layout, then none', () => {
    const m = mount();
    // a fresh start is the default layout
    expect(marked(m)).toEqual(['layout:default']);
    submenuRows(row(m, 'layouts'))[1].run!();
    expect(marked(m)).toEqual(['layout:notes-left']);
    // the person's edit: none is marked
    m.shell.move('files', { kind: 'float', rect: { x: 10, y: 10, width: 200, height: 150 } }, { by: 'person' });
    flush();
    expect(marked(m)).toEqual([]);
    // applied again: marked again; another one moves the mark
    submenuRows(row(m, 'layouts'))[1].run!();
    expect(marked(m)).toEqual(['layout:notes-left']);
    submenuRows(row(m, 'layouts'))[0].run!();
    expect(marked(m)).toEqual(['layout:default']);
    // a reset is the default layout
    submenuRows(row(m, 'layouts'))[1].run!();
    row(m, 'reset').run!();
    expect(marked(m)).toEqual(['layout:default']);
  });

  it('Layouts › the mark is not marked on a stored start, and goes with a restore', () => {
    const m = mount({ layout: two[1].layout });
    expect(marked(m)).toEqual([]);
    submenuRows(row(m, 'layouts'))[1].run!();
    expect(marked(m)).toEqual(['layout:notes-left']);
    m.shell.restore(two[0].layout);
    expect(marked(m)).toEqual([]);
  });

  it('Layouts › the mark stays through writes the person did not make: a late view, a part’s fold, a resize of the area, the app’s own moves', () => {
    const m = mount();
    submenuRows(row(m, 'layouts'))[1].run!();
    m.shell.move('notes', { kind: 'float', rect: { x: 10, y: 10, width: 400, height: 300 } });
    m.shell.registerViews([probeView('late', { home: 'left' }).def]);
    flush();
    expect(marked(m)).toEqual(['layout:notes-left']);
    m.shell.rest('left');
    flush();
    expect(marked(m)).toEqual(['layout:notes-left']);
    m.shell.setArea(300, 200);
    flush();
    expect(marked(m)).toEqual(['layout:notes-left']);
    m.shell.show('outline');
    expect(marked(m)).toEqual(['layout:notes-left']);
  });

  it.each([
    [
      'a move',
      (s: ShellModel) =>
        s.move('files', { kind: 'float', rect: { x: 5, y: 5, width: 200, height: 150 } }, { by: 'person' }),
    ],
    ['a fold', (s: ShellModel) => s.toggleFold('left', { by: 'person' })],
    ['a resize', (s: ShellModel) => s.resize('right', 260, { by: 'person' })],
    ['a close', (s: ShellModel) => s.close('files', { by: 'person' })],
    [
      'an undo',
      (s: ShellModel) => (
        s.move('files', { kind: 'float', rect: { x: 5, y: 5, width: 200, height: 150 } }, { by: 'person' }),
        s.undoLayout()
      ),
    ],
  ])('Layouts › the person’s %s clears the mark', (_, edit) => {
    const m = mount();
    m.shell.setWidth(1000);
    submenuRows(row(m, 'layouts'))[1].run!();
    expect(marked(m)).toEqual(['layout:notes-left']);
    edit(m.shell);
    flush();
    expect(marked(m)).toEqual([]);
  });

  it('Layouts › shows with two or more layouts only', () => {
    expect(ids(mount())).toContain('layouts');
    mounted?.dispose();
    expect(ids(mount({ layouts: [two[0]] }))).not.toContain('layouts');
    mounted?.dispose();
    expect(ids(mount({ layouts: undefined }))).not.toContain('layouts');
  });

  it('gated as the rest: a fixed view has no Reset location, a locked layout none of the three', () => {
    const m = mount({ moves: 'chosen' }, { files: { moves: true } });
    expect(ids(m, 'files')).toContain('reset-location');
    expect(ids(m, 'properties')).not.toContain('reset-location');
    expect(ids(m, 'properties')).toEqual(expect.arrayContaining(['layouts', 'reset']));
    m.shell.locked.set(true);
    const locked = ids(m, 'files');
    for (const id of ['reset-location', 'layouts', 'reset']) expect(locked).not.toContain(id);
  });
});
