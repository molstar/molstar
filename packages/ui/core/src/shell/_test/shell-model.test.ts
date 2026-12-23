/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { describe, expect, it } from 'vitest';
import { listen } from '@molstar/core/reactive';
import {
  dockedGroups,
  edgeOf,
  findView,
  MinGroupSize,
  MinPaneSize,
  MinMainSize,
  RailWidth,
  RightGroup,
  railGroup,
  rightColumn,
  type ShellLayout,
  stacked,
} from '../layout.js';
import { isFolded } from '../folds.js';
import { shellCommands } from '../shell-commands.js';
import { DefaultShellLabels } from '../shell-labels.js';
import { isOn } from '../../commands/toggle.js';
import { ShellModel, type ShellOptions, type ShellViewDef } from '../shell-model.js';
import { standardParts } from '../standard-parts.js';

const view = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
  id,
  title: id,
  icon: 'box',
  render: { mount: () => () => {} },
  ...extra,
});

function shell() {
  const s = new ShellModel({ parts: standardParts() });
  s.setArea(1000, 700);
  s.registerViews([
    view('home', { order: 0, place: 'head' }),
    view('settings', { order: 10, place: 'foot' }),
    view('layers', { order: 1 }),
    view('export', { home: 'card' }),
    view('inspector', { home: 'page' }),
    view('confirm', { home: 'modal' }),
    view('plot', { home: 'float', instances: 'many', size: { width: 400, height: 300 } }),
  ]);
  return s;
}

describe('ShellModel', () => {
  it('places docked views in their home group by order, folded until one is shown', () => {
    const s = shell();
    const right = railGroup(s.layout.value)!;
    expect(right.id).toBe(RightGroup);
    expect(right.views).toEqual(['home', 'layers', 'settings']);
    expect(right.fold?.by).toBe('part');
    s.show('layers');
    expect(railGroup(s.layout.value)).toMatchObject({ active: 'layers' });
    expect(railGroup(s.layout.value)!.fold).toBeUndefined();
  });

  it('a press on the open view folds the group; another press opens it', () => {
    const s = shell();
    s.show('home');
    s.select('home');
    expect(railGroup(s.layout.value)!.fold?.by).toBe('person');
    s.select('home');
    expect(railGroup(s.layout.value)!.fold).toBeUndefined();
    s.select('layers');
    expect(railGroup(s.layout.value)!.active).toBe('layers');
  });

  it('every docked group folds: a group left of the main area folds, a restore keeps it folded', () => {
    const s = shell();
    s.move('layers', { kind: 'split', node: 'main', side: 'left' });
    s.show('layers');
    const id = findView(s.layout.value, 'layers')!.group.id;
    expect(id).not.toBe(RightGroup);
    s.select('layers');
    expect(findView(s.layout.value, 'layers')!.group.fold).toEqual({ by: 'person' });
    const stored = s.save();
    s.unfold(id);
    expect(s.restore(stored)).toBe(true);
    expect(findView(s.layout.value, 'layers')!.group.fold).toEqual({ by: 'person' });
    // a lower group folds on its own, to its header
    s.show('home');
    s.splitBelow('settings');
    const lower = findView(s.layout.value, 'settings')!.group.id;
    s.fold(lower);
    expect(findView(s.layout.value, 'settings')!.group.fold).toEqual({ by: 'person' });
    expect(railGroup(s.layout.value)!.fold).toBeUndefined();
  });

  it('fold by the person from open only; unfold with a view, whoever folded it; toggleFold', () => {
    const s = shell();
    // folded by its part (placed, nothing opened): the person's fold leaves it as it is
    s.fold(RightGroup);
    expect(railGroup(s.layout.value)!.fold).toEqual({ by: 'part' });
    s.unfold(RightGroup, 'layers');
    expect(railGroup(s.layout.value)!.active).toBe('layers');
    expect(railGroup(s.layout.value)!.fold).toBeUndefined();
    s.fold(RightGroup);
    expect(railGroup(s.layout.value)!.fold).toEqual({ by: 'person' });
    s.toggleFold(RightGroup);
    expect(railGroup(s.layout.value)!.fold).toBeUndefined();
    s.toggleFold(RightGroup);
    expect(railGroup(s.layout.value)!.fold).toEqual({ by: 'person' });
    // a group that does not fold (a pane of the main area) stays as it is
    s.split('layers', 'right');
    const pane = findView(s.layout.value, 'layers')!.group.id;
    const before = s.layout.value;
    s.fold(pane);
    expect(s.layout.value).toBe(before);
  });

  it('rest and wake are the part’s: wake unfolds what it rested, never the person’s fold', () => {
    const s = shell();
    s.show('layers');
    s.rest(RightGroup);
    expect(railGroup(s.layout.value)!.fold).toEqual({ by: 'part' });
    s.wake(RightGroup);
    expect(railGroup(s.layout.value)!.fold).toBeUndefined();
    s.fold(RightGroup);
    s.wake(RightGroup);
    expect(railGroup(s.layout.value)!.fold).toEqual({ by: 'person' });
    // resting a folded group keeps who folded it
    s.rest(RightGroup);
    expect(railGroup(s.layout.value)!.fold).toEqual({ by: 'person' });
  });

  it('reveal: back from hidden, through a folded column, active; a view in a window raises', () => {
    const s = shell();
    s.show('layers');
    s.splitBelow('settings');
    const lower = findView(s.layout.value, 'settings')!.group.id;
    s.fold(lower);
    s.fold(RightGroup);
    s.close('settings');
    s.reveal('settings');
    const l = s.layout.value;
    expect(railGroup(l)!.fold).toBeUndefined();
    expect(findView(l, 'settings')!.group).toMatchObject({ id: lower, active: 'settings' });
    expect(findView(l, 'settings')!.group.fold).toBeUndefined();
    expect(l.hidden).not.toContain('settings');
    // unfold of a lower group unfolds its column too
    s.fold(RightGroup);
    s.unfold(lower);
    expect(railGroup(s.layout.value)!.fold).toBeUndefined();
    s.show('plot', { key: 'a' });
    s.show('plot', { key: 'b' });
    const a = findView(s.layout.value, 'plot#a')!.window!;
    expect(a.z).toBeLessThan(findView(s.layout.value, 'plot#b')!.window!.z);
    s.reveal('plot#a');
    expect(findView(s.layout.value, 'plot#a')!.window!.z).toBeGreaterThan(
      findView(s.layout.value, 'plot#b')!.window!.z,
    );
  });

  it('the default layout folds nothing at the left and the bottom: made at registration, they start open', () => {
    const s = new ShellModel({ parts: standardParts() });
    s.registerViews([view('home', { order: 0 }), view('files', { home: 'left' }), view('output', { home: 'bottom' })]);
    const l = s.layout.value;
    expect(edgeOf(l, 'left')).toMatchObject({ id: 'left', active: 'files' });
    expect((edgeOf(l, 'left') as { fold?: unknown }).fold).toBeUndefined();
    expect((edgeOf(l, 'bottom') as { fold?: unknown }).fold).toBeUndefined();
    // the right column as it was: placed before anything opened it, folded by its part (the rail shows)
    expect(railGroup(l)!.fold).toEqual({ by: 'part' });
    // a part's fold only by `rest`
    s.rest('left');
    expect((edgeOf(s.layout.value, 'left') as { fold?: unknown }).fold).toEqual({ by: 'part' });
  });

  it('only a group with a fold place folds: one outside the edge containers, or beside the bottom’s head, never', () => {
    const s = new ShellModel({ parts: standardParts(), moves: 'all' });
    s.setArea(1000, 700);
    s.registerViews([
      view('home', { order: 0 }),
      view('tools', { home: 'mytools' }),
      view('output', { home: 'bottom', order: 0 }),
      view('notes', { home: 'bottom', order: 1 }),
    ]);
    // a custom home: made beside the main area, outside the edge containers; no part fold, and the person's refused
    const tools = findView(s.layout.value, 'tools')!.group;
    expect(tools.fold).toBeUndefined();
    s.fold(tools.id);
    expect(findView(s.layout.value, 'tools')!.group.fold).toBeUndefined();
    // a bottom group beside the bottom's head does not fold
    s.move('notes', { kind: 'split', node: 'bottom', side: 'right' });
    const side = findView(s.layout.value, 'notes')!.group.id;
    expect(side).not.toBe('bottom');
    s.fold(side);
    expect(findView(s.layout.value, 'notes')!.group.fold).toBeUndefined();
    // a stored layout holding such a fold comes back without it
    const stored = JSON.parse(JSON.stringify(s.save()));
    const mark = (n: { kind: string; id: string; children?: unknown[]; fold?: unknown }): void => {
      if (n.kind === 'group' && n.id === tools.id) n.fold = { by: 'person' };
      for (const c of (n.children ?? []) as (typeof n)[]) mark(c);
    };
    mark(stored.root);
    expect(s.restore(stored)).toBe(true);
    expect(findView(s.layout.value, 'tools')!.group.fold).toBeUndefined();
  });

  it('a person’s move into a folded column unfolds it (an explicit act); an app’s keeps the fold', () => {
    const make = () => {
      const s = new ShellModel({ parts: standardParts(), moves: 'all' });
      s.setArea(1000, 700);
      s.registerViews([view('home', { order: 0 }), view('files', { home: 'left' }), view('notes', { home: 'left' })]);
      // the right group folded by its part (nothing opened it)
      expect(railGroup(s.layout.value)!.fold).toEqual({ by: 'part' });
      return s;
    };
    const s = make();
    expect(s.move('files', { kind: 'edge', home: 'right' }, { by: 'person' })).toBeUndefined();
    // the rail's group stays rested (a rest is its group's own: shell §2, Folds), Files' group open under it
    expect(railGroup(s.layout.value)!.fold).toEqual({ by: 'part' });
    expect(findView(s.layout.value, 'files')!.group.fold).toBeUndefined();
    expect(isFolded(s.layout.value, findView(s.layout.value, 'files')!.group.id)).toBe(false);
    // a split below the rail's group, the column folded by the person
    s.fold(RightGroup);
    expect(railGroup(s.layout.value)!.fold).toEqual({ by: 'person' });
    expect(s.move('notes', { kind: 'split', node: RightGroup, side: 'bottom' }, { by: 'person' })).toBeUndefined();
    expect(railGroup(s.layout.value)!.fold).toBeUndefined();
    // the app's move keeps the fold
    const t = make();
    expect(t.move('files', { kind: 'edge', home: 'right' })).toBeUndefined();
    expect(railGroup(t.layout.value)!.fold).toEqual({ by: 'part' });
  });

  it('resetLocation into a lower group of a folded column unfolds the column, as show does', () => {
    const views = [view('home', { order: 0 }), view('layers', { order: 1 }), view('notes', { order: 2 })];
    const a = new ShellModel({ parts: standardParts(), moves: 'all' });
    a.registerViews(views);
    a.show('home');
    a.splitBelow('notes');
    a.move('layers', { kind: 'tab', group: findView(a.layout.value, 'notes')!.group.id });
    const arranged = a.save();
    const s = new ShellModel({
      parts: standardParts(),
      moves: 'all',
      layouts: [{ id: 'split', label: 'Split', layout: arranged }],
    });
    s.setArea(1000, 700);
    s.registerViews(views);
    const lower = findView(s.layout.value, 'notes')!.group.id;
    expect(lower).not.toBe(RightGroup);
    s.move('notes', { kind: 'tab', group: RightGroup });
    s.fold(RightGroup);
    expect(s.resetLocation('notes')).toBeUndefined();
    const l = s.layout.value;
    expect(findView(l, 'notes')!.group.id).not.toBe(RightGroup);
    expect(railGroup(l)!.fold).toBeUndefined();
  });

  it('homes at the left, the right and the bottom: each made at its side, at its size, clamped by the main area', () => {
    const s = new ShellModel({ parts: standardParts(), sizes: { left: 300, right: 500, bottom: 200 } });
    s.registerViews([
      view('home', { order: 0 }),
      view('files', { home: 'left' }),
      view('output', { home: 'bottom', order: 0 }),
      view('notes', { home: 'bottom', order: 1 }),
    ]);
    const l = s.layout.value;
    expect(edgeOf(l, 'left')).toMatchObject({ id: 'left', views: ['files'], size: 300 });
    expect(edgeOf(l, 'right')).toMatchObject({ id: RightGroup, views: ['home'], size: 500 });
    expect(edgeOf(l, 'bottom')).toMatchObject({ id: 'bottom', views: ['output', 'notes'], size: 200 });
    // a narrower shell: the columns give way so the main area keeps its least width, the largest first
    s.setWidth(1000);
    const left = edgeOf(s.layout.value, 'left') as { size: number };
    const right = edgeOf(s.layout.value, 'right') as { size: number };
    expect(left.size + right.size).toBe(1000 - RailWidth - MinMainSize);
    expect(left.size).toBe(300);
    s.setWidth(400);
    expect((edgeOf(s.layout.value, 'left') as { size: number }).size).toBe(MinGroupSize);
    // what gave way comes back as it widens
    s.setWidth(2000);
    expect((edgeOf(s.layout.value, 'right') as { size: number }).size).toBe(500);
  });

  it('a bottom group’s height is any px down to a pane’s least (a height, not a column’s least width)', () => {
    const s = new ShellModel({ parts: standardParts(), sizes: { bottom: 100 } });
    s.registerViews([view('home', { order: 0 }), view('output', { home: 'bottom' })]);
    expect(edgeOf(s.layout.value, 'bottom')).toMatchObject({ size: 100 });
    s.resize('bottom', 20);
    expect(edgeOf(s.layout.value, 'bottom')).toMatchObject({ size: MinPaneSize });
    // a group in a side column: a height too
    s.move('output', { kind: 'split', node: RightGroup, side: 'bottom', size: 90 });
    expect(findView(s.layout.value, 'output')!.group.size).toBe(90);
    // a column's width keeps its least
    s.resize(edgeOf(s.layout.value, 'right')!.id, 20);
    expect((edgeOf(s.layout.value, 'right') as { size: number }).size).toBe(MinGroupSize);
  });

  it('cards, pages and modals open in their layers; a page closes a card, a docked view leaves a card', () => {
    const s = shell();
    s.show('export', { section: 'image' });
    expect(s.card.value?.ref).toBe('export');
    expect(s.focus('export').value).toBe('image');
    s.show('inspector');
    expect(s.card.value).toBeUndefined();
    expect(s.page.value?.ref).toBe('inspector');
    s.show('export');
    s.show('layers');
    expect(s.card.value).toBeUndefined();
    s.show('confirm');
    expect(s.modal.value?.ref).toBe('confirm');
    s.close('confirm');
    expect(s.modal.value).toBeUndefined();
  });

  it('instances open as windows by key, each with its own subject, cascaded; closing one leaves the other', () => {
    const s = shell();
    s.show('plot', { key: 'a', subject: 'sample A' });
    s.show('plot', { key: 'b', subject: 'sample B' });
    const windows = stacked(s.layout.value);
    expect(windows.map((w) => w.group.views[0])).toEqual(['plot#a', 'plot#b']);
    expect(windows[0].rect).toMatchObject({ width: 400, height: 300 });
    expect(windows[1].rect.x - windows[0].rect.x).toBe(24);
    expect(s.subject('plot#b').value).toBe('sample B');
    s.show('plot', { key: 'a' });
    expect(stacked(s.layout.value).map((w) => w.group.views[0])).toEqual(['plot#b', 'plot#a']);
    s.close('plot#a');
    expect(findView(s.layout.value, 'plot#a')).toBeUndefined();
    expect(findView(s.layout.value, 'plot#b')).toBeDefined();
  });

  it('pops a docked view out and docks it back; closing a popped-out view hides it in its window', () => {
    const s = shell();
    s.show('layers');
    s.float('layers');
    expect(findView(s.layout.value, 'layers')?.window).toBeDefined();
    s.dock('layers');
    expect(findView(s.layout.value, 'layers')?.group.id).toBe(RightGroup);
    s.float('layers');
    s.close('layers');
    // one close rule (docking L2): where the person put it is its place
    expect(findView(s.layout.value, 'layers')?.window).toBeDefined();
    expect(s.layout.value.hidden).toEqual(['layers']);
    s.show('layers');
    expect(s.layout.value.hidden).toEqual([]);
    expect(findView(s.layout.value, 'layers')?.window).toBeDefined();
  });

  it('one close rule: ✕ hides a view where it is, in every place, and Put back returns it there', () => {
    const s = new ShellModel({ parts: standardParts(), moves: 'all' });
    s.setArea(1000, 700);
    s.registerViews([
      view('home', { order: 0 }),
      view('layers', { order: 1 }),
      view('notes', { order: 2 }),
      view('output', { home: 'bottom' }),
      view('plot', { order: 3 }),
      view('scratch', { order: 4 }),
    ]);
    s.show('layers');
    s.splitBelow('notes');
    s.split('plot', 'right');
    s.float('scratch');
    const places = ['layers', 'notes', 'output', 'plot', 'scratch'].map((r) => [
      r,
      findView(s.layout.value, r)!.group.id,
    ]);
    // the rail's group, a lower group, the bottom edge, a region pane, a window
    expect(places[0][1]).toBe(RightGroup);
    expect(edgeOf(s.layout.value, 'bottom')).toMatchObject({ views: ['output'] });
    expect(findView(s.layout.value, 'scratch')!.window).toBeDefined();
    for (const [ref, group] of places) {
      s.close(ref, { by: 'person' });
      expect(s.layout.value.hidden, ref).toContain(ref);
      // its place kept: a group of only hidden views stays (a hidden place)
      expect(findView(s.layout.value, ref)?.group.id, ref).toBe(group);
      expect(railGroup(s.layout.value)!.fold, ref).toBeUndefined();
    }
    for (const [ref, group] of places) {
      s.show(ref);
      expect(findView(s.layout.value, ref)?.group.id, ref).toBe(group);
      expect(s.shows(ref), ref).toBe(true);
    }
    expect(s.layout.value.hidden).toEqual([]);
  });

  it('splits below, moves up and down in the column', () => {
    const s = shell();
    s.show('layers');
    s.splitBelow('settings');
    const column = rightColumn(s.layout.value)!;
    expect(column.kind).toBe('split');
    const groups = dockedGroups(s.layout.value);
    expect(groups.map((g) => g.views)).toEqual([['home', 'layers'], ['settings']]);
    s.moveInColumn('home', 1);
    expect(dockedGroups(s.layout.value).map((g) => g.views)).toEqual([['layers'], ['settings', 'home']]);
    expect(railGroup(s.layout.value)!.views).toEqual(['layers']);
  });

  it('keeps windows inside the main area as it shrinks', () => {
    const s = shell();
    s.show('plot', { key: 'a' });
    const id = stacked(s.layout.value)[0].group.id;
    s.setWindowRect(id, { x: 700, y: 500, width: 400, height: 300 });
    expect(stacked(s.layout.value)[0].rect).toMatchObject({ x: 600, y: 400 });
    s.setArea(500, 400);
    expect(stacked(s.layout.value)[0].rect).toEqual({ x: 100, y: 100, width: 400, height: 300 });
  });

  it('saves and restores the layout; a stored layout keeps where views were, new views go home', () => {
    const s = shell();
    s.show('layers');
    s.float('layers');
    const saved = JSON.parse(JSON.stringify(s.save()));
    const t = new ShellModel({ parts: standardParts() });
    expect(t.restore(saved)).toBe(true);
    t.registerViews([view('home'), view('layers'), view('settings'), view('help')]);
    expect(findView(t.layout.value, 'layers')?.window).toBeDefined();
    expect(findView(t.layout.value, 'help')?.group.id).toBe(RightGroup);
    expect(t.restore({ version: 99 })).toBe(false);
  });

  it('a fold is kept with who made it (version 2); a version-1 layout is refused, the current or default kept', () => {
    const s = shell();
    s.show('layers');
    s.fold(RightGroup);
    const saved = JSON.parse(JSON.stringify(s.save()));
    expect(saved.version).toBe(2);
    const t = new ShellModel({ parts: standardParts() });
    expect(t.restore(saved)).toBe(true);
    expect(railGroup(t.layout.value)!.fold).toEqual({ by: 'person' });
    // the same value as version 1 wrote it (`collapsed`): refused, in one place (`validateLayout`)
    const right = saved.root.children[1];
    const v1 = {
      ...saved,
      version: 1,
      root: { ...saved.root, children: [saved.root.children[0], { ...right, fold: undefined, collapsed: true }] },
    };
    const before = t.layout.value;
    expect(t.restore(v1)).toBe(false);
    expect(t.layout.value).toBe(before);
    expect(new ShellModel({ parts: standardParts(), layout: v1 }).layout.value.root).toEqual({
      kind: 'main',
      id: 'main',
    });
  });

  it('a view that is not remembered is left out of the saved layout', () => {
    const s = new ShellModel({ parts: standardParts() });
    s.registerViews([view('home'), view('scratch', { home: 'float', remember: false })]);
    s.show('scratch');
    expect(findView(s.layout.value, 'scratch')).toBeDefined();
    expect(findView(s.save(), 'scratch')).toBeUndefined();
  });

  it('resets the layout: every view home, nothing hidden, no windows', () => {
    const s = shell();
    s.close('home');
    s.show('plot', { key: 'a' });
    s.splitBelow('settings');
    s.resetLayout();
    expect(s.layout.value.windows).toEqual([]);
    expect(s.layout.value.hidden).toEqual([]);
    expect(dockedGroups(s.layout.value).map((g) => g.views)).toEqual([['home', 'layers', 'settings']]);
  });

  it('modes: auto follows the width; embedded starts with the rail hidden', () => {
    const s = shell();
    s.setWidth(1200);
    expect(s.mode.value).toBe('desktop');
    s.setWidth(600);
    expect(s.mode.value).toBe('compact');
    const e = new ShellModel({ parts: standardParts(), mode: 'embedded' });
    expect(e.mode.value).toBe('embedded');
    expect(e.railShown.value).toBe(false);
  });

  it('the mode picked at run time (v5 controls display): compact or desktop at any width, auto by the width again', () => {
    const s = shell();
    s.setWidth(1200);
    s.setModeOption('compact');
    expect(s.mode.value).toBe('compact');
    s.setWidth(600);
    s.setModeOption('desktop');
    expect(s.mode.value).toBe('desktop');
    s.setModeOption('auto');
    expect([s.modeOption.value, s.mode.value]).toEqual(['auto', 'compact']);
  });

  it('an unregistered view keeps its place; its layers close', () => {
    const s = shell();
    const undo = s.registerViews([view('extra', { order: 5 }), view('extra-card', { home: 'card' })]);
    s.show('extra-card');
    undo();
    expect(s.view('extra')).toBeUndefined();
    expect(s.card.value).toBeUndefined();
    expect(findView(s.layout.value, 'extra')).toBeDefined();
  });

  it('sections by slot and order; rail items', () => {
    const s = shell();
    const r = { mount: () => () => {} };
    const undo = s.registerSections([
      { id: 'b', slot: 'export', title: 'B', order: 2, render: r },
      { id: 'a', slot: 'export', title: 'A', order: 1, render: r },
      { id: 'c', slot: 'other', title: 'C', render: r },
    ]);
    expect(s.sections('export').value.map((x) => x.id)).toEqual(['a', 'b']);
    undo();
    expect(s.sections('export').value).toEqual([]);
  });
});

describe('ShellModel: chosen views and locks (docking L1)', () => {
  const rect = { x: 0, y: 0, width: 300, height: 200 };
  const moving = (options = {}) => {
    const s = new ShellModel({ parts: standardParts(), ...options });
    s.registerViews([
      view('home', { order: 0 }),
      view('layers', { order: 1 }),
      view('notes', { order: 2, moves: true }),
      view('plot', { order: 3, home: 'bottom', moves: { float: false, join: false } }),
    ]);
    return s;
  };

  it('chosen (the default): only views that opt in move by the person; the app moves any', () => {
    const s = moving();
    expect([s.mayMove('layers'), s.mayMove('notes')]).toEqual([false, true]);
    const before = s.layout.value;
    expect(s.move('layers', { kind: 'float', rect }, { by: 'person' })).toEqual({
      refused: 'cannotMove',
      ref: 'layers',
    });
    s.float('layers', undefined, { by: 'person' });
    expect(s.layout.value).toBe(before);
    expect(s.move('notes', { kind: 'float', rect }, { by: 'person' })).toBeUndefined();
    expect(findView(s.layout.value, 'notes')!.window).toBeDefined();
    // the app's own call: any view where the app says
    expect(s.move('layers', { kind: 'float', rect })).toBeUndefined();
    s.dock('layers');
    expect(findView(s.layout.value, 'layers')!.group.id).toBe(RightGroup);
    // `all`: every view
    expect(moving({ moves: 'all' }).mayMove('layers')).toBe(true);
  });

  it('a view’s moves object holds for every move, the app’s too; join: false refuses joins both ways', () => {
    const s = moving();
    expect(s.move('plot', { kind: 'float', rect })).toEqual({ refused: 'cannotMove', ref: 'plot' });
    expect(s.move('plot', { kind: 'float', rect }, { by: 'person' })).toEqual({ refused: 'cannotMove', ref: 'plot' });
    // stands alone: joins none, none joins it
    expect(s.move('plot', { kind: 'tab', group: RightGroup })).toEqual({ refused: 'standsAlone', ref: 'plot' });
    const bottom = findView(s.layout.value, 'plot')!.group.id;
    expect(s.move('notes', { kind: 'tab', group: bottom })).toEqual({ refused: 'standsAlone', ref: 'plot' });
    expect(s.move('notes', { kind: 'edge', home: 'bottom' })).toEqual({ refused: 'standsAlone', ref: 'plot' });
    s.dock('notes', bottom);
    expect(findView(s.layout.value, 'notes')!.group.id).toBe(RightGroup);
    // its own splits and edges stay
    expect(s.move('plot', { kind: 'edge', home: 'left' })).toBeUndefined();
  });

  it('locked: the person moves nothing and the layout commands are refused; the app still moves', () => {
    const s = moving({ locked: true });
    expect(s.locked.value).toBe(true);
    expect(s.mayMove('notes')).toBe(false);
    expect(s.move('notes', { kind: 'float', rect }, { by: 'person' })).toEqual({ refused: 'layoutLocked' });
    expect(s.move('notes', { kind: 'float', rect })).toBeUndefined();
    // the person's run of a layout command is refused; the app's own run (no origin) is the app's
    const reset = shellCommands(s).find((c) => c.id === 'view.reset-layout')!;
    const signal = new AbortController().signal;
    const floated = s.layout.value;
    expect(reset.run({}, undefined, signal, { origin: 'person' })).toEqual({
      message: s.labels.layoutLocked,
      changed: false,
    });
    expect(s.layout.value).toBe(floated);
    reset.run({}, undefined, signal);
    expect(findView(s.layout.value, 'notes')!.window).toBeUndefined();
    s.locked.set(false);
    expect(s.mayMove('notes')).toBe(true);
    expect(s.move('notes', { kind: 'edge', home: 'left' }, { by: 'person' })).toBeUndefined();
  });

  it('who moves is said by the call, never a mode: an app’s move inside a person’s gesture or act is the app’s', () => {
    const s = moving();
    // a splitter's drag held open across time: an app's move then is no person's, and not part of the drag's rules
    const commit = s.layoutStep();
    expect(s.move('layers', { kind: 'float', rect })).toBeUndefined();
    commit();
    s.dock('layers');
    // an app reacting synchronously to the person's close moves a view the person may not move
    const stop = listen(s.hiddenViews, () => {
      if (s.hiddenViews.value.includes('notes')) s.move('layers', { kind: 'edge', home: 'left' });
    });
    s.close('notes', { by: 'person' });
    stop();
    expect(edgeOf(s.layout.value, 'left')).toMatchObject({ views: ['layers'] });
    // the person's calls say so, and are checked as the person's
    expect(s.move('layers', { kind: 'float', rect }, { by: 'person' })).toEqual({
      refused: 'cannotMove',
      ref: 'layers',
    });
    // no ambient mode on the model
    expect('asPerson' in s || 'personAct' in s).toBe(false);
  });
});

describe('ShellModel: the layout’s undo (docking L2)', () => {
  const rect = { x: 0, y: 0, width: 300, height: 200 };
  const undoing = (options = {}) => {
    const s = new ShellModel({ parts: standardParts(), moves: 'all', ...options });
    s.registerViews([view('home', { order: 0 }), view('layers', { order: 1 }), view('notes', { order: 2 })]);
    s.show('home');
    return s;
  };
  const groupOf = (s: ShellModel, ref: string) => findView(s.layout.value, ref)!;

  it('takes the person’s move back; the app’s calls and a press that shows a view are no steps', () => {
    const s = undoing();
    expect(s.canUndoLayout.value).toBe(false);
    s.move('layers', { kind: 'float', rect }, { by: 'person' });
    expect(groupOf(s, 'layers').window).toBeDefined();
    expect(s.canUndoLayout.value).toBe(true);
    expect(s.undoLayout()).toBe(true);
    expect(groupOf(s, 'layers').group.id).toBe(RightGroup);
    expect(s.canUndoLayout.value).toBe(false);
    // the app's own calls
    s.float('layers');
    s.dock('layers');
    expect(s.canUndoLayout.value).toBe(false);
    // a press on another view shows it: no step; a press on the open one folds: a step
    s.select('notes', { by: 'person' });
    expect(s.canUndoLayout.value).toBe(false);
    s.select('notes', { by: 'person' });
    expect(railGroup(s.layout.value)!.fold).toEqual({ by: 'person' });
    // a close and a put back
    s.close('home', { by: 'person' });
    s.show('home', { by: 'person' });
    expect(s.undoLayout()).toBe(true);
    expect(s.layout.value.hidden).toEqual(['home']);
    expect(s.undoLayout()).toBe(true);
    expect(s.layout.value.hidden).toEqual([]);
    expect(s.undoLayout()).toBe(true);
    expect(railGroup(s.layout.value)!.fold).toBeUndefined();
    expect(s.undoLayout()).toBe(false);
  });

  it('every press that unfolds is a step alike: a rail button’s as the edge’s and the bottom’s', () => {
    const s = undoing();
    s.select('notes', { by: 'person' });
    s.select('notes', { by: 'person' });
    expect(railGroup(s.layout.value)!.fold).toEqual({ by: 'person' });
    expect(s.undoLayout()).toBe(true);
    s.select('notes', { by: 'person' });
    expect(railGroup(s.layout.value)!.fold).toEqual({ by: 'person' });
    expect(s.canUndoLayout.value).toBe(true);
    // a rail button pressed on the folded column: it unfolds, one step
    s.select('home', { by: 'person' });
    expect(railGroup(s.layout.value)!.fold).toBeUndefined();
    expect(s.undoLayout()).toBe(true);
    expect(railGroup(s.layout.value)!.fold).toEqual({ by: 'person' });
  });

  it('an undone value is placed as a restore places it: a view registered after the step keeps its place', () => {
    const s = undoing();
    s.move('layers', { kind: 'float', rect }, { by: 'person' });
    s.registerViews([view('later', { order: 3 })]);
    expect(groupOf(s, 'later').group.id).toBe(RightGroup);
    expect(s.undoLayout()).toBe(true);
    expect(groupOf(s, 'layers').window).toBeUndefined();
    expect(findView(s.layout.value, 'later')?.group.id).toBe(RightGroup);
    // value undo: an app's own move made after the step goes back with it (shell §2, Undo)
    s.move('layers', { kind: 'float', rect }, { by: 'person' });
    s.move('notes', { kind: 'float', rect });
    s.undoLayout();
    expect(groupOf(s, 'notes').window).toBeUndefined();
  });

  it('keeps the last layoutUndoDepth steps; a restore clears them; locked refuses', () => {
    const s = undoing({ layoutUndoDepth: 2 });
    s.move('layers', { kind: 'edge', home: 'left' }, { by: 'person' });
    s.move('notes', { kind: 'edge', home: 'bottom' }, { by: 'person' });
    s.move('layers', { kind: 'float', rect }, { by: 'person' });
    expect([s.undoLayout(), s.undoLayout(), s.undoLayout()]).toEqual([true, true, false]);
    expect(edgeOf(s.layout.value, 'left')).toMatchObject({ views: ['layers'] });
    s.move('notes', { kind: 'float', rect }, { by: 'person' });
    s.locked.set(true);
    expect(s.undoLayout()).toBe(false);
    s.locked.set(false);
    expect(s.restore(s.save())).toBe(true);
    expect(s.canUndoLayout.value).toBe(false);
    expect(s.undoLayout()).toBe(false);
    const none = undoing({ layoutUndoDepth: 0 });
    none.move('layers', { kind: 'float', rect }, { by: 'person' });
    expect(none.canUndoLayout.value).toBe(false);
  });

  it('view.show: a view by its ref, a hidden one put back where it was; an unknown ref refused', async () => {
    const s = new ShellModel({ parts: standardParts(), moves: 'all' });
    s.registerViews([view('home', { order: 0 }), view('layers', { order: 1 })]);
    s.show('layers');
    s.close('layers', { by: 'person' });
    const cmd = shellCommands(s).find((c) => c.id === 'view.show')!;
    const signal = new AbortController().signal;
    await cmd.run({ ref: 'layers' }, undefined, signal, { origin: 'person' });
    expect(s.layout.value.hidden).toEqual([]);
    expect(railGroup(s.layout.value)!.active).toBe('layers');
    expect(await cmd.run({ ref: 'nothing' }, undefined, signal)).toMatchObject({ changed: false });
  });

  it('a toggle’s command says whether it is on', () => {
    const s = undoing();
    for (const id of ['view.expand', 'view.toggle-rail']) {
      const c = shellCommands(s).find((x) => x.id === id)!;
      const before = isOn(c, undefined);
      c.run({}, undefined, new AbortController().signal);
      expect(isOn(c, undefined), id).toBe(!before);
    }
  });

  it('view.undo-layout: mod+alt+z, refused when empty or locked, one step a run (no step of its own)', () => {
    const s = undoing();
    const undo = shellCommands(s).find((c) => c.id === 'view.undo-layout')!;
    expect(undo.shortcut).toEqual({ key: 'z', mod: true, alt: true });
    expect(undo.when!(undefined)).toBe(s.labels.nothingToUndo);
    s.move('layers', { kind: 'float', rect }, { by: 'person' });
    s.move('notes', { kind: 'float', rect }, { by: 'person' });
    expect(undo.when!(undefined)).toBe(true);
    s.locked.set(true);
    expect(undo.when!(undefined)).toBe(s.labels.layoutLocked);
    s.locked.set(false);
    // run by the person: its own write is no step, so a second run goes one further back
    expect(undo.run({}, undefined, new AbortController().signal, { origin: 'person' })).toMatchObject({
      message: s.labels.layoutUndoneMessage,
    });
    expect(groupOf(s, 'notes').window).toBeUndefined();
    undo.run({}, undefined, new AbortController().signal);
    expect(groupOf(s, 'layers').window).toBeUndefined();
    expect(undo.when!(undefined)).toBe(s.labels.nothingToUndo);
  });
});

describe('ShellModel: Expand and Fullscreen, headless', () => {
  it('expands and comes back; showing a docked view leaves it; fullscreen is unavailable without a view', () => {
    const s = shell();
    s.toggleExpanded(true);
    expect(s.expanded.value).toBe(true);
    s.show('layers');
    expect(s.expanded.value).toBe(false);
    s.toggleExpanded();
    expect(s.expanded.value).toBe(true);
    s.toggleExpanded(false);
    expect(s.expanded.value).toBe(false);
    expect(typeof s.fullscreenAvailable.value).toBe('string');
    s.requestFullscreen(true);
    expect(s.fullscreenRequest.value).toBeUndefined();
  });
});

describe('ShellModel: named layouts and resets (shell §2, Persistence)', () => {
  const defs = () => [
    view('home', { order: 0 }),
    view('layers', { order: 1 }),
    view('notes', { order: 2, moves: true }),
    view('plot', { order: 3, home: 'bottom', moves: { float: false, join: false } }),
  ];
  // an arrangement as an app would keep it: a model's saved layout
  const arrangement = (arrange: (s: ShellModel) => void): ShellLayout => {
    const s = new ShellModel({ parts: standardParts(), moves: 'all' });
    s.registerViews(defs());
    arrange(s);
    return s.save();
  };
  const leftLayers = arrangement((s) => s.move('layers', { kind: 'edge', home: 'left' }));
  const layouts = [
    { id: 'default', label: 'Default', layout: arrangement(() => {}) },
    { id: 'left', label: 'Layers left', layout: leftLayers },
  ];
  const withLayouts = (options: ShellOptions = {}) => {
    const s = new ShellModel({ parts: standardParts(), moves: 'all', layouts, ...options });
    s.registerViews(defs());
    return s;
  };
  // a layout with a window and a hidden view, to start from
  const floating = arrangement((s) => {
    s.float('notes');
    s.close('layers');
  });
  const kept = (s: ShellModel) => JSON.stringify(s.save());
  const groupOf = (s: ShellModel, ref: string) => findView(s.layout.value, ref)!.group.id;

  describe('resetLayout', () => {
    it('writes the default layout (the first named one), keeping late views at their homes; the person’s is one undo step', () => {
      const s = withLayouts({ layouts: [layouts[1], layouts[0]] });
      s.registerViews([view('late', { order: 9 })]);
      s.applyLayout('default');
      s.close('notes', { by: 'person' });
      s.float('home', undefined, { by: 'person' });
      const arranged = kept(s);
      expect(s.resetLayout({ by: 'person' })).toBeUndefined();
      expect(groupOf(s, 'layers')).not.toBe(RightGroup);
      expect(groupOf(s, 'late')).toBe(RightGroup);
      expect(s.layout.value.hidden).toEqual([]);
      expect(s.layout.value.windows).toEqual([]);
      expect(s.undoLayout()).toBe(true);
      expect(kept(s)).toBe(arranged);
    });

    it('closes the windows and shows what was hidden, as the shell’s own default does', () => {
      const s = withLayouts({ layouts: [{ id: 'floating', label: 'Floating', layout: floating }] });
      expect(s.layout.value.windows.length).toBe(1);
      s.resetLayout();
      expect(s.layout.value.windows).toEqual([]);
      expect(s.layout.value.hidden).toEqual([]);
      expect(groupOf(s, 'notes')).toBe(RightGroup);
    });

    it('never clears the person’s steps, is refused while locked for the person and as it already is', () => {
      const s = withLayouts();
      expect(s.resetLayout({ by: 'person' })).toEqual({ refused: 'unchanged' });
      expect(s.canUndoLayout.value).toBe(false);
      s.move('notes', { kind: 'float', rect: { x: 0, y: 0, width: 300, height: 200 } }, { by: 'person' });
      s.locked.set(true);
      const l = s.layout.value;
      expect(s.resetLayout({ by: 'person' })).toEqual({ refused: 'layoutLocked' });
      expect(s.layout.value).toBe(l);
      expect(s.resetLayout()).toBeUndefined();
      s.locked.set(false);
      expect(s.canUndoLayout.value).toBe(true);
    });
  });

  describe('resetLocation', () => {
    const rect = { x: 0, y: 0, width: 300, height: 200 };

    it('puts a moved view back in its group there, shown, the rest kept; one undo step', () => {
      const s = withLayouts();
      expect(s.atHome('notes')).toBe(true);
      s.move('notes', { kind: 'edge', home: 'left' }, { by: 'person' });
      s.move('layers', { kind: 'float', rect }, { by: 'person' });
      s.close('notes', { by: 'person' });
      expect(s.atHome('notes')).toBe(false);
      const arranged = kept(s);
      expect(s.resetLocation('notes', { by: 'person' })).toBeUndefined();
      expect(groupOf(s, 'notes')).toBe(RightGroup);
      expect(s.layout.value.hidden).not.toContain('notes');
      expect(s.atHome('notes')).toBe(true);
      // the rest kept
      expect(findView(s.layout.value, 'layers')!.window).toBeDefined();
      expect(s.undoLayout()).toBe(true);
      expect(kept(s)).toBe(arranged);
    });

    it('a view whose group in the default is gone from the layout goes to its def’s home', () => {
      const s = withLayouts({ layouts: [layouts[1], layouts[0]] });
      expect(s.atHome('layers')).toBe(true);
      expect(groupOf(s, 'layers')).not.toBe(RightGroup);
      // its group there (the left column's) is gone once it floats: its def's home is the right group
      s.move('layers', { kind: 'float', rect });
      expect(s.resetLocation('layers')).toBeUndefined();
      expect(groupOf(s, 'layers')).toBe(RightGroup);
      expect(s.atHome('layers')).toBe(false);
    });

    it('a view at its place is refused as unchanged; a fixed view is refused for the person, not the app', () => {
      const s = withLayouts({ moves: 'chosen' });
      expect(s.resetLocation('notes', { by: 'person' })).toEqual({ refused: 'unchanged' });
      expect(s.canUndoLayout.value).toBe(false);
      s.move('layers', { kind: 'float', rect });
      const l = s.layout.value;
      expect(s.resetLocation('layers', { by: 'person' })).toEqual({ refused: 'cannotMove', ref: 'layers' });
      expect(s.layout.value).toBe(l);
      expect(s.resetLocation('layers')).toBeUndefined();
      s.locked.set(true);
      s.move('notes', { kind: 'float', rect });
      expect(s.resetLocation('notes', { by: 'person' })).toEqual({ refused: 'layoutLocked' });
      expect(s.resetLocation('nowhere')).toEqual({ refused: 'nowhere' });
    });
  });

  describe('commands', () => {
    const rect = { x: 0, y: 0, width: 300, height: 200 };
    const signal = new AbortController().signal;
    const person = { origin: 'person' };
    const command = (s: ShellModel, id: string) => shellCommands(s).find((c) => c.id === id)!;

    it('view.reset-layout is undoable and says why nothing changed', () => {
      const s = withLayouts();
      const reset = command(s, 'view.reset-layout');
      expect(reset.run({}, undefined, signal, person)).toMatchObject({
        message: s.labels.layoutUnchanged,
        changed: false,
      });
      s.move('notes', { kind: 'float', rect });
      const floated = kept(s);
      expect(reset.run({}, undefined, signal, person)).toEqual({
        message: s.labels.layoutResetMessage,
        undoable: true,
        changed: true,
      });
      expect(s.undoLayout()).toBe(true);
      expect(kept(s)).toBe(floated);
    });

    it('view.reset-location takes a ref (else the active pane): the person’s is checked, the app’s no origin is not', () => {
      const s = withLayouts({ moves: 'chosen' });
      const reset = command(s, 'view.reset-location');
      s.move('notes', { kind: 'float', rect });
      s.move('layers', { kind: 'float', rect });
      expect(reset.run({ ref: 'layers' }, undefined, signal, person)).toEqual({
        message: s.labels.cannotMove('layers'),
        changed: false,
      });
      expect(reset.run({ ref: 'notes' }, undefined, signal, person)).toEqual({
        message: s.labels.locationResetMessage('notes'),
        undoable: true,
        changed: true,
      });
      expect(reset.run({ ref: 'notes' }, undefined, signal, person)).toEqual({
        message: s.labels.atHome('notes'),
        changed: false,
      });
      expect(reset.run({ ref: 'layers' }, undefined, signal)).toMatchObject({ changed: true });
      expect(reset.run({ ref: 'nope' }, undefined, signal)).toEqual({ message: s.labels.noSuchView, changed: false });
      s.locked.set(true);
      expect(reset.when!(undefined)).toBe(s.labels.layoutLocked);
      s.locked.set(false);
    });

    it('view.layouts is a row a layout in the palette, each applying that layout, refused when locked or already so', () => {
      const s = withLayouts();
      const apply = command(s, 'view.layouts');
      expect(apply.presets!(undefined)).toEqual([
        { id: 'default', title: 'Default', values: { id: 'default' } },
        { id: 'left', title: 'Layers left', values: { id: 'left' } },
      ]);
      expect(apply.when!(undefined)).toBe(true);
      expect(apply.run({ id: 'left' }, undefined, signal, person)).toEqual({
        message: s.labels.layoutAppliedMessage('Layers left'),
        undoable: true,
        changed: true,
      });
      expect(s.canUndoLayout.value).toBe(true);
      expect(apply.run({ id: 'left' }, undefined, signal, person)).toEqual({
        message: s.labels.layoutUnchanged,
        changed: false,
      });
      expect(apply.run({ id: 'x' }, undefined, signal)).toEqual({ message: s.labels.noSuchLayout, changed: false });
      s.locked.set(true);
      expect(apply.when!(undefined)).toBe(s.labels.layoutLocked);
      expect(apply.run({ id: 'default' }, undefined, signal, person)).toEqual({
        message: s.labels.layoutLocked,
        changed: false,
      });
      expect(command(new ShellModel({ parts: standardParts() }), 'view.layouts').when!(undefined)).toBe(
        s.labels.noSuchLayout,
      );
    });
  });

  describe('applyLayout', () => {
    it('lists the layouts, the first the default the shell starts from', () => {
      const s = withLayouts({ layouts: [layouts[1], layouts[0]] });
      expect(s.layouts.map((l) => l.id)).toEqual(['left', 'default']);
      expect(groupOf(s, 'layers')).not.toBe(RightGroup);
      expect(new ShellModel({ parts: standardParts() }).layouts).toEqual([]);
    });

    it('takes a layout; the person’s is one undo step that puts the layout before back', () => {
      const s = withLayouts();
      const before = kept(s);
      expect(s.applyLayout('left', { by: 'person' })).toBeUndefined();
      expect(groupOf(s, 'layers')).not.toBe(RightGroup);
      expect(s.canUndoLayout.value).toBe(true);
      expect(s.undoLayout()).toBe(true);
      expect(kept(s)).toBe(before);
      expect(s.canUndoLayout.value).toBe(false);
    });

    it('the app’s is no step, and never clears the person’s steps', () => {
      const s = withLayouts();
      s.move('notes', { kind: 'float', rect: { x: 0, y: 0, width: 300, height: 200 } }, { by: 'person' });
      expect(s.canUndoLayout.value).toBe(true);
      expect(s.applyLayout('left')).toBeUndefined();
      expect(s.canUndoLayout.value).toBe(true);
      expect(s.undoLayout()).toBe(true);
      expect(s.canUndoLayout.value).toBe(false);
    });

    it('a view registered late, which the layout does not hold, is at its home', () => {
      const s = withLayouts();
      s.registerViews([view('late', { order: 9 })]);
      s.move('late', { kind: 'edge', home: 'left' });
      s.applyLayout('left');
      expect(groupOf(s, 'late')).toBe(RightGroup);
    });

    it('refuses an unknown id, a layout already so, and the person’s while locked', () => {
      const s = withLayouts();
      expect(s.applyLayout('nowhere')).toEqual({ refused: 'nowhere' });
      s.applyLayout('left');
      const l = s.layout.value;
      expect(s.applyLayout('left')).toEqual({ refused: 'unchanged' });
      s.locked.set(true);
      expect(s.applyLayout('default', { by: 'person' })).toEqual({ refused: 'layoutLocked' });
      expect(s.layout.value).toBe(l);
      expect(s.applyLayout('default')).toBeUndefined();
    });
  });
});

describe('ShellModel: a view the person cannot remove (docking L2)', () => {
  const fixed = () => {
    const s = new ShellModel({ parts: standardParts() });
    s.setArea(1000, 700);
    s.registerViews([
      view('home', { order: 0, place: 'head', removable: false }),
      view('layers', { order: 1 }),
      view('stage', { canvas: true, home: 'stage', instances: 'many', removable: false }),
    ]);
    return s;
  };

  it('the person’s close is refused with cannotRemove, the view stays; the app’s close hides it', () => {
    const s = fixed();
    s.show('home');
    expect(s.close('home', { by: 'person' })).toEqual({ refused: 'cannotRemove', ref: 'home' });
    expect(s.layout.value.hidden).toEqual([]);
    expect(s.close('layers', { by: 'person' })).toBeUndefined();
    expect(s.layout.value.hidden).toEqual(['layers']);
    expect(s.close('home')).toBeUndefined();
    expect(s.layout.value.hidden).toContain('home');
  });

  it('view.close-pane run by the person says so; the app’s run closes it', () => {
    const s = fixed();
    s.show('stage', { key: 'a' });
    s.setActivePane('stage#a');
    const close = shellCommands(s).find((c) => c.id === 'view.close-pane')!;
    const signal = new AbortController().signal;
    const r = close.run({}, undefined, signal, { origin: 'person' } as never);
    expect(r).toMatchObject({ message: s.labels.cannotRemove('stage'), changed: false });
    expect(findView(s.layout.value, 'stage#a')).toBeDefined();
    close.run({}, undefined, signal);
    expect(findView(s.layout.value, 'stage#a')).toBeUndefined();
  });
});

describe('the spec’s label list (shell §6)', () => {
  it('names every key of DefaultShellLabels', () => {
    const spec = readFileSync(new URL('../_spec/keyboard-and-labels.md', import.meta.url), 'utf8');
    const labels = spec.slice(spec.indexOf('## 6. Labels'), spec.indexOf('## 7. Configuration'));
    const missing = Object.keys(DefaultShellLabels).filter((k) => !new RegExp(`\\b${k}\\b`).test(labels));
    expect(missing).toEqual([]);
  });
});
