/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { bands } from '../parts/bands.js';
import { compact } from '../parts/compact.js';
import { foldPlace } from '../folds.js';
import { EdgeWidth } from '../free-rect.js';
import {
  allGroups,
  bandOf,
  findView,
  MinGroupSize,
  MinMainSize,
  moveView,
  RightGroup,
  type ShellLayout,
  type ViewRef,
} from '../layout.js';
import { layers } from '../parts/layers.js';
import { placementRows } from '../placement-items.js';
import { placements } from '../parts/placements.js';
import { rail } from '../parts/rail.js';
import { shellCommands } from '../shell-commands.js';
import { ShellModel, type ShellOptions, type ShellViewDef } from '../shell-model.js';
import type { ShellPart } from '../shell-part.js';
import { standardParts } from '../standard-parts.js';
import { railMenu, viewMenu } from '../view-menu.js';
import { windows } from '../parts/windows.js';

const P = { by: 'person' } as const;
const def = (id: string, home?: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
  id,
  title: id,
  icon: 'file',
  home,
  render: undefined as never,
  ...extra,
});
const Views = [
  def('files', 'left'),
  def('notes', 'right'),
  def('tasks', 'right'),
  def('log', 'bottom'),
  def('plot', 'stage'),
  def('guide', 'float'),
  def('strip', 'band'),
  def('about', 'card'),
];
function shell(parts: readonly ShellPart[], options: ShellOptions = {}): ShellModel {
  const s = new ShellModel({ parts, moves: 'all', ...options });
  s.setArea(1000, 700);
  s.setWidth(1400);
  s.registerViews(Views);
  return s;
}
const Ids = ['windows', 'bands', 'layers', 'placements', 'rail', 'compact', 'dragging'] as const;
const without = (id: string) => standardParts().filter((p) => p.id !== id);
const open = (s: ShellModel, ref: ViewRef) => !!findView(s.layout.value, ref) && s.shows(ref);
const plain = (l: ShellLayout) => JSON.parse(JSON.stringify({ ...l, seq: 0 })) as ShellLayout;

describe('a shell of the core alone (shell §2.2)', () => {
  it('docks, moves, folds, splits the main area, holds, undoes and keeps its layout', () => {
    const s = shell([]);
    expect(findView(s.layout.value, 'files')!.group.id).toBe('left');
    s.fold('left', P);
    s.move('log', { kind: 'tab', group: RightGroup }, P);
    s.show('plot');
    expect(findView(s.layout.value, 'log')!.group.id).toBe(RightGroup);
    expect(s.paneNode('plot')).toBeDefined();
    expect(s.contentRect.value.width).toBeLessThan(1000);
    const h = s.hold('tour', (l) => ({ ...l, hidden: ['notes'] }));
    expect(s.shows('notes')).toBe(false);
    h.release();
    expect(s.undoLayout(P)).toBe(true);
    expect(findView(s.layout.value, 'log')!.group.id).toBe('bottom');
    const t = shell([], { layout: s.save() });
    expect(plain(t.save())).toEqual(plain(s.save()));
  });

  it('shows a view of a home it has not at the right, only when asked; closed, it leaves', () => {
    const s = shell([]);
    for (const ref of ['guide', 'strip', 'about']) {
      expect(findView(s.layout.value, ref)).toBeUndefined();
      s.show(ref);
      expect(findView(s.layout.value, ref)!.group.id).toBe(RightGroup);
      expect(open(s, ref)).toBe(true);
      s.close(ref);
      expect(open(s, ref)).toBe(false);
    }
    expect(s.card.value).toBeUndefined();
    expect(s.back()).toBe(false);
  });

  it('says which part is missing where one is used without asking', () => {
    const s = shell([]);
    expect(Ids.filter((id) => s.hasPart(id))).toEqual([]);
    expect(() => s.bands).toThrow('"bands"');
    expect(() => s.placements).toThrow('"placements"');
    expect(s.part('bands')).toBeUndefined();
  });
});

describe('without the rail', () => {
  it('the right column folds to an edge strip, and nothing is kept for a rail', () => {
    const s = shell([], { docking: 'over', sizes: { left: 200, right: 220 } });
    s.show('notes');
    expect(s.freeInsets.value).toMatchObject({ left: 200, right: 220 });
    s.fold(findView(s.layout.value, 'notes')!.group.id);
    expect(s.freeInsets.value).toMatchObject({ left: 200, right: EdgeWidth });
  });

  it('two columns side by side stay open to the width they take: a rail’s 40 px more is not asked', () => {
    const folded = (parts: readonly ShellPart[]) => {
      const s = shell(parts, { sizes: { left: MinGroupSize, right: MinGroupSize } });
      s.show('notes');
      s.setWidth(2 * MinGroupSize + MinMainSize);
      return [...allGroups(s.layout.value)].some((g) => g.fold);
    };
    expect(folded([])).toBe(false);
    expect(folded([rail()])).toBe(true);
  });
});

describe('each part alone', () => {
  it('windows: a view floats, stays inside the main area, its rectangle kept', () => {
    const s = shell([windows()]);
    expect(s.float('notes', undefined, P)).toBeUndefined();
    const id = findView(s.layout.value, 'notes')!.window!.group.id;
    s.setWindowRect(id, { x: 5000, y: 20, width: 300, height: 200 });
    const rect = s.layout.value.windows[0].rect;
    expect(rect.x).toBeLessThan(1000);
    s.dock('notes');
    expect(s.save().places).toEqual({ notes: { floating: false, rect } });
    s.show('guide');
    expect(findView(s.layout.value, 'guide')!.window).toBeDefined();
  });

  it('bands: a view lies along an edge of the content, over it or pushing it', () => {
    const s = shell([bands()]);
    s.show('strip');
    expect(bandOf(s.layout.value, 'strip')!.edge).toBe('top');
    const over = s.contentInsets.value.top!;
    expect(over).toBeGreaterThan(0);
    s.bands.setMode('strip', 'push');
    expect(s.contentInsets.value.top).toBe(0);
    expect(s.contentRect.value.y).toBe(over);
  });

  it('layers: a card opens over the layout and leaves for a docked view', () => {
    const s = shell([layers()]);
    s.show('about');
    expect(s.card.value?.ref).toBe('about');
    expect(findView(s.layout.value, 'about')).toBeUndefined();
    s.show('notes');
    expect(s.card.value).toBeUndefined();
    s.show('about');
    s.close('about');
    expect(s.card.value).toBeUndefined();
  });

  it('placements: over the content and beside it; no band without its part', () => {
    const s = shell([placements()]);
    expect(s.place('notes', 'over')).toMatchObject({ ok: true });
    expect(s.placements.over.value).toBe('notes');
    expect(s.place('notes', 'beside', 'left')).toMatchObject({ ok: true });
    expect(s.place('notes', 'band', 'top')).toEqual({
      ok: false,
      reason: 'This app has no bands',
      refusal: { refused: 'noPart', part: 'bands' },
    });
    expect(s.place('notes', 'replace')).toMatchObject({ ok: true });
    expect(s.place('notes', 'off')).toMatchObject({ ok: true });
  });

  it('the rail hides and comes back; compact follows the width, only with its part', () => {
    const s = shell([rail()]);
    expect(s.toggleRail(false, P)).toBeUndefined();
    expect(s.railShown.value).toBe(false);
    s.show('notes');
    expect(s.railShown.value).toBe(true);
    s.setWidth(400);
    expect(s.mode.value).toBe('desktop');
    s.setModeOption('compact');
    expect(s.mode.value).toBe('desktop');
    const c = shell([compact()]);
    c.setWidth(400);
    expect(c.mode.value).toBe('compact');
  });
});

describe('what a missing part would do is refused', () => {
  it('as a value, the lock and the view’s own rules aside', () => {
    const s = shell([]);
    const before = s.layout.value;
    s.locked.set(true);
    const no = (part: string) => ({ refused: 'noPart', part });
    const rect = { x: 0, y: 0, width: 300, height: 200 };
    for (const who of [P, undefined]) {
      expect(s.float('notes', undefined, who)).toEqual(no('windows'));
      expect(s.move('notes', { kind: 'float', rect }, who)).toEqual(no('windows'));
      expect(s.moveGroup(RightGroup, { kind: 'float', rect }, who)).toEqual(no('windows'));
      expect(s.move('notes', { kind: 'band', edge: 'top' }, who)).toEqual(no('bands'));
      expect(s.toggleRail(false, who)).toEqual(no('rail'));
      expect(s.place('notes', 'over', undefined, who)).toMatchObject({ ok: false, refusal: no('placements') });
      expect(s.grid(['notes'], '2x1', who)).toMatchObject({ ok: false, refusal: no('placements') });
    }
    expect(s.layout.value).toBe(before);
  });

  it('a menu leaves the row out, and no command is made for it', () => {
    const rows = (s: ShellModel) => [...viewMenu(s, 'notes'), ...railMenu(s, 'notes')].map((i) => i.id);
    expect(rows(shell(standardParts()))).toEqual(expect.arrayContaining(['float', 'hide-rail']));
    expect(rows(shell(without('windows')))).not.toContain('float');
    expect(rows(shell(without('rail')))).not.toContain('hide-rail');
    expect(placementRows(shell(without('placements')), 'notes')).toEqual([]);
    const commands = (parts: readonly ShellPart[]) => shellCommands(shell(parts)).map((c) => c.id);
    const all = commands(standardParts());
    const of = { layers: 'view.back', rail: 'view.toggle-rail', dragging: 'view.move', placements: 'view.place' };
    for (const [part, id] of Object.entries(of)) expect(commands(without(part))).toEqual(all.filter((c) => c !== id));
  });

  it('a hold’s own change makes no window or band either', () => {
    const s = shell([]);
    const before = s.layout.value;
    const h = s.hold('tour', (l) =>
      moveView(moveView(l, 'notes', { kind: 'float', rect: { x: 0, y: 0, width: 300, height: 200 } }), 'tasks', {
        kind: 'band',
        edge: 'top',
      }),
    );
    expect(s.layout.value.windows).toEqual([]);
    expect(bandOf(s.layout.value, 'tasks')).toBeUndefined();
    h.release();
    expect(plain(s.layout.value)).toEqual(plain(before));
  });

  it('without the rail the right column folds to an edge, and is never hidden', () => {
    const s = shell(without('rail'));
    s.show('notes');
    s.fold(RightGroup, P);
    expect(foldPlace(s.layout.value, RightGroup)?.kind).toBe('edge');
    expect(s.railShown.value).toBe(true);
    expect(s.folds.bottomFold).toBe('handle');
  });
});

describe('a stored layout with a part missing', () => {
  /** A layout of the whole shell: a docked view in a window (`tasks`) with another, one in a band, the rail hidden. */
  function stored(): ShellLayout {
    const s = shell(standardParts());
    s.show('notes');
    s.float('tasks', undefined, P);
    s.dock('log', findView(s.layout.value, 'tasks')!.group.id);
    s.setWindowRect(findView(s.layout.value, 'tasks')!.group.id, { x: 30, y: 40, width: 310, height: 260 });
    s.show('guide');
    s.show('strip');
    s.move('files', { kind: 'band', edge: 'left' }, P);
    s.bands.setSize('files', 120);
    s.show('plot');
    s.toggleRail(false);
    return s.save();
  }

  it.each(Ids)('without %s: kept as it was, stored again and again, back in a shell that has it', (id) => {
    const l = stored();
    const s = shell(without(id), { layout: l });
    expect(plain(s.save())).toEqual(plain(l));
    // restored into a running shell too, and by an undo of something else
    const t = shell(without(id));
    expect(t.restore(l)).toBe(true);
    expect(plain(t.save())).toEqual(plain(l));
    t.close('notes', P);
    t.undoLayout(P);
    expect(plain(t.save())).toEqual(plain(l));
    const back = shell(standardParts(), { layout: t.save() });
    expect(plain(back.save())).toEqual(plain(l));
    expect(back.layout.value.windows).toHaveLength(2);
  });

  it('a view that was in a window or a band is closed, listed where hidden ones are, and opens at its home', () => {
    const l = stored();
    const s = shell([], { layout: l });
    for (const [ref, home] of [
      ['tasks', RightGroup],
      ['log', 'bottom'],
      ['files', 'left'],
      ['guide', RightGroup],
      ['strip', RightGroup],
    ] as const) {
      expect(open(s, ref)).toBe(false);
      if (home !== RightGroup || ref === 'tasks') expect(s.hiddenViews.value).toContain(ref);
      s.show(ref);
      expect(open(s, ref)).toBe(true);
      expect(findView(s.layout.value, ref)!.group.id).toBe(home);
    }
    expect(viewMenu(s, 'notes').length).toBeGreaterThan(0);
    // open elsewhere now: they are where the person put them
    const now = s.save();
    expect(now.windows).toEqual([]);
    expect(bandOf(now, 'files')).toBeUndefined();
  });

  it('one opened leaves its window, the other stays in it; undone, both are', () => {
    const l = stored();
    const s = shell(without('windows'), { layout: l });
    s.show('tasks', P);
    const w = s.save().windows.find((x) => x.group.views.includes('log'))!;
    expect(w.group.views).toEqual(['log']);
    expect(w.rect).toEqual({ x: 30, y: 40, width: 310, height: 260 });
    s.undoLayout(P);
    expect(plain(s.save())).toEqual(plain(l));
  });

  it('without the rail its right column shows, and the choice to hide it is kept', () => {
    const l = stored();
    expect(l.rail).toBe(false);
    const s = shell(without('rail'), { layout: l });
    expect(s.railShown.value).toBe(true);
    expect(s.save().rail).toBe(false);
  });

  it('a reset and a named layout let go of what was aside', () => {
    const s = shell(without('windows'), { layout: stored() });
    s.resetLayout();
    expect(s.save().windows).toEqual([]);
    expect(open(s, 'tasks')).toBe(true);
  });
});

it('a part of the same id takes the place of the one before', () => {
  let made = 0;
  const own: ShellPart = { id: 'windows', model: () => (made++, {}) };
  const s = shell([...standardParts(), own]);
  expect(made).toBe(1);
  expect(s.hasPart('windows')).toBe(true);
});
