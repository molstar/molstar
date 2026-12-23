/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Holds (shell §2, Holds) and who changed the layout (Who did it), headless: a hold gives back what it changed but what
// the person moved since; several at once, let go in any order; one whose owner is gone lets go; never saved.

import { afterEach, describe, expect, it, vi } from 'vitest';
import { foldGroup, isFolded, unfoldGroup } from '../folds.js';
import { keepLayout } from '../keep.js';
import {
  edgeOf,
  findGroup,
  findView,
  MinMainSize,
  moveView,
  RailWidth,
  removeView,
  resizeNode,
  RightGroup,
  selectView,
  setHidden,
  setRail,
  setWindowRect,
  type ShellLayout,
  viewOpen,
} from '../layout.js';
import { ShellModel, type ShellOptions, type ShellViewDef } from '../shell-model.js';
import { standardParts } from '../standard-parts.js';

const P = { by: 'person' } as const;
const view = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
  id,
  title: id,
  icon: 'box',
  render: { mount: () => () => {} },
  ...extra,
});

/** Files and Outline at the left, Notes and Tasks at the right, Log at the bottom, a Plot beside the content. */
function shell(options: ShellOptions = {}, width = 1600) {
  const s = new ShellModel({ parts: standardParts(), moves: 'all', ...options });
  s.registerViews([
    view('files', { home: 'left' }),
    view('outline', { home: 'left' }),
    view('notes', { home: 'right' }),
    view('tasks', { home: 'right' }),
    view('log', { home: 'bottom' }),
    view('plot', { home: 'stage', region: { side: 'right' } }),
    view('strip', { home: 'band' }),
    view('guide', { home: 'float' }),
  ]);
  s.setWidth(width);
  s.setArea(width - 700, 800);
  for (const v of ['files', 'notes', 'log', 'plot', 'strip']) s.show(v);
  return s;
}

const value = (s: ShellModel) => s.layout.value;
/** A layout as plain data, the order of its fields aside. */
const json = (l: ShellLayout) => JSON.stringify(sorted(l));
const sorted = (v: unknown): unknown =>
  Array.isArray(v)
    ? v.map(sorted)
    : typeof v === 'object' && v !== null
      ? Object.fromEntries(
          Object.entries(v)
            .sort(([a], [b]) => (a < b ? -1 : 1))
            .map(([k, x]) => [k, sorted(x)]),
        )
      : v;
const groupOf = (s: ShellModel, ref: string) => findView(value(s), ref)!.group.id;
/** What an app hides to present: both side columns folded, the log hidden, the rail away. */
const quiet = (l: ShellLayout) => {
  const left = findView(l, 'files')!.group.id;
  return setRail(setHidden(foldGroup(foldGroup(l, left), RightGroup), 'log', true), false);
};

afterEach(() => vi.restoreAllMocks());

describe('a hold gives back what it changed', () => {
  it('all of it, exactly, when nobody touched anything', () => {
    const s = shell();
    const before = json(value(s));
    const h = s.hold('tour', quiet);
    expect(h.active).toBe(true);
    expect(viewOpen(value(s), 'log')).toBe(false);
    expect(value(s).rail).toBe(false);
    h.release();
    expect(json(value(s))).toBe(before);
    expect(h.active).toBe(false);
    h.release();
    expect(json(value(s))).toBe(before);
  });

  it('a panel the person opens meanwhile stays open, the rest comes back', () => {
    const s = shell();
    const h = s.hold('tour', quiet);
    s.show('log', P);
    s.unfold(groupOf(s, 'files'), undefined, P);
    s.resize(groupOf(s, 'files'), 444, P);
    s.close('files', P);
    h.release();
    const l = value(s);
    expect(viewOpen(l, 'log')).toBe(true);
    expect(isFolded(l, RightGroup)).toBe(false);
    expect(l.rail).toBe(true);
    // opened, sized and one of its views closed by the person: as they left it
    expect(l.hidden).toEqual(['files']);
    expect(findGroup(l, groupOf(s, 'outline'))!.group.size).toBe(444);
  });

  it('a panel the person opened and closed again stays closed', () => {
    const s = shell();
    const h = s.hold('tour', quiet);
    s.show('log', P);
    s.close('log', P);
    h.release();
    expect(value(s).hidden).toContain('log');
  });

  it('what the app itself changes since is the app’s, not given back over', () => {
    const s = shell();
    const h = s.hold('tour', (l) => setHidden(l, 'log', true));
    s.show('log');
    s.close('log');
    h.release();
    expect(value(s).hidden).toContain('log');
  });

  it('a size: given back, unless the person drags that divider; another one dragged does not take it', () => {
    const s = shell();
    const left = groupOf(s, 'files');
    const was = findGroup(value(s), left)!.group.size;
    const h = s.hold('wide', (l) => resizeNode(l, left, 500));
    s.resize(RightGroup, 400, P);
    h.release();
    expect(findGroup(value(s), left)!.group.size).toBe(was);
    expect(findGroup(value(s), RightGroup)!.group.size).toBe(400);
    const again = s.hold('wide', (l) => resizeNode(l, left, 500));
    s.resize(left, 420, P);
    again.release();
    expect(findGroup(value(s), left)!.group.size).toBe(420);
  });

  it('a size held stays held when a wider column makes it give way, and what a narrow shell took comes back', () => {
    const s = shell({}, 1000);
    const left = groupOf(s, 'files');
    const saved = json(s.save());
    const h = s.hold('wide', (l) => resizeNode(l, left, 600));
    expect(json(s.save())).toBe(saved);
    s.resize(RightGroup, 300, P);
    h.release();
    s.setWidth(1600);
    expect(findGroup(value(s), left)!.group.size).toBe(340);
    expect(findGroup(value(s), RightGroup)!.group.size).toBe(300);
  });

  it('a view moved to a window, one opened and one taken out: each back, exactly', () => {
    const s = shell();
    const before = json(value(s));
    const h = s.hold('present', (l) => {
      let x = moveView(l, 'notes', { kind: 'float', rect: { x: 10, y: 10, width: 300, height: 300 } });
      x = moveView(x, 'guide', { kind: 'float', rect: { x: 400, y: 10, width: 300, height: 300 } });
      return removeView(x, 'plot');
    });
    expect(value(s).windows).toHaveLength(2);
    // neither the windows nor a rectangle of theirs is kept
    expect(json(s.save())).toBe(before);
    h.release();
    expect(json(value(s))).toBe(before);
  });

  it('views moved, the person having arranged others since: each back beside what was next to it', () => {
    const s = shell();
    const left = groupOf(s, 'files');
    const h = s.hold('present', (l) => {
      let x = moveView(l, 'files', { kind: 'tab', group: RightGroup });
      x = moveView(x, 'outline', { kind: 'tab', group: RightGroup });
      x = moveView(x, 'plot', { kind: 'tab', group: RightGroup });
      return x;
    });
    expect(edgeOf(value(s), 'left')).toBeUndefined();
    s.move('tasks', { kind: 'float', rect: { x: 0, y: 0, width: 300, height: 300 } }, P);
    s.move('plot', { kind: 'edge', home: 'bottom' }, P);
    h.release();
    const l = value(s);
    expect(edgeOf(l, 'left')).toMatchObject({ id: left, views: ['files', 'outline'], active: 'files', size: 340 });
    // what the person moved is where they put it
    expect(findView(l, 'tasks')!.window).toBeDefined();
    expect(groupOf(s, 'plot')).toBe(groupOf(s, 'log'));
    expect(findGroup(l, RightGroup)!.group.views).toEqual(['notes']);
  });
});

describe('several holds at once', () => {
  const changes = {
    quiet,
    focus: (l: ShellLayout) => setHidden(foldGroup(l, RightGroup), 'plot', true),
    wide: (l: ShellLayout) => resizeNode(unfoldGroup(l, RightGroup), RightGroup, 420),
    present: (l: ShellLayout) => moveView(l, 'tasks', { kind: 'float', rect: { x: 5, y: 5, width: 300, height: 300 } }),
  };
  const names = Object.keys(changes) as (keyof typeof changes)[];
  const orders = names.flatMap((a) =>
    names.filter((b) => b !== a).flatMap((b) => names.filter((c) => c !== a && c !== b).map((c) => [a, b, c] as const)),
  );

  it('begun and released in every order, the layout is what it was; saved meanwhile, the same', () => {
    for (const begin of orders) {
      for (const [i, j, k] of [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
      ]) {
        const s = shell();
        const before = json(value(s));
        const saved = json(s.save());
        const held = begin.map((n) => s.hold(n, changes[n]));
        for (const x of [i, j, k]) {
          expect(json(s.save()), `${begin} saved before ${x} goes`).toBe(saved);
          held[x].release();
        }
        expect(json(value(s)), `${begin} released ${i}${j}${k}`).toBe(before);
      }
    }
  });

  it('what two hold stays while either lasts', () => {
    const s = shell();
    const a = s.hold('a', (l) => setHidden(l, 'log', true));
    const b = s.hold('b', (l) => setHidden(l, 'log', true));
    a.release();
    expect(value(s).hidden).toEqual(['log']);
    b.release();
    expect(value(s).hidden).toEqual([]);
  });

  it('one of a name takes the place of the one before, in one change', () => {
    const s = shell();
    const before = json(value(s));
    const told: string[] = [];
    s.onChange((c) => told.push(c.by));
    const one = s.hold('tour', (l) => setHidden(l, 'log', true));
    const two = s.hold('tour', (l) => setHidden(l, 'plot', true));
    expect(value(s).hidden).toEqual(['plot']);
    expect(one.active).toBe(false);
    one.release();
    expect(value(s).hidden).toEqual(['plot']);
    two.release();
    expect(json(value(s))).toBe(before);
    expect(told).toEqual(['hold:tour', 'hold:tour', 'hold:tour']);
  });

  it('a change that throws holds nothing', () => {
    const s = shell();
    const before = json(value(s));
    expect(() =>
      s.hold('bad', () => {
        throw new Error('no');
      }),
    ).toThrow('no');
    expect(json(value(s))).toBe(before);
    expect(s.unheld).toBe(value(s));
  });
});

describe('a hold ends with its owner', () => {
  it('a view closed by the person, unregistered, or gone by its condition', () => {
    const s = shell();
    s.show('guide');
    const before = json(value(s));
    let h = s.hold('tour', (l) => setHidden(l, 'log', true), { owner: 'guide' });
    s.close('guide', P);
    expect(h.active).toBe(false);
    expect(value(s).hidden).toEqual([]);
    s.show('guide');
    // the window it left is remembered (`places`), nothing else is more
    const { places, ...now } = value(s);
    expect(Object.keys(places ?? {})).toEqual(['guide']);
    expect(json({ ...now, seq: 0 }).length).toBe(json({ ...JSON.parse(before), seq: 0 }).length);
    const off = s.registerViews([view('tip', { home: 'card' })]);
    s.show('tip');
    h = s.hold('tour', (l) => setHidden(l, 'log', true), { owner: 'tip' });
    expect(h.active).toBe(true);
    off();
    expect(h.active).toBe(false);
    expect(value(s).hidden).toEqual([]);
  });

  it('a signal aborted; an owner not there holds nothing and says so', () => {
    const s = shell();
    const c = new AbortController();
    const h = s.hold('tour', (l) => setHidden(l, 'log', true), { signal: c.signal });
    c.abort();
    expect(h.active).toBe(false);
    expect(value(s).hidden).toEqual([]);
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    expect(s.hold('tour', (l) => setHidden(l, 'log', true), { owner: 'guide' }).active).toBe(false);
    expect(warn).toHaveBeenCalledOnce();
    expect(value(s).hidden).toEqual([]);
  });
});

describe('a hold and what is kept', () => {
  it('nothing is written as it begins or lets go; the person’s own change meanwhile is, without what is held', async () => {
    vi.useFakeTimers();
    const s = shell();
    const written: ShellLayout[] = [];
    keepLayout(s, { read: () => undefined, write: (v) => void written.push(v as ShellLayout) });
    const h = s.hold('tour', quiet);
    await vi.advanceTimersByTimeAsync(1000);
    expect(written).toEqual([]);
    s.close('plot', P);
    await vi.advanceTimersByTimeAsync(1000);
    expect(written).toHaveLength(1);
    expect(written[0].rail).toBe(true);
    expect(written[0].hidden).not.toContain('log');
    h.release();
    await vi.advanceTimersByTimeAsync(1000);
    expect(written).toHaveLength(1);
    expect(json(s.save())).toBe(json(written[0]));
  });

  it('is no undo step; an undo takes back the person’s act and leaves what is held, held again if they had taken it', () => {
    const s = shell();
    const before = json(value(s));
    const h = s.hold('tour', quiet);
    expect(s.canUndoLayout.value).toBe(false);
    const held = json(value(s));
    s.show('log', P);
    expect(s.undoLayout()).toBe(true);
    expect(json({ ...value(s), seq: 0 })).toBe(json({ ...JSON.parse(held), seq: 0 }));
    h.release();
    expect(json(value(s))).toBe(before);
  });

  it('a restore meanwhile is held too, and is what comes back', () => {
    const s = shell();
    s.close('plot');
    const stored = s.save();
    s.show('plot');
    const h = s.hold('tour', quiet);
    s.restore(stored);
    expect(value(s).rail).toBe(false);
    expect(json(s.save())).toBe(json(stored));
    h.release();
    expect(json(s.save())).toBe(json(stored));
    expect(value(s).rail).toBe(true);
  });

  it('the person’s reset lets every hold go of what it held; undone, it is held again', () => {
    const s = shell();
    const h = s.hold('tour', quiet);
    const held = json(value(s));
    expect(s.resetLayout(P)).toBeUndefined();
    const reset = json(value(s));
    expect(value(s).rail).toBe(true);
    s.undoLayout();
    expect(json({ ...value(s), seq: 0 })).toBe(json({ ...JSON.parse(held), seq: 0 }));
    s.resetLayout(P);
    h.release();
    expect(json(value(s))).toBe(reset);
  });

  it('a reset of the default layout shows what a hold hid of it', () => {
    const s = new ShellModel({ parts: standardParts(), moves: 'all' });
    s.registerViews([view('files', { home: 'left' }), view('notes')]);
    s.resetLayout();
    s.hold('tour', (l) => setHidden(l, 'files', true));
    expect(s.resetLayout(P)).toBeUndefined();
    expect(value(s).hidden).toEqual([]);
    expect(s.resetLayout(P)).toEqual({ refused: 'unchanged' });
  });

  it('a part that rests or wakes under a hold is as it says once the hold lets go', () => {
    const s = shell();
    const h = s.hold('tour', quiet);
    s.rest(RightGroup);
    expect(findGroup(value(s), RightGroup)!.group.fold).toEqual({ by: 'shell' });
    h.release();
    expect(findGroup(value(s), RightGroup)!.group.fold).toEqual({ by: 'part' });
    const again = s.hold('tour', quiet);
    s.wake(RightGroup);
    again.release();
    expect(findGroup(value(s), RightGroup)!.group.fold).toBeUndefined();
  });
});

describe('an operation that finds the layout as it asks because of a hold', () => {
  const held = (change: (l: ShellLayout) => ShellLayout, op: (s: ShellModel) => void) => {
    const s = shell();
    const h = s.hold('tour', change);
    const shown = json(value(s));
    op(s);
    expect(json({ ...value(s), seq: 0 })).toBe(json({ ...(JSON.parse(shown) as ShellLayout), seq: 0 }));
    const saved = json(s.save());
    h.release();
    expect(json({ ...s.save(), seq: 0 })).toBe(json({ ...(JSON.parse(saved) as ShellLayout), seq: 0 }));
    return s;
  };

  it('a view closed that it hides stays closed, the person’s, the app’s or placed off', () => {
    for (const close of [(s: ShellModel) => void s.close('log', P), (s: ShellModel) => void s.close('log')])
      expect(value(held((l) => setHidden(l, 'log', true), close)).hidden).toEqual(['log']);
    // one the app placed at its home leaves the layout as it closes
    const s = shell();
    const h = s.hold('tour', (l) => setHidden(l, 'plot', true));
    s.place('plot', 'off');
    h.release();
    expect(findView(value(s), 'plot')).toBeUndefined();
  });

  it('a view shown, a tab selected, a size, the rail, a window’s rectangle, a move: as asked', () => {
    let s = shell();
    s.close('log');
    let h = s.hold('tour', (l) => setHidden(l, 'log', false));
    s.show('log');
    h.release();
    expect(value(s).hidden).toEqual([]);
    s = shell();
    h = s.hold('tour', (l) => selectView(l, 'tasks'));
    s.show('tasks', P);
    h.release();
    expect(findGroup(value(s), RightGroup)!.group.active).toBe('tasks');
    s = shell();
    h = s.hold('tour', (l) => resizeNode(l, RightGroup, 420));
    s.resize(RightGroup, 420, P);
    h.release();
    expect(findGroup(value(s), RightGroup)!.group.size).toBe(420);
    s = held(
      (l) => setRail(l, false),
      (x) => x.toggleRail(false, P),
    );
    expect(value(s).rail).toBe(false);
    s = held(
      (l) => moveView(l, 'tasks', { kind: 'edge', home: 'bottom' }),
      (x) => void x.move('tasks', { kind: 'edge', home: 'bottom' }, P),
    );
    expect(groupOf(s, 'tasks')).toBe(groupOf(s, 'log'));
    expect(findGroup(value(s), RightGroup)!.group.views).toEqual(['notes']);
  });

  it('is told, once, and is an undo step of the person’s', () => {
    const s = shell();
    const h = s.hold('tour', quiet);
    const told: string[] = [];
    s.onChange((c) => told.push(c.by));
    s.close('log', P);
    s.close('log', P);
    expect(told).toEqual(['person']);
    expect(s.undoLayout(P)).toBe(true);
    h.release();
    expect(value(s).hidden).toEqual([]);
  });

  it('a rest under a hold is written by the keeper', async () => {
    vi.useFakeTimers();
    const s = shell();
    const written: ShellLayout[] = [];
    keepLayout(s, { read: () => undefined, write: (v) => void written.push(v as ShellLayout) });
    s.hold('tour', quiet);
    s.rest(RightGroup);
    await vi.advanceTimersByTimeAsync(1000);
    expect(written).toHaveLength(1);
    expect(findGroup(written[0], RightGroup)!.group.fold).toEqual({ by: 'part' });
  });
});

describe('a hold and the sizes', () => {
  it('an undo and a restore under a hold leave the main area its least width', () => {
    const s = shell({}, 1000);
    const left = groupOf(s, 'files');
    const stored = s.save();
    s.close('log', P);
    s.hold('wide', (l) => resizeNode(l, left, 900));
    const main = () =>
      1000 - RailWidth - findGroup(value(s), left)!.group.size! - findGroup(value(s), RightGroup)!.group.size!;
    expect(main()).toBeGreaterThanOrEqual(MinMainSize);
    s.undoLayout(P);
    expect(main()).toBeGreaterThanOrEqual(MinMainSize);
    s.restore(stored);
    expect(main()).toBeGreaterThanOrEqual(MinMainSize);
    expect(json({ ...s.save(), seq: 0 })).toBe(json({ ...stored, seq: 0 }));
  });

  it('a held window’s rectangle is never kept, closed or docked meanwhile', () => {
    for (const act of [
      (s: ShellModel) => void s.close('guide', P),
      (s: ShellModel) => s.dock('guide', RightGroup, P),
      (s: ShellModel) => void s.move('guide', { kind: 'edge', home: 'left' }, P),
    ]) {
      const s = shell();
      const rect = { x: 40, y: 50, width: 320, height: 330 };
      s.show('guide');
      s.setWindowRect(groupOf(s, 'guide'), rect);
      s.hold('tour', (l) => setWindowRect(l, findView(l, 'guide')!.group.id, { ...rect, x: 200, width: 500 }));
      act(s);
      expect(s.save().places?.guide?.rect).toEqual(rect);
    }
  });

  it('a pane beside the content gives way while a hold opens a panel, and gets its size back', () => {
    const s = shell({}, 1200);
    s.setArea(500, 800);
    s.resize(groupOf(s, 'plot'), 260, P);
    const size = () => findGroup(value(s), groupOf(s, 'plot'))!.group.size;
    expect(size()).toBe(260);
    const saved = json(s.save());
    const h = s.hold('tour', (l) => resizeNode(l, RightGroup, 500));
    s.setArea(340, 800);
    expect(size()).toBeLessThan(260);
    expect(json(s.save())).toBe(saved);
    h.release();
    s.setArea(500, 800);
    expect(size()).toBe(260);
    // one the person sized meanwhile is theirs
    s.setArea(340, 800);
    s.resize(groupOf(s, 'plot'), 100, P);
    s.setArea(500, 800);
    expect(size()).toBe(100);
  });
});

it('the layout without holds is one value while nothing changes, a crowded fold among them', () => {
  const s = shell();
  s.hold('tour', quiet);
  expect(s.unheld).toBe(s.unheld);
  const c = shell({ docking: 'over' }, 1600);
  c.move('outline', { kind: 'split', node: 'main', side: 'right' }, P);
  c.setWidth(800);
  expect(isFolded(value(c), RightGroup)).toBe(true);
  const was = c.unheld;
  expect(isFolded(was, RightGroup)).toBe(false);
  expect(c.unheld).toBe(was);
});

describe('a hold and a crowded shell', () => {
  it('a panel a hold opens in a narrow shell folds another; released, all is as it was', () => {
    const s = shell({ docking: 'over' }, 1600);
    s.setWidth(800);
    s.setArea(800, 600);
    const saved = json(s.save());
    const folds = () => [groupOf(s, 'files'), RightGroup].map((g) => findGroup(value(s), g)!.group.fold?.by);
    expect(folds()).toEqual([undefined, undefined]);
    const h = s.hold('tour', (l) => moveView(l, 'outline', { kind: 'split', node: 'main', side: 'right' }));
    expect(folds()).toEqual([undefined, 'shell']);
    expect(json(s.save())).toBe(saved);
    h.release();
    expect(folds()).toEqual([undefined, undefined]);
    expect(json(s.save())).toBe(saved);
  });

  it('a column the rule and a hold both folded stays folded while either wants it', () => {
    const s = shell({ docking: 'over' }, 1600);
    s.move('outline', { kind: 'split', node: 'main', side: 'right' }, P);
    s.setWidth(800);
    s.setArea(800, 600);
    const saved = json(s.save());
    expect(isFolded(value(s), RightGroup)).toBe(true);
    const h = s.hold('tour', quiet);
    s.setWidth(1600);
    s.setArea(1600, 800);
    expect(isFolded(value(s), RightGroup)).toBe(true);
    h.release();
    expect(isFolded(value(s), RightGroup)).toBe(false);
    expect(json(s.save())).toBe(saved);
  });
});

describe('who changed the layout', () => {
  it('each act is told once, by whom', () => {
    const s = shell();
    const told: string[] = [];
    const off = s.onChange((c) => {
      told.push(c.by);
      expect(c.layout).toBe(value(s));
      expect(c.previous).not.toBe(c.layout);
    });
    const by = (fn: () => void) => {
      told.length = 0;
      fn();
      return [...told];
    };
    expect(by(() => s.close('log', P))).toEqual(['person']);
    expect(by(() => s.show('log'))).toEqual(['app']);
    expect(by(() => s.select('tasks', P))).toEqual(['person']);
    expect(by(() => s.undoLayout(P))).toEqual(['person']);
    s.close('log', P);
    expect(by(() => s.undoLayout())).toEqual(['app']);
    expect(by(() => s.resetLocation('plot', P))).toEqual([]);
    expect(by(() => s.place('notes', 'beside', 'left', P))).toEqual(['person']);
    expect(by(() => s.grid(['plot'], '2x1'))).toEqual(['app']);
    expect(by(() => s.registerViews([view('late', { home: 'right' })]))).toEqual(['app']);
    expect(by(() => s.setWidth(700))).toEqual(['fit']);
    const saved = s.save();
    s.resetLayout();
    expect(by(() => s.restore(saved))).toEqual(['restore']);
    expect(by(() => s.float('tasks'))).toEqual(['app']);
    s.float('late');
    expect(by(() => s.raise(groupOf(s, 'tasks'), P))).toEqual(['person']);
    off();
    expect(by(() => s.show('files'))).toEqual([]);
  });

  it('the person’s through the app’s own control: said as theirs, no step, no rule of theirs', () => {
    const s = shell({ moves: 'chosen', locked: true });
    const told: string[] = [];
    s.onChange((c) => told.push(c.by));
    const under = { by: 'person', under: 'app' } as const;
    expect(s.move('notes', { kind: 'float', rect: { x: 0, y: 0, width: 300, height: 300 } }, P)).toBeDefined();
    expect(s.move('notes', { kind: 'float', rect: { x: 0, y: 0, width: 300, height: 300 } }, under)).toBeUndefined();
    expect(told).toEqual(['person']);
    expect(s.canUndoLayout.value).toBe(false);
  });

  it('a listener that writes is told in turn: every listener hears the changes in their order', () => {
    const s = shell();
    const heard: string[] = [];
    s.onChange((c) => {
      heard.push(`a ${c.by}`);
      if (c.by === 'person') s.show('log');
    });
    s.onChange((c) => heard.push(`b ${c.by}`));
    s.close('log', P);
    expect(heard).toEqual(['a person', 'b person', 'a app', 'b app']);
  });
});
