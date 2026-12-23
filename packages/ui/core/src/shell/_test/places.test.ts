/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { freeCorner, findView, type Rect, validateLayout } from '../layout.js';
import { ShellModel, type ShellViewDef } from '../shell-model.js';
import { standardParts } from '../standard-parts.js';

// A view's place kept with the layout (shell §2, A place kept) and the free corner a new window takes.

const def = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
  id,
  title: id,
  icon: 'file',
  render: { mount: () => () => {} },
  size: { width: 300, height: 200 },
  ...extra,
});

const shellOf = (options = {}, extra: Partial<ShellViewDef> = {}) => {
  const s = new ShellModel({ parts: standardParts(), ...options });
  s.registerViews([def('home'), def('plot', extra), def('form')]);
  s.setArea(1000, 700);
  return s;
};

const rectOf = (s: ShellModel, ref: string) => findView(s.layout.value, ref)!.window!.rect;
const through = (v: unknown) => JSON.parse(JSON.stringify(v));
const moved: Rect = { x: 311, y: 207, width: 420, height: 310 };

describe('a window place kept with the layout', () => {
  it('saves the rectangle of a closed window and of an open one, and a restored shell opens there', () => {
    const a = shellOf();
    a.float('plot');
    a.setWindowRect(findView(a.layout.value, 'plot')!.group.id, moved);
    a.close('plot');
    a.float('form');
    const saved = through(a.save());
    expect(saved.places.plot).toEqual({ floating: true, rect: moved });
    expect(saved.places.form).toEqual({ floating: true, rect: rectOf(a, 'form') });

    const b = shellOf();
    expect(b.restore(saved)).toBe(true);
    b.float('plot');
    expect(rectOf(b, 'plot')).toEqual(moved);
  });

  it('leaves out a view that does not remember, which opens at its default place', () => {
    const a = shellOf({}, { remember: false });
    a.float('plot');
    a.setWindowRect(findView(a.layout.value, 'plot')!.group.id, moved);
    a.close('plot');
    expect(a.save().places?.plot).toBeUndefined();
    const b = shellOf({}, { remember: false });
    b.restore(through(a.save()));
    b.float('plot');
    expect(rectOf(b, 'plot')).not.toEqual(moved);
  });

  it('holds no places while no window was placed, and drops a malformed entry, keeping the layout', () => {
    const a = shellOf();
    expect('places' in a.save()).toBe(false);
    const ok = through(a.save());
    const plot = { floating: false, rect: moved, size: 40 };
    expect(validateLayout({ ...ok, places: { plot } })?.places).toEqual({ plot });
    // a rectangle alone, as a window's was stored
    expect(validateLayout({ ...ok, places: { plot: moved } })?.places).toEqual({ plot: { rect: moved } });
    // a bad entry is dropped, the layout and the good entries kept
    const some = validateLayout({ ...ok, places: { plot: { x: 1 }, form: { rect: moved, size: 'x' } } });
    expect(some?.places).toEqual({ form: { rect: moved } });
    expect(validateLayout({ ...ok, places: [moved] })).toBeDefined();
    expect('places' in validateLayout({ ...ok, places: [moved] })!).toBe(false);
  });

  it('starts from a stored layout with places, and a reset forgets them', () => {
    const a = shellOf();
    a.float('plot');
    a.setWindowRect(findView(a.layout.value, 'plot')!.group.id, moved);
    a.close('plot');
    const b = shellOf({ layout: through(a.save()) });
    b.float('plot');
    expect(rectOf(b, 'plot')).toEqual(moved);
    b.close('plot');
    b.resetLayout();
    b.float('plot');
    expect(rectOf(b, 'plot')).not.toEqual(moved);
  });
});

describe('where a view was left', () => {
  const demand = { onDemand: true };
  const size = (s: ShellModel) => s.bands.of('strip')?.size;
  const strip = (s: ShellModel) => {
    s.registerViews([def('strip', { home: 'band', onDemand: true })]);
    s.show('strip');
    return s;
  };

  it('an on-demand view opens in its window again, or docked, in a restored shell too', () => {
    const a = shellOf({}, demand);
    a.show('plot');
    a.float('plot');
    a.setWindowRect(findView(a.layout.value, 'plot')!.group.id, moved);
    const again = (from: ShellModel) => {
      const s = shellOf({}, demand);
      expect(s.restore(through(from.save()))).toBe(true);
      expect(s.shows('plot')).toBe(false);
      // kept again before it opens
      expect(s.save().places).toEqual(from.save().places);
      s.show('plot');
      return s;
    };
    const c = again(a);
    expect(rectOf(c, 'plot')).toEqual(moved);
    // docked by choice: docked again, its rectangle kept for the next float
    c.dock('plot');
    const d = again(c);
    expect(findView(d.layout.value, 'plot')!.window).toBeUndefined();
    d.float('plot');
    expect(rectOf(d, 'plot')).toEqual(moved);
  });

  it('an on-demand view whose home is a window opens docked once the person docked it', () => {
    const s = shellOf({}, { ...demand, home: 'float' });
    s.show('plot');
    expect(findView(s.layout.value, 'plot')!.window).toBeDefined();
    s.dock('plot');
    s.close('plot');
    s.show('plot');
    expect(findView(s.layout.value, 'plot')!.window).toBeUndefined();
    const t = shellOf({}, { ...demand, home: 'float' });
    t.restore(through(s.save()));
    t.show('plot');
    expect(findView(t.layout.value, 'plot')!.window).toBeUndefined();
  });

  it('an on-demand band comes back at the size kept of it; fitted again, none', () => {
    const s = strip(shellOf());
    s.bands.setSize('strip', 70);
    const stored = through(s.save());
    expect(stored.places).toEqual({ strip: { size: 70 } });
    s.close('strip');
    expect(findView(s.layout.value, 'strip')).toBeUndefined();
    s.show('strip');
    expect(size(s)).toBe(70);
    const t = shellOf();
    t.restore(stored);
    expect(size(strip(t))).toBe(70);
    t.bands.fit('strip');
    t.close('strip');
    expect('places' in t.save()).toBe(false);
    t.show('strip');
    expect(size(t)).toBeUndefined();
  });

  it('a reset forgets it, its undo brings it back', () => {
    const s = shellOf({}, demand);
    s.show('plot');
    s.float('plot');
    s.setWindowRect(findView(s.layout.value, 'plot')!.group.id, moved);
    s.close('plot');
    expect(s.resetLayout({ by: 'person' })).toBeUndefined();
    expect('places' in s.save()).toBe(false);
    s.undoLayout();
    s.show('plot');
    expect(rectOf(s, 'plot')).toEqual(moved);
  });

  it('a window docked whole is remembered by each of its views', () => {
    const s = shellOf();
    s.float('plot');
    const window = findView(s.layout.value, 'plot')!.group.id;
    s.setWindowRect(window, moved);
    s.move('form', { kind: 'tab', group: window });
    s.merge(window, 'right');
    s.float('form');
    expect(rectOf(s, 'form')).toEqual(moved);
  });
});

describe('freeCorner', () => {
  const area = { width: 1000, height: 700 };
  const size = { width: 300, height: 200 };
  const at = (r: Rect | undefined) => r && [r.x, r.y];
  const take = (x: number, y: number): Rect => ({ x, y, width: 50, height: 50 });
  const corners = {
    'top-right': take(900, 20),
    'top-left': take(20, 20),
    'bottom-left': take(20, 600),
    'bottom-right': take(900, 600),
  };

  it('takes the top right first, then each corner in turn as the one before is taken', () => {
    const o = { inset: 16 };
    expect(at(freeCorner(area, size, [], o))).toEqual([684, 16]);
    expect(at(freeCorner(area, size, [corners['top-right']], o))).toEqual([16, 16]);
    expect(at(freeCorner(area, size, [corners['top-right'], corners['top-left']], o))).toEqual([16, 484]);
    const three = [corners['top-right'], corners['top-left'], corners['bottom-left']];
    expect(at(freeCorner(area, size, three, o))).toEqual([684, 484]);
    expect(freeCorner(area, size, [...three, corners['bottom-right']], o)).toBeUndefined();
  });

  it('is a corner of the part of the area given (under a band)', () => {
    const o = { inset: 16, within: { x: 200, y: 40, width: 800, height: 660 } };
    expect(at(freeCorner(area, size, [], o))).toEqual([684, 56]);
    expect(at(freeCorner(area, size, [{ x: 0, y: 0, width: 1000, height: 40 }], o))).toEqual([684, 56]);
    expect(at(freeCorner(area, size, ['top-right'], o))).toEqual([216, 56]);
  });
});

describe('a new window without a kept place', () => {
  it('opens at the first free corner when the app gives what is occupied, in turn', () => {
    let taken: Rect[] = [];
    const s = shellOf({ windowCorners: { occupied: () => taken, inset: 16 } });
    s.float('plot');
    expect(rectOf(s, 'plot')).toMatchObject({ x: 684, y: 16 });
    taken = [rectOf(s, 'plot')];
    s.float('form');
    expect(rectOf(s, 'form')).toMatchObject({ x: 16, y: 16 });
  });

  it('a window hidden in its place takes no corner', () => {
    const s = shellOf({ windowCorners: { occupied: () => [], inset: 16 } });
    s.float('plot');
    s.close('plot');
    s.float('form');
    expect(rectOf(s, 'form')).toMatchObject({ x: 684, y: 16 });
  });

  it('opens below the bands over the content and around the panes', () => {
    const s = shellOf({ windowCorners: { occupied: () => ['top-right'], inset: 16 } });
    s.registerViews([
      def('ruler', { home: 'band', region: { size: 40 } }),
      def('track', { home: 'band', band: { mode: 'push' }, region: { size: 60 } }),
    ]);
    s.show('ruler');
    s.show('track');
    s.float('plot');
    expect(rectOf(s, 'plot')).toMatchObject({ x: 16, y: 116 });
  });

  it('keeps the cascade without it, and a kept place wins', () => {
    const s = shellOf();
    s.float('plot');
    expect(rectOf(s, 'plot')).toMatchObject({ x: 16, y: 16 });
    const t = shellOf({ windowCorners: { occupied: () => [], inset: 16 } });
    t.float('plot');
    t.setWindowRect(findView(t.layout.value, 'plot')!.group.id, moved);
    t.close('plot');
    t.float('plot');
    expect(rectOf(t, 'plot')).toEqual(moved);
  });
});
