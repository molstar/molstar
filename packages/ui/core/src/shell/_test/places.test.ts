/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { freeCorner, findView, type Rect, validateLayout } from '../layout.js';
import { ShellModel, type ShellViewDef } from '../shell-model.js';
import { standardParts } from '../standard-parts.js';

// A window's place kept with the layout (shell §2, Window geometry) and the free corner a new window takes.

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
    expect(saved.places.plot).toEqual(moved);
    expect(saved.places.form).toEqual(rectOf(a, 'form'));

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
    expect(validateLayout({ ...ok, places: { plot: moved } })?.places).toEqual({ plot: moved });
    // a bad entry is dropped, the layout and the good entries kept
    const some = validateLayout({ ...ok, places: { plot: { x: 1 }, form: moved } });
    expect(some?.places).toEqual({ form: moved });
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

  it('lies under a top inset (a band)', () => {
    expect(at(freeCorner(area, size, [], { inset: 16, top: 40 }))).toEqual([684, 56]);
    const band = { x: 0, y: 0, width: 1000, height: 40 };
    expect(at(freeCorner(area, size, [band], { inset: 16, top: 40 }))).toEqual([684, 56]);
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
