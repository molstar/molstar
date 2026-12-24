/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A placed view's size by side and by share (shell §2.1, A placed view's size by side): a side's own size where given,
// else the one size, else 40 %; a share of the free rectangle along that side.

import { describe, expect, it } from 'vitest';
import { findView } from '../layout.js';
import { ShellModel, type ShellViewDef } from '../shell-model.js';
import { regionSizeOf } from '../shell-types.js';
import { standardParts } from '../standard-parts.js';

const view = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
  id,
  title: id,
  icon: 'box',
  render: { mount: () => () => {} },
  ...extra,
});

const sizeOf = (s: ShellModel, ref: string) => findView(s.layout.value, ref)!.group.size;

describe('a placed view’s size by side', () => {
  it('resolves a side’s size, else the one size, a share of the free rectangle along that side', () => {
    const free = { width: 1000, height: 500 };
    expect(regionSizeOf(120, 'right', free)).toBe(120);
    expect(regionSizeOf('30%', 'right', free)).toBe(300);
    expect(regionSizeOf('30%', 'bottom', free)).toBe(150);
    expect(regionSizeOf({ bottom: 90, right: '25%' }, 'bottom', free)).toBe(90);
    expect(regionSizeOf({ bottom: 90, right: '25%' }, 'right', free)).toBe(250);
    expect(regionSizeOf({ bottom: 90 }, 'left', free)).toBeUndefined();
    expect(regionSizeOf(undefined, 'left', free)).toBeUndefined();
  });

  it('beside: short below and wide at the right; a side it names none of takes 40 %', () => {
    const s = new ShellModel({ parts: standardParts(), moves: 'all', docking: 'over', sizes: { left: 200 } });
    s.setArea(1200, 600);
    s.registerViews([
      view('files', { home: 'left' }),
      view('plot', { home: 'stage', region: { size: { bottom: 120, right: '50%' } } }),
    ]);
    // the free rectangle under `over`: the main area less the left column (1000 wide)
    expect(s.free.value.width).toBe(1000);
    s.place('plot', 'beside', 'bottom');
    expect(sizeOf(s, 'plot')).toBe(120);
    s.place('plot', 'beside', 'right');
    expect(sizeOf(s, 'plot')).toBe(500);
    s.place('plot', 'beside', 'left');
    expect(sizeOf(s, 'plot')).toBe(400);
  });

  it('a share follows the free rectangle it is placed in', () => {
    const s = new ShellModel({ parts: standardParts(), moves: 'all' });
    s.setArea(800, 600);
    s.registerViews([view('plot', { home: 'stage', region: { size: '25%' } })]);
    s.place('plot', 'beside', 'right');
    expect(sizeOf(s, 'plot')).toBe(200);
    s.place('plot', 'beside', 'top');
    expect(sizeOf(s, 'plot')).toBe(150);
  });

  it('a stage view shown at its home takes its side’s share', () => {
    const s = new ShellModel({ parts: standardParts(), moves: 'all' });
    s.setArea(800, 600);
    s.registerViews([view('plot', { home: 'stage', region: { side: 'bottom', size: { bottom: '50%' } } })]);
    s.show('plot');
    expect(sizeOf(s, 'plot')).toBe(300);
  });

  it('a share given before the main area is measured follows it: placed, or shown at its home', () => {
    const s = new ShellModel({ parts: standardParts(), moves: 'all' });
    s.registerViews([
      view('plot', { home: 'stage', region: { size: '40%' } }),
      view('map', { home: 'stage', region: { side: 'bottom', size: { bottom: '25%' } } }),
    ]);
    s.place('plot', 'beside', 'right');
    s.show('map');
    s.setArea(1000, 800);
    expect(sizeOf(s, 'plot')).toBe(400);
    expect(sizeOf(s, 'map')).toBe(200);
  });
});
