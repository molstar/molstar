/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The free rectangle (shell §2.1, Docking), headless: computed from the main area's size and the layout's sizes and
// folds, never measured; one change a write that moves an edge, the same object otherwise.

import { describe, expect, it } from 'vitest';
import { listen } from '@molstar/core/reactive';
import { EdgeWidth, NoFreeInsets } from '../free-rect.js';
import { findView, RailWidth, railGroup } from '../layout.js';
import { ShellModel, type ShellOptions, type ShellViewDef, UnmeasuredArea } from '../shell-model.js';
import { standardParts } from '../standard-parts.js';

const view = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
  id,
  title: id,
  icon: 'box',
  render: { mount: () => () => {} },
  ...extra,
});

/** Files at the left, Properties and Outline at the right, Notes below: 200, 220 and 120 px. */
function shell(options: ShellOptions = {}, area = true) {
  const s = new ShellModel({ parts: standardParts(), sizes: { left: 200, right: 220, bottom: 120 }, ...options });
  if (area) s.setArea(1000, 600);
  s.registerViews([
    view('files', { home: 'left' }),
    view('properties'),
    view('outline'),
    view('notes', { home: 'bottom' }),
    view('tool', { home: 'float' }),
  ]);
  // the right column rests until a view of it is shown
  s.show('properties');
  return s;
}

const groupOf = (s: ShellModel, ref: string) => findView(s.layout.value, ref)!.group.id;

/** How many times a state changed from now on. */
function changes(state: { readonly value: unknown }) {
  let n = 0;
  listen(state as never, () => n++);
  return () => n;
}

describe('free rectangle: beside', () => {
  it('is the whole main area, insets 0, whatever is docked or folded', () => {
    const s = shell();
    expect(s.docking).toBe('beside');
    expect(s.free.value).toEqual({ x: 0, y: 0, width: 1000, height: 600 });
    expect(s.freeInsets.value).toBe(NoFreeInsets);
    const free = s.free.value;
    s.fold(groupOf(s, 'files'));
    s.fold(groupOf(s, 'notes'));
    expect(s.free.value).toBe(free);
    expect(s.contentRect.value).toBe(free);
  });

  it('before the main area is measured, the unmeasured area', () => {
    const s = shell({}, false);
    expect(s.free.value).toEqual({ x: 0, y: 0, ...UnmeasuredArea });
    s.setArea(640, 480);
    expect(s.free.value).toEqual({ x: 0, y: 0, width: 640, height: 480 });
  });
});

describe('free rectangle: over', () => {
  it('the main area less the open columns, the rail and the open bottom group', () => {
    const s = shell({ docking: 'over' });
    expect(s.freeInsets.value).toEqual({ top: 0, right: 220 + RailWidth, bottom: 120, left: 200 });
    expect(s.free.value).toEqual({ x: 200, y: 0, width: 1000 - 200 - 260, height: 480 });
    expect(s.contentRect.value).toBe(s.free.value);
  });

  it('right to left, the docked tree lies mirrored: the free rectangle is between the same columns, on their side', () => {
    const s = shell({ docking: 'over' });
    s.setArea(1000, 600, true);
    expect(s.freeInsets.value).toEqual({ top: 0, right: 200, bottom: 120, left: 220 + RailWidth });
    expect(s.free.value).toEqual({ x: 260, y: 0, width: 1000 - 200 - 260, height: 480 });
    s.fold('left');
    expect(s.freeInsets.value).toEqual({ top: 0, right: EdgeWidth, bottom: 120, left: 220 + RailWidth });
    s.setArea(1000, 600);
    expect(s.freeInsets.value).toEqual({ top: 0, right: 220 + RailWidth, bottom: 120, left: EdgeWidth });
  });

  it('before the main area is measured, the unmeasured area less the parts', () => {
    const s = shell({ docking: 'over' }, false);
    expect(s.free.value).toEqual({
      x: 200,
      y: 0,
      width: UnmeasuredArea.width - 460,
      height: UnmeasuredArea.height - 120,
    });
  });

  it('each fold: the left column to its edge, the right one into the rail, the bottom group to nothing', () => {
    const s = shell({ docking: 'over' });
    s.fold(groupOf(s, 'files'));
    expect(s.freeInsets.value.left).toBe(EdgeWidth);
    s.fold(railGroup(s.layout.value)!.id);
    expect(s.freeInsets.value.right).toBe(RailWidth);
    s.fold(groupOf(s, 'notes'));
    expect(s.freeInsets.value).toEqual({ top: 0, right: RailWidth, bottom: 0, left: EdgeWidth });
    // every part folded: the main area less the edges
    expect(s.free.value).toEqual({ x: EdgeWidth, y: 0, width: 1000 - EdgeWidth - RailWidth, height: 600 });
    s.unfold(groupOf(s, 'files'));
    expect(s.freeInsets.value.left).toBe(200);
  });

  it('sizes: a resize moves its edge; the rail hidden takes the right column with it', () => {
    const s = shell({ docking: 'over' });
    const left = groupOf(s, 'files');
    s.resize(left, 300);
    expect(s.free.value.x).toBe(300);
    s.toggleRail(false);
    expect(s.freeInsets.value.right).toBe(0);
    s.toggleRail(true);
    expect(s.freeInsets.value.right).toBe(220 + RailWidth);
  });

  it('a column split in two takes its width once; a lower group folded to its header moves no edge', () => {
    const s = shell({ docking: 'over' });
    s.splitBelow('outline');
    const insets = s.freeInsets.value;
    expect(insets.right).toBe(220 + RailWidth);
    s.fold(groupOf(s, 'outline'));
    expect(s.freeInsets.value).toBe(insets);
  });

  it('a column whose views are all hidden takes nothing (its edge neither)', () => {
    const s = shell({ docking: 'over' });
    s.close('files');
    expect(s.freeInsets.value.left).toBe(0);
  });

  it('changes once a write that moves an edge, and keeps the same object at one that moves none', () => {
    const s = shell({ docking: 'over' });
    const free = s.free.value;
    const insets = s.freeInsets.value;
    const freeChanges = changes(s.free);
    // a window opened, moved and raised; a tab picked; a view split beside the content: no edge moves
    s.show('tool');
    const win = groupOf(s, 'tool');
    s.setWindowRect(win, { x: 40, y: 40, width: 300, height: 240 });
    s.raise(win);
    s.show('outline');
    s.split('outline', 'right');
    expect(s.paneNode('outline')).toBeDefined();
    expect(s.free.value).toBe(free);
    expect(s.freeInsets.value).toBe(insets);
    expect(freeChanges()).toBe(0);
    s.fold(groupOf(s, 'files'));
    expect(freeChanges()).toBe(1);
  });

  it('expanded or compact, nothing is docked over the main area', () => {
    const s = shell({ docking: 'over' });
    s.toggleExpanded(true);
    expect(s.freeInsets.value).toBe(NoFreeInsets);
    s.toggleExpanded(false);
    s.setModeOption('compact');
    expect(s.freeInsets.value).toBe(NoFreeInsets);
  });

  it('a main area smaller than the parts leaves an empty rectangle, never a negative one', () => {
    const s = shell({ docking: 'over' });
    s.setArea(300, 100);
    expect(s.free.value).toEqual({ x: 200, y: 0, width: 0, height: 0 });
  });
});

describe('the content’s share (contentRect)', () => {
  it('in over: the free rectangle less the panes placed beside the content, each at its size', () => {
    const s = shell({ docking: 'over' });
    const free = s.free.value;
    expect(s.contentRect.value).toBe(free);
    s.split('outline', 'right', 'content', 150);
    expect(s.contentRect.value).toEqual({ ...free, width: free.width - 150 });
    // a pane beside a pane: both take their part (the right column left empty: the free rectangle grows)
    s.split('properties', 'bottom', 'content', 100);
    const f = s.free.value;
    expect(f.width).toBe(1000 - 200);
    expect(s.contentRect.value).toEqual({ ...f, width: f.width - 150, height: f.height - 100 });
    // a pane of only hidden views takes none
    s.close('properties');
    expect(s.contentRect.value).toEqual({ ...f, width: f.width - 150 });
    // the free rectangle moving moves the content's share with it
    s.fold(groupOf(s, 'files'));
    expect(s.contentRect.value.x).toBe(EdgeWidth);
  });

  it('in beside: the whole main area less the panes beside the content; the same object while none', () => {
    const s = shell();
    const free = s.free.value;
    s.fold(groupOf(s, 'files'));
    expect(s.contentRect.value).toBe(free);
    s.split('outline', 'left', 'content', 240);
    expect(s.contentRect.value).toEqual({ x: 240, y: 0, width: 760, height: 600 });
  });
});
