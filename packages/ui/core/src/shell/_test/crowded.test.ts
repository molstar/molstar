/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The crowded rule (shell §3.3), headless: at 800 px three columns beside the main area (the two side columns and a
// group beside the main area) leave the content under `MinMainSize` at their least sizes, so the side column opened
// last folds (the person's fold: its rail button or edge shows), one undo step when the person's act caused it, none
// for a resize; widening back never unfolds it.

import { describe, expect, it } from 'vitest';
import { edgeOf, findView, MinMainSize, RailWidth, RightGroup, type ShellLayout } from '../layout.js';
import { ShellModel, type ShellViewDef } from '../shell-model.js';
import { standardParts } from '../standard-parts.js';

const view = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
  id,
  title: id,
  icon: 'box',
  render: { mount: () => () => {} },
  ...extra,
});

type Docking = 'beside' | 'over';

/** Files at the left, then Notes at the right, opened in that order; Outline beside the main area (a third column). */
function crowded(docking: Docking, width: number) {
  const s = new ShellModel({ parts: standardParts(), docking, moves: 'all' });
  s.registerViews([
    view('files', { home: 'left' }),
    view('notes', { home: 'right' }),
    view('outline', { home: 'left' }),
    view('log', { home: 'bottom' }),
  ]);
  s.setWidth(width);
  s.setArea(width - (docking === 'beside' ? RailWidth : 0), 600);
  s.show('files');
  s.show('notes');
  s.show('log');
  return s;
}

const third = (s: ShellModel) => s.move('outline', { kind: 'split', node: 'main', side: 'right' }, { by: 'person' });
const foldOf = (l: ShellLayout, home: 'left' | 'right') => (edgeOf(l, home) as { fold?: { by: string } }).fold;
const sizeOf = (l: ShellLayout, ref: string) => findView(l, ref)!.group.size ?? 0;
/** The content's width: the shell less the rail and the columns that take their size (the right one folded). */
const contentWidth = (s: ShellModel, width: number) => {
  const l = s.layout.value;
  const left = foldOf(l, 'left') ? 28 : sizeOf(l, 'files');
  const right = foldOf(l, 'right') ? 0 : sizeOf(l, 'notes');
  return width - RailWidth - left - right - sizeOf(l, 'outline');
};

describe('the crowded rule (800 px, three columns)', () => {
  it.each(['beside', 'over'] as const)(
    'the side column opened last folds, the content keeps its least (%s)',
    (docking) => {
      const s = crowded(docking, 800);
      expect(third(s)).toBeUndefined();
      const l = s.layout.value;
      // Notes opened last: its column folds as the person's fold (into the rail); Files stays open
      expect(foldOf(l, 'right')).toEqual({ by: 'person' });
      expect(foldOf(l, 'left')).toBeUndefined();
      expect(findView(l, 'outline')!.group.fold).toBeUndefined();
      expect(contentWidth(s, 800)).toBeGreaterThanOrEqual(MinMainSize);
      if (docking === 'over') expect(s.free.value.width).toBeGreaterThanOrEqual(MinMainSize);
    },
  );

  it('a third column that shows again folds another in the same write', () => {
    const s = crowded('over', 1600);
    third(s);
    s.close('outline');
    s.setWidth(800);
    s.setArea(800, 600);
    expect(foldOf(s.layout.value, 'right')).toBeUndefined();
    s.show('outline');
    expect(foldOf(s.layout.value, 'right')).toEqual({ by: 'shell' });
    expect(contentWidth(s, 800)).toBeGreaterThanOrEqual(MinMainSize);
  });

  it('the person’s act that crowded is one undo step with its fold', () => {
    const s = crowded('over', 800);
    const home = findView(s.layout.value, 'outline')!.group.id;
    third(s);
    expect(foldOf(s.layout.value, 'right')).toBeDefined();
    expect(s.undoLayout()).toBe(true);
    expect(findView(s.layout.value, 'outline')!.group.id).toBe(home);
    expect(foldOf(s.layout.value, 'right')).toBeUndefined();
    expect(s.canUndoLayout.value).toBe(false);
  });

  it.each(['beside', 'over'] as const)(
    'a resize to 800 folds as the shell’s fold: no undo step, never saved, unfolded by itself at 1440 (%s)',
    (docking) => {
      const s = crowded(docking, 1440);
      const home = findView(s.layout.value, 'outline')!.group.id;
      third(s);
      expect(foldOf(s.layout.value, 'right')).toBeUndefined();
      s.setWidth(800);
      s.setArea(800 - (docking === 'beside' ? RailWidth : 0), 600);
      expect(foldOf(s.layout.value, 'right')).toEqual({ by: 'shell' });
      expect(contentWidth(s, 800)).toBeGreaterThanOrEqual(MinMainSize);
      if (docking === 'over') expect(s.free.value.width).toBeGreaterThanOrEqual(MinMainSize);
      // the app's wake is its rests', never the shell's fold
      s.wake(RightGroup);
      expect(foldOf(s.layout.value, 'right')).toEqual({ by: 'shell' });
      // never saved as a fold: the layout kept has the column open
      expect(foldOf(s.save(), 'right')).toBeUndefined();
      s.setWidth(1440);
      s.setArea(1440 - (docking === 'beside' ? RailWidth : 0), 900);
      expect(foldOf(s.layout.value, 'right')).toBeUndefined();
      // the resize made no step: one undo takes back the person's move, and nothing is left
      expect(s.undoLayout()).toBe(true);
      expect(findView(s.layout.value, 'outline')!.group.id).toBe(home);
      expect(s.canUndoLayout.value).toBe(false);
    },
  );

  it('the person’s act that crowded folds as theirs: a widening never unfolds it', () => {
    const s = crowded('over', 800);
    third(s);
    expect(foldOf(s.layout.value, 'right')).toEqual({ by: 'person' });
    s.setWidth(1440);
    s.setArea(1440, 900);
    expect(foldOf(s.layout.value, 'right')).toEqual({ by: 'person' });
    expect(foldOf(s.save(), 'right')).toEqual({ by: 'person' });
  });

  it('unfolded by hand while crowded, the column stays open and the one opened before it folds', () => {
    const s = crowded('over', 800);
    third(s);
    s.unfold(RightGroup, undefined, { by: 'person' });
    expect(foldOf(s.layout.value, 'right')).toBeUndefined();
    expect(foldOf(s.layout.value, 'left')).toEqual({ by: 'person' });
    expect(s.free.value.width).toBeGreaterThanOrEqual(MinMainSize);
  });

  it('a column the app rests is not folded by the rule; one column alone is never folded', () => {
    const s = crowded('over', 800);
    s.rest(RightGroup);
    third(s);
    expect(foldOf(s.layout.value, 'right')).toEqual({ by: 'part' });
    expect(foldOf(s.layout.value, 'left')).toBeUndefined();
    // a shell narrower than one column and the content: the column stays (compact's width, §3.7)
    const one = new ShellModel({ parts: standardParts(), docking: 'over', moves: 'all' });
    one.registerViews([view('notes', { home: 'right' })]);
    one.show('notes');
    one.setWidth(400);
    expect(foldOf(one.layout.value, 'right')).toBeUndefined();
  });
});

describe('the crowded rule is the desktop layout’s', () => {
  it('below the compact width two columns fold nothing; back at 1440 and saved, unchanged', () => {
    const s = new ShellModel({ parts: standardParts(), docking: 'over', moves: 'all' });
    s.registerViews([view('files', { home: 'left' }), view('notes', { home: 'right' })]);
    s.setWidth(1440);
    s.show('files');
    s.show('notes');
    const saved = JSON.stringify(s.save());
    s.setWidth(600);
    expect(s.mode.value).toBe('compact');
    expect(foldOf(s.layout.value, 'left')).toBeUndefined();
    expect(foldOf(s.layout.value, 'right')).toBeUndefined();
    s.setWidth(1440);
    expect(foldOf(s.layout.value, 'left')).toBeUndefined();
    expect(foldOf(s.layout.value, 'right')).toBeUndefined();
    expect(JSON.stringify(s.save())).toBe(saved);
  });

  it('embedded: three columns at 800 fold nothing', () => {
    const s = crowded('over', 800);
    s.setModeOption('embedded');
    third(s);
    expect(foldOf(s.layout.value, 'left')).toBeUndefined();
    expect(foldOf(s.layout.value, 'right')).toBeUndefined();
  });
});

describe('the crowded rule after a layout replaced', () => {
  it('an undo write keeps the column that opens in it; the one open before folds', () => {
    const s = crowded('over', 1440);
    third(s);
    s.setWidth(800);
    s.setArea(800, 600);
    // the shell folded Notes' column (opened last); the person then closes Log: one step, kept with Notes open
    expect(foldOf(s.layout.value, 'right')).toEqual({ by: 'shell' });
    s.close('log', { by: 'person' });
    expect(s.undoLayout()).toBe(true);
    // Notes' column opens in the undo's write: kept; Files', open before, folds (the shell's)
    expect(foldOf(s.layout.value, 'right')).toBeUndefined();
    expect(foldOf(s.layout.value, 'left')).toEqual({ by: 'shell' });
    expect(s.free.value.width).toBeGreaterThanOrEqual(MinMainSize);
  });
});

describe('the docked sizes’ clamp', () => {
  it('a column beside the main area whose views are all hidden takes no width', () => {
    const s = crowded('over', 1440);
    third(s);
    s.close('outline', { by: 'person' });
    expect(findView(s.layout.value, 'outline')).toBeDefined();
    s.setWidth(900);
    const l = s.layout.value;
    expect(sizeOf(l, 'files') + sizeOf(l, 'notes')).toBe(900 - RailWidth - MinMainSize);
  });
});
