/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A rest is its group's own (shell §2 Folds, §3.3): a side column's head the app rests folds alone, the groups under it
// open; the person's fold of the head, and the shell's (the crowded rule), fold the column whole; a column with nothing
// open folds whole.

import { afterEach, describe, expect, it } from 'vitest';
import { flush } from '../../dom/index.js';
import { columnFolded, edgeHead, isFolded } from '../folds.js';
import { findView, type GroupNode, RightGroup } from '../layout.js';
import { type Mounted, mountShell, probeView } from './fixture.js';

let m: Mounted | undefined;
afterEach(() => {
  m?.dispose();
  m = undefined;
  document.body.innerHTML = '';
});

/** Home and Layers in the rail's group, Plot under it; Files at the left, Notes under it. */
function mount() {
  m = mountShell(
    [
      probeView('home', { place: 'head', order: 0 }),
      probeView('layers', { order: 1 }),
      probeView('plot', { order: 2 }),
      probeView('files', { home: 'left' }),
      probeView('notes', { home: 'left' }),
    ],
    { moves: 'all' },
  );
  const s = m.shell;
  for (const v of ['home', 'plot', 'files', 'notes']) s.show(v);
  s.move('plot', { kind: 'split', node: RightGroup, side: 'bottom' });
  const left = edgeHead(s.layout.value, 'left')!.id;
  s.move('notes', { kind: 'split', node: left, side: 'bottom' });
  flush();
  const groupOf = (ref: string) => findView(s.layout.value, ref)!.group.id;
  const open = (g: GroupNode) => !g.fold;
  const shows = (ref: string) => m!.groupNode(groupOf(ref))!.dataset.shown !== 'false';
  return { s, left, groupOf, open, shows };
}

describe('a side column’s head rested by the app', () => {
  it('the right head rests alone: Plot under it stays open and drawn, the head draws nothing, no rail button selected', () => {
    const { s, groupOf, open, shows } = mount();
    s.rest(RightGroup);
    flush();
    const l = s.layout.value;
    expect(isFolded(l, groupOf('plot'))).toBe(false);
    expect(columnFolded(l, 'right', open)).toBe(false);
    expect([shows('plot'), shows('home')]).toEqual([true, false]);
    expect(m!.railButton('Home')!.getAttribute('aria-selected')).toBe('false');
    // a press on its rail button brings it back, the column open
    m!.railButton('Layers')!.click();
    flush();
    expect(findView(s.layout.value, 'layers')!.group.fold).toBeUndefined();
    expect([shows('plot'), shows('layers')]).toEqual([true, true]);
  });

  it('the left head rests alone to its header; Notes under it stays open', () => {
    const { s, left, groupOf, open, shows } = mount();
    s.rest(left);
    flush();
    expect(columnFolded(s.layout.value, 'left', open)).toBe(false);
    expect(isFolded(s.layout.value, groupOf('notes'))).toBe(false);
    expect([shows('files'), shows('notes')]).toEqual([true, true]);
    expect(m!.groupNode(left)!.hasAttribute('data-folded')).toBe(true);
    s.wake(left);
    flush();
    expect(m!.groupNode(left)!.hasAttribute('data-folded')).toBe(false);
  });

  it('with nothing else open the column folds whole; the person’s fold of a head still folds the column', () => {
    const { s, groupOf, open } = mount();
    s.rest(RightGroup);
    s.fold(groupOf('plot'));
    expect(columnFolded(s.layout.value, 'right', open)).toBe(true);
    s.unfold(groupOf('plot'));
    // the person's fold of the rested head makes it theirs: the column folds
    s.fold(RightGroup);
    expect(findView(s.layout.value, 'home')!.group.fold).toEqual({ by: 'person' });
    expect(isFolded(s.layout.value, groupOf('plot'))).toBe(true);
    expect(columnFolded(s.layout.value, 'right', open)).toBe(true);
  });

  it('a lower group shown under a rested head leaves the head rested', () => {
    const { s, groupOf } = mount();
    s.rest(RightGroup);
    s.fold(groupOf('plot'));
    s.show('plot');
    expect(findView(s.layout.value, 'plot')!.group.fold).toBeUndefined();
    expect(findView(s.layout.value, 'home')!.group.fold).toEqual({ by: 'part' });
  });
});
