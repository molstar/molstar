/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What stands before a cap, a header and orders by state (shell §2, §2.1, Bands): with none of them the bands at an
// edge all open, a band has its little chrome (no header line, its fold at its end, folded to the corner stack), its
// menu's rows are as built, and a view whose `visible` turns false and back keeps its place, its group's size and its
// body.

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it } from 'vitest';
import { flush } from '../../dom/index.js';
import { bandMenu } from '../band-view.js';
import { bandsOf, findGroup, findView } from '../layout.js';
import { type Mounted, mountShell, probeView } from './fixture.js';

let m: Mounted | undefined;
afterEach(() => {
  m?.dispose();
  m = undefined;
});

function mountTracks(): Mounted {
  m = mountShell(
    ['one', 'two', 'three'].map((id) => probeView(id, { region: { size: 40 }, moves: true })),
    { moves: 'all' },
  );
  m.shell.setArea(800, 600);
  flush();
  return m;
}

const band = (m: Mounted, ref: string) => m.q<HTMLElement>(`[data-band="${ref}"]`)!;

describe('bands as built', () => {
  it('opens every band asked for at one edge; the placement says only that it changed', () => {
    const m = mountTracks();
    for (const id of ['one', 'two', 'three'])
      expect(m.shell.place(id, 'band', 'top')).toEqual({ ok: true, changed: true });
    flush();
    expect(bandsOf(m.shell.layout.value).map((b) => [b.views[0], !!b.folded])).toEqual([
      ['one', false],
      ['two', false],
      ['three', false],
    ]);
    expect(m.shell.bands.geometry.value.boxes.map((b) => b.ref)).toEqual(['one', 'two', 'three']);
  });

  it('has its little chrome: no header line, its fold at its end; folded, its button in the corner stack', () => {
    const m = mountTracks();
    m.shell.place('one', 'band', 'top');
    flush();
    expect(band(m, 'one').querySelector('[data-band-header]')).toBeNull();
    const fold = band(m, 'one').querySelector<HTMLButtonElement>('[data-band-end] [data-band-fold] button')!;
    expect(fold.getAttribute('aria-label')).toBe('Fold One');
    fold.click();
    flush();
    expect(band(m, 'one').hidden).toBe(true);
    expect(m.shell.bands.boxOf('one')).toBeUndefined();
    expect(m.qa('[data-band-stack] [data-band-fold="unfold"] button').map((b) => b.getAttribute('aria-label'))).toEqual(
      ['Unfold One'],
    );
  });

  it('has its menu rows as built: Over, Pushing, Move to, Nearer the edge where it can, Hide', () => {
    const m = mountTracks();
    m.shell.place('one', 'band', 'top');
    m.shell.place('two', 'band', 'top');
    expect(bandMenu(m.shell, 'one').map((r) => r.id)).toEqual(['band-over', 'band-push', 'band-move', 'band-hide']);
    expect(bandMenu(m.shell, 'two').map((r) => r.id)).toEqual([
      'band-over',
      'band-push',
      'band-move',
      'band-nearer',
      'band-hide',
    ]);
    m.shell.bands.fold('two', true);
    expect(bandMenu(m.shell, 'two')[0].id).toBe('band-fold');
  });
});

describe('a view whose `visible` turns false and back', () => {
  it('keeps its place among its group’s views, the group’s size and its body (its scroll)', () => {
    const shown = new State(true);
    m = mountShell([probeView('a'), probeView('b'), probeView('c', { visible: shown })]);
    const s = m.shell;
    s.show('c');
    flush();
    const group = findView(s.layout.value, 'c')!.group.id;
    s.resize(group, 400);
    const body = m.q<HTMLElement>('[data-probe="c"]')!.parentElement!;
    body.scrollTop = 120;
    shown.set(false);
    flush();
    expect(findGroup(s.layout.value, group)!.group.active).not.toBe('c');
    shown.set(true);
    flush();
    expect(findGroup(s.layout.value, group)!.group.views).toEqual(['a', 'b', 'c']);
    expect(findGroup(s.layout.value, group)!.group.size).toBe(400);
    s.show('c');
    flush();
    expect(m.q<HTMLElement>('[data-probe="c"]')!.parentElement).toBe(body);
    expect(body.scrollTop).toBe(120);
  });
});
