/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A cap per edge (shell §2.1, A cap per edge): `band.maxOpen` folds the band an edge opened first as one more opens
// there; `place` says which it folded; a lower cap folds the oldest at once; the other edges are left alone.

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it } from 'vitest';
import { flush } from '../../dom/index.js';
import { bandsOf } from '../layout.js';
import type { ShellOptions } from '../shell-model.js';
import { type Mounted, mountShell, probeView } from './fixture.js';

let m: Mounted | undefined;
afterEach(() => {
  m?.dispose();
  m = undefined;
});

function mountTracks(options: ShellOptions = {}, flags: Record<string, State<boolean>> = {}): Mounted {
  m = mountShell(
    ['one', 'two', 'three', 'low'].map((id) =>
      probeView(id, { region: { size: 40 }, moves: true, visible: flags[id] }),
    ),
    { moves: 'all', ...options },
  );
  m.shell.setArea(800, 600);
  flush();
  return m;
}

const folded = (m: Mounted) => bandsOf(m.shell.layout.value).flatMap((b) => (b.folded ? [b.views[0]] : []));
const open = (m: Mounted) => m.shell.bands.geometry.value.boxes.map((b) => b.ref);

describe('a cap per edge', () => {
  it('opening one more folds the one opened first; place says which', () => {
    const m = mountTracks({ band: { maxOpen: { top: 2 } } });
    expect(m.shell.place('one', 'band', 'top')).toEqual({ ok: true, changed: true });
    expect(m.shell.place('two', 'band', 'top')).toEqual({ ok: true, changed: true });
    expect(m.shell.place('three', 'band', 'top')).toEqual({ ok: true, changed: true, folded: ['one'] });
    flush();
    expect(open(m)).toEqual(['two', 'three']);
    expect(folded(m)).toEqual(['one']);
    // drawn: the folded one waits in the corner stack, the others at their boxes
    expect(m.q<HTMLElement>('[data-band="one"]')!.hidden).toBe(true);
    expect(m.qa('[data-band-stack] [data-band-fold="unfold"] button').map((b) => b.getAttribute('aria-label'))).toEqual(
      ['Unfold One'],
    );
    // by the session's order of opening, not the stacking order: unfolding the first folds the second
    m.shell.bands.fold('one', false, { by: 'person' });
    expect(folded(m)).toEqual(['two']);
    expect(open(m)).toEqual(['one', 'three']);
  });

  it('leaves the other edges alone; a band moved in is the newest there', () => {
    const m = mountTracks({ band: { maxOpen: { top: 1 } } });
    m.shell.place('two', 'band', 'bottom');
    m.shell.place('low', 'band', 'bottom');
    m.shell.place('one', 'band', 'top');
    expect(folded(m)).toEqual([]);
    // opened before the top's band, but moved in now: the top's band folds, not the one moved in
    expect(m.shell.place('two', 'band', 'top')).toEqual({ ok: true, changed: true, folded: ['one'] });
    expect(open(m)).toEqual(['two', 'low']);
  });

  it('a lower cap folds the oldest at once; a higher one unfolds nothing', () => {
    const cap = new State<Partial<Record<'top', number>>>({ top: 3 });
    const m = mountTracks({ band: { maxOpen: cap } });
    for (const id of ['one', 'two', 'three']) m.shell.place(id, 'band', 'top');
    expect(folded(m)).toEqual([]);
    cap.set({ top: 1 });
    expect(folded(m)).toEqual(['one', 'two']);
    expect(open(m)).toEqual(['three']);
    cap.set({});
    expect(folded(m)).toEqual(['one', 'two']);
  });

  it('a band whose view comes back is the newest: the oldest folds', () => {
    const flag = new State(true);
    const m = mountTracks({ band: { maxOpen: { top: 2 } } }, { one: flag });
    m.shell.place('one', 'band', 'top');
    m.shell.place('two', 'band', 'top');
    flag.set(false);
    m.shell.place('three', 'band', 'top');
    expect(folded(m)).toEqual([]);
    flag.set(true);
    expect(folded(m)).toEqual(['two']);
    expect(open(m)).toEqual(['one', 'three']);
  });

  it("the person's opening and the cap's fold are one undo step", () => {
    const m = mountTracks({ band: { maxOpen: { top: 1 } } });
    m.shell.place('one', 'band', 'top');
    expect(m.shell.place('two', 'band', 'top', { by: 'person' })).toEqual({ ok: true, changed: true, folded: ['one'] });
    expect(m.shell.undoLayout()).toBe(true);
    expect(open(m)).toEqual(['one']);
    expect(folded(m)).toEqual([]);
  });
});

describe('the starting layout', () => {
  it('more open bands than the cap: the oldest folded as the views register', () => {
    const first = mountTracks();
    for (const id of ['one', 'two', 'three']) first.shell.place(id, 'band', 'top');
    const saved = first.shell.save();
    first.dispose();
    m = mountTracks({ layout: saved, band: { maxOpen: { top: 2 } } });
    expect(folded(m)).toEqual(['one']);
    expect(open(m)).toEqual(['two', 'three']);
  });
});

describe('the cap is the model’s own', () => {
  it('is not on the bands’ surface an app reads', () => {
    const m = mountTracks({ band: { maxOpen: { top: 1 } } });
    expect('capped' in m.shell.bands).toBe(false);
    expect('collectFolds' in m.shell.bands).toBe(false);
    expect(m.shell.bands.maxOpen.value).toEqual({ top: 1 });
  });
});
