/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A unit's unobserved positions kept inert (_spec/commands.md "Configuration", `selection.unobserved`): `live` (the
// default) hovers them as any; `inert` hovers none of them (no box, no card) and a drag across them never selects them;
// a lens is over them all the same (_spec/models.md "Lenses"): their letters are drawn, to be read.

import { createSeqSpec } from '@molstar/seq-core/lang';
import { partOf } from '@molstar/seq-core/query';
import { afterEach, describe, expect, it } from 'vitest';
import { FakeCanvas } from '../canvas/_test/recording.js';
import { CanvasBackend } from '../canvas/backend.js';
import { viewerItem } from '../config.js';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import { createLenses } from '../lens.js';
import { unobservedRanges } from '../models/unobserved.js';
import { createSeqViewer, type SeqViewer } from '../viewer.js';
import { type Frames, installFrames } from './frames.js';

let frames: Frames | undefined;
const viewers: SeqViewer[] = [];

afterEach(() => {
  for (const v of viewers.splice(0)) v.retire();
  frames?.restore();
  frames = undefined;
});

const Unit = '/data/c/u0';

/** A unit of 40 positions modeled 10 to 30. */
function spec() {
  const b = createSeqSpec({ title: 'a unit modeled 10 to 30' });
  const seq = b.data.sequence('p', { alphabet: 'protein', letters: 'ACDEFGHIKL'.repeat(4) });
  const complex = b.data.complex('c', { name: 'c' }, (c) => {
    c.unit('u0', { of: seq, chain: 'A', observed: { start: [10], end: [30] } });
  });
  b.views.view('main', (v) => v.section('s', { of: complex }, (s) => s.track('r').layer('l', { type: 'letters' })));
  return b.build();
}

async function make(unobserved: 'live' | 'inert', config: [string, unknown][] = []) {
  frames = installFrames();
  const viewer = createSeqViewer({
    ...DefaultSeqViewerSpec(),
    ui: undefined,
    config: [
      [viewerItem('selection.unobserved'), unobserved],
      ...config.map(([k, v]) => [viewerItem(k as never), v] as const),
    ] as never,
  });
  viewers.push(viewer);
  viewer.useBackend(new CanvasBackend(new FakeCanvas(), new FakeCanvas(), new FakeCanvas()));
  await viewer.load(spec());
  viewer.resize(800);
  await viewer.settle();
  frames.flush();
  return viewer;
}

/** The positions hovered as the pointer crosses the letters. */
function hovered(viewer: SeqViewer): Set<number> {
  const box = viewer.frame!.layout.sections[0].tracks[0].box;
  const y = box.y + box.height / 2;
  const out = new Set<number>();
  for (let x = box.x + 1; x < box.x + box.width; x += 4) {
    viewer.input.move(x, y);
    frames!.flush();
    const r = viewer.hover.location() && partOf(viewer.hover.location()!, Unit)?.ranges;
    if (r?.length) out.add(r[0]);
  }
  return out;
}

describe('a unit’s unobserved positions', () => {
  it('the unit’s unobserved ranges: before and after its observed run', async () => {
    const v = await make('live');
    expect(unobservedRanges(v.spec.model.value, Unit)).toEqual([0, 10, 30, 40]);
  });

  it('`live`: hovered as any; `inert`: none of them hovered, the observed ones still', async () => {
    const live = hovered(await make('live'));
    expect([...live].some((p) => p < 10 || p >= 30)).toBe(true);
    const inert = hovered(await make('inert'));
    expect(inert.size).toBeGreaterThan(10);
    expect([...inert].every((p) => p >= 10 && p < 30)).toBe(true);
  });

  it('`inert`: a drag across them selects only the observed positions', async () => {
    const v = await make('inert');
    const hit = (p: number) => ({ system: Unit, position: p + 0.5, layer: 'l' });
    expect(v.selection.beginDrag(hit(2))).toBe(true);
    v.selection.dragTo(36, hit(36));
    v.selection.endDrag();
    expect([...(partOf(v.selection.value.value.shown, Unit)?.ranges ?? [])]).toEqual([10, 30]);
  });

  it('`inert`: a lens is over each of them, hovered or not, and goes with the pointer', async () => {
    // its letters too small to read, the lens at once
    const v = await make('inert', [
      ['lens.belowPx', 100],
      ['lens.showMs', 0],
      ['lens.graceMs', 0],
    ]);
    const lenses = createLenses(v);
    const lens = lenses.follower.value;
    const box = v.frame!.layout.sections[0].tracks[0].box;
    const y = box.y + box.height / 2;
    const at = (p: number) => v.input.move(box.x + ((p + 0.5) * box.width) / 40, y);
    const read: (number | undefined)[] = [];
    // straight onto one, on to the next, across the modeled ones and out at the other end
    for (const p of [3, 4, 20, 35, 36]) {
      at(p);
      frames!.flush();
      expect(v.hover.active).toBe(p === 20);
      read.push(lens.shown.value && lens.current.value);
    }
    expect(read).toEqual([3, 4, 20, 35, 36]);
    // off the letters from an unmodeled one: nothing was hovered, and it goes
    v.input.move(box.x + box.width / 2, box.y + box.height + 200);
    expect(lens.shown.value).toBeUndefined();
    at(36);
    expect(lens.shown.value).toBeDefined();
    v.input.leave();
    expect(lens.shown.value).toBeUndefined();
    lenses.dispose();
  });
});
