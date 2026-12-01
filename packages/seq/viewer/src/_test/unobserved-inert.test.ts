/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A unit's unobserved positions kept inert (_spec/README.md "Configuration", `selection.unobserved`): `live` (the
// default) hovers them as any; `inert` hovers none of them (no box, no card) and a drag across them never selects them.

import { createSeqSpec } from '@molstar/seqx-core/lang';
import { partOf } from '@molstar/seqx-core/query';
import { afterEach, describe, expect, it } from 'vitest';
import { FakeCanvas } from '../canvas/_test/recording.js';
import { CanvasBackend } from '../canvas/backend.js';
import { viewerItem } from '../config.js';
import { DefaultSeqViewerSpec } from '../default-spec.js';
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

async function make(unobserved: 'live' | 'inert') {
  frames = installFrames();
  const viewer = createSeqViewer({
    ...DefaultSeqViewerSpec(),
    ui: undefined,
    config: [[viewerItem('selection.unobserved'), unobserved]],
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
});
