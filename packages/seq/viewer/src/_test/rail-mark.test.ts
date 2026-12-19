/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The ruler rail's place mark (_spec/behaviors.md "Input", Navigators): outside the window the hovered place is marked on the
// rail, and the mark follows the pointer at every move along it (each move a change of the window's hover, drawn),
// gone when the pointer leaves.

import { createSeqSpec } from '@molstar/seq-core/lang';
import { afterEach, describe, expect, it } from 'vitest';
import { FakeCanvas } from '../canvas/_test/recording.js';
import { CanvasBackend } from '../canvas/backend.js';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import { createSeqViewer, type SeqViewer } from '../viewer.js';
import { type Frames, installFrames } from './frames.js';

let frames: Frames | undefined;
const viewers: SeqViewer[] = [];
afterEach(() => {
  for (const v of viewers.splice(0)) v.retire();
  frames?.restore();
  frames = undefined;
});

/** The rail's place mark in the overlay's last draw: its x (the capsule's top centre), undefined when none is drawn. */
function markX(calls: readonly string[], railY: number): number | undefined {
  // the mark is the one capsule across the rail's line: a vertical path starting above it
  for (const c of calls) {
    const m = /^moveTo\(([-\d.]+), ([-\d.]+)\)$/.exec(c);
    if (m && Number(m[2]) < railY - 1) return Number(m[1]);
  }
  return undefined;
}

describe('the ruler rail’s place mark', () => {
  it('follows the hovered place at every move along the rail, and goes when the pointer leaves', async () => {
    frames = installFrames();
    const v = createSeqViewer({ ...DefaultSeqViewerSpec(), ui: undefined });
    viewers.push(v);
    const overlay = new FakeCanvas();
    v.useBackend(new CanvasBackend(new FakeCanvas(), overlay, new FakeCanvas()));
    const b = createSeqSpec({ title: 'a ruler and its rail' });
    const p = b.data.sequence('p', { alphabet: 'protein', letters: 'ACDEFGHIKL'.repeat(30) });
    b.views.view('main', (w) => {
      const s = w.section('s', { of: p });
      s.track('ruler').layer('ruler', { type: 'ruler' });
      s.track('l').layer('l', { type: 'letters' });
    });
    await v.load(b.build());
    v.resize(800);
    await v.settle();
    frames.flush();
    const section = () => v.frame!.layout.sections[0];
    // zoomed in: the window over 1–100, the rest of the rail a place to hover
    v.view.setRange(section().rail!.system, 1, 100);
    frames.flush();
    const r = section().rail!;
    const k = r.width / r.total;
    const seen: number[] = [];
    for (const u of [150, 200, 230, 260, 290]) {
      overlay.context.take();
      v.input.move(r.x + u * k, r.y);
      frames.flush();
      const x = markX(overlay.context.take(), r.y);
      expect(x).toBeDefined();
      expect(Math.abs(x! - (r.x + u * k))).toBeLessThan(1);
      seen.push(x!);
    }
    expect(new Set(seen).size).toBe(5);
    // the pointer leaves: no mark
    overlay.context.take();
    v.input.leave();
    frames.flush();
    expect(markX(overlay.context.take(), r.y)).toBeUndefined();
  });
});
