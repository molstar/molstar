// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Legends before the view first settles (_spec/commands.md "Legends"): a source still answering holds back no other
// layer's legend; once settled, a frame that is not derives none.

import type { FormatRuntime, RegionAnswer } from '@molstar/seq-core/data';
import { createSeqSpec } from '@molstar/seq-core/lang';
import { afterEach, describe, expect, it } from 'vitest';
import { viewerItem } from '../config.js';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import { createSeqViewer, type SeqViewer } from '../viewer.js';
import { type Frames, installFrames } from './frames.js';

const N = 400;

/** A source that opens at once and answers when let. */
function slow() {
  let answer = () => {};
  const held = new Promise<void>((done) => {
    answer = done;
  });
  const runtime: FormatRuntime = {
    name: 'slow',
    formats: ['slow'],
    async open() {
      return {
        coverage: {
          systems: [{ name: 'chr', length: N, alphabet: 'dna' }],
          shapes: [{ system: 'chr', shape: 'ranges' }],
          levels: [1],
        },
        read: async (): Promise<RegionAnswer> => {
          await held;
          const none = new Int32Array(0);
          return { ok: true, tables: { ranges: { form: 'list', start: none, end: none } } as never };
        },
        dispose() {},
      };
    },
  };
  return { runtime, answer: () => answer() };
}

function spec() {
  const b = createSeqSpec();
  const file = b.data.source('file', { format: 'slow', uri: 'slow:chr' });
  const c = b.data.sequence('chr', { alphabet: 'dna', letters: 'ACGT'.repeat(N / 4) });
  const kinds = b.data.ranges('kinds', {
    target: c,
    rows: { start: [10, 100], end: [60, 160], id: ['a', 'b'], category: ['exon', 'intron'] },
  });
  const late = b.data.ranges('late', { target: c, source: file });
  b.views.view('v', (v) => {
    const s = v.section('s', { of: c });
    s.track('kinds', { label: 'Kinds' }).layer('kinds', { type: 'ranges', data: kinds });
    s.track('late').layer('late', { type: 'ranges', data: late });
  });
  return b.build();
}

let frames: Frames | undefined;
let viewer: SeqViewer | undefined;
afterEach(() => {
  viewer?.retire();
  frames?.restore();
  viewer = undefined;
  frames = undefined;
});

describe('legends while a source still answers', () => {
  it('are there at the first still frame; after the view settled, a frame that is not derives none', async () => {
    frames = installFrames();
    const { runtime, answer } = slow();
    const base = DefaultSeqViewerSpec();
    const v = createSeqViewer({
      ...base,
      ui: undefined,
      registry: [...(base.registry ?? []), { kind: 'format-runtime', runtime }],
      config: [[viewerItem('viewport.maxPxPerPosition'), 1000]],
    });
    viewer = v;
    await v.load(spec());
    v.resize(600);
    // the view still moves (a mount's sizes) when it asks for its tiles
    v.view.setRange('/views/v/s', 0, 300);
    frames.flush();
    frames.flush();
    // the view rests, its other source not answered yet
    for (let i = 0; i < 6; i++) {
      await new Promise((done) => setTimeout(done, 0));
      frames.timers.fire();
      frames.flush();
    }
    expect(v.store.store.settled.value).toBe(false);
    expect(v.legends.legends.value.map((l) => l.title)).toEqual(['Kinds']);
    answer();
    expect(await v.settle()).toBe(true);
    expect(v.legends.legends.value.map((l) => l.title)).toEqual(['Kinds']);
    const n = v.legends.derived;
    v.view.setRange('/views/v/s', 20, 200);
    frames.flush();
    expect(v.legends.derived).toBe(n);
  });
});
