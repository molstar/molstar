// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Legends while a source still answers (_spec/commands.md "Legends"): it holds back no other layer's legend, in the first
// document or a later one; a legend of the values in view waits for its own layer's; a frame of a pan derives none.

import { categoryColumn } from '@molstar/core/repr/tree';
import type { FormatRuntime, RegionAnswer } from '@molstar/seq-core/data';
import { createSeqSpec, theme } from '@molstar/seq-core/lang';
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

const Tile = 1024;

/** A source of ranges whose tiles answer one by one, as let: a tile's category and score are its own. */
function tiled(tiles: number) {
  const asked = new Map<number, () => void>();
  const runtime: FormatRuntime = {
    name: 'tiled',
    formats: ['tiled'],
    async open() {
      return {
        coverage: {
          systems: [{ name: 'chr', length: N * 16, alphabet: 'dna' }],
          shapes: [{ system: 'chr', shape: 'ranges' }],
          levels: [1],
        },
        read: async (r): Promise<RegionAnswer> => {
          const tile = r.start / Tile;
          await new Promise<void>((done) => asked.set(tile, done));
          const fields = [
            { name: 'category', column: categoryColumn([`kind ${tile}`]) },
            { name: 'score', column: Float32Array.of(10 * (tile + 1)) },
          ];
          const at = r.start + 100;
          const table = { form: 'list', start: Int32Array.of(at), end: Int32Array.of(at + 500), fields };
          return { ok: true, tables: { ranges: { ...table, id: categoryColumn([`i${tile}`]) } } as never };
        },
        dispose() {},
      };
    },
  };
  return { runtime, asked, all: () => asked.size === tiles };
}

/** Two layers of the tiled source, one coloured by its categories in view, one by an open score, one by a list. */
function tiledSpec() {
  const b = createSeqSpec();
  const file = b.data.source('file', { format: 'tiled', uri: 'tiled:chr' });
  const c = b.data.sequence('chr', { alphabet: 'dna', letters: 'ACGT'.repeat(N * 4) });
  const kinds = b.data.ranges('kinds', {
    target: c,
    rows: { start: [10, 100], end: [60, 160], id: ['a', 'b'], category: ['exon', 'intron'] },
  });
  const late = b.data.ranges('late', { target: c, source: file });
  b.views.view('v', (v) => {
    const s = v.section('s', { of: c });
    s.track('kinds', { label: 'Kinds' }).layer('kinds', { type: 'ranges', data: kinds });
    const layer = (name: string, color: never) =>
      s.track(name.toLowerCase(), { label: name }).layer('late', { type: 'ranges', data: late, color });
    layer('Painted', theme.field('category', { list: false }) as never);
    layer('Score', theme.field('score') as never);
    const values = [0, 1, 2, 3].map((k) => `kind ${k}`);
    layer('Listed', theme.field('category', { palette: theme.categorical({ values, colors: 'categories' }) }) as never);
  });
  return b.build();
}

function plain() {
  const b = createSeqSpec();
  const c = b.data.sequence('chr', { alphabet: 'dna', letters: 'ACGT' });
  const first = b.data.ranges('first', { target: c, rows: { start: [0], end: [2], id: ['a'], category: ['exon'] } });
  b.views.view('v', (v) => {
    v.section('s', { of: c }).track('first', { label: 'First' }).layer('l', { type: 'ranges', data: first });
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

function make(...runtimes: FormatRuntime[]) {
  const f = installFrames();
  frames = f;
  const base = DefaultSeqViewerSpec();
  const v = createSeqViewer({
    ...base,
    ui: undefined,
    registry: [...(base.registry ?? []), ...runtimes.map((runtime) => ({ kind: 'format-runtime', runtime }) as const)],
    config: [[viewerItem('viewport.maxPxPerPosition'), 1000]],
  });
  viewer = v;
  /** The view rests: what is asked is asked, what is let is drawn. */
  const rest = async () => {
    for (let i = 0; i < 6; i++) {
      await new Promise((done) => setTimeout(done, 0));
      f.timers.fire();
      f.flush();
    }
  };
  const titles = () => v.legends.legends.value.map((l) => l.title);
  return { v, f, rest, titles };
}

describe('legends while a source still answers', () => {
  it('are there at the first still frame; after the view settled, a frame that is not derives none', async () => {
    const { runtime, answer } = slow();
    const { v, f, rest, titles } = make(runtime);
    await v.load(spec());
    v.resize(600);
    // the view still moves (a mount's sizes) when it asks for its tiles
    v.view.setRange('/views/v/s', 0, 300);
    f.flush();
    f.flush();
    // the view rests, its other source not answered yet
    await rest();
    expect(v.store.store.settled.value).toBe(false);
    expect(titles()).toEqual(['Kinds']);
    answer();
    expect(await v.settle()).toBe(true);
    expect(titles()).toEqual(['Kinds']);
    const n = v.legends.derived;
    v.view.setRange('/views/v/s', 20, 200);
    f.flush();
    expect(v.legends.derived).toBe(n);
  });

  it('a later document’s are there too, before its slow source answers', async () => {
    const { runtime, answer } = slow();
    const { v, f, rest, titles } = make(runtime);
    await v.load(plain());
    v.resize(600);
    expect(await v.settle()).toBe(true);
    expect(titles()).toEqual(['First']);
    await v.load(spec());
    v.view.setRange('/views/v/s', 0, 300);
    f.flush();
    f.flush();
    await rest();
    expect(v.store.store.settled.value).toBe(false);
    expect(titles()).toEqual(['Kinds']);
    answer();
  });

  it('one of the values in view waits for its layer’s, then says them all; a pan’s keep what they said', async () => {
    const { runtime, asked } = tiled(4);
    const { v, rest, titles } = make(runtime);
    const said: string[] = [];
    const ends = () =>
      v.legends.legends.value
        .filter((l) => l.title === 'Painted' || l.title === 'Score')
        .map((l) => (l.entries.kind === 'swatches' ? l.entries.items.map((x) => x.label).join() : l.domain?.join()));
    v.legends.legends.listen(() => said.push([titles().join(), ...ends()].join(' | ')));
    await v.load(tiledSpec());
    v.resize(600);
    v.view.setRange('/views/v/s', 0, 4 * Tile);
    await rest();
    expect(titles()).toEqual(['Kinds', 'Listed']);
    for (const tile of [2, 0, 3, 1]) {
      asked.get(tile)!();
      await rest();
    }
    // the margin's tiles are no part of the view
    for (const done of asked.values()) done();
    await rest();
    expect(await v.settle()).toBe(true);
    const full = 'Kinds,Painted,Score,Listed | kind 0,kind 1,kind 2,kind 3 | 10,40';
    expect(said.at(-1)).toBe(full);
    expect(said.slice(0, 2)).toEqual(['Kinds,Listed', said[1]]);
    expect(said[1]).toMatch(/^Kinds,Painted,Score,Listed \| kind 0,kind 1,kind 2,kind 3 \| /);
    expect(said.length).toBeLessThanOrEqual(3);
  });
});
