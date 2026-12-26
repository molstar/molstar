/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A lens over data read by region (_spec/models.md "Lenses", Data): it asks for what its window needs once it rests, a
// sweep asks for none of what it crosses, and its waiting unsettles neither the first viewer nor its picture; a ring's
// block and a color by block in it.

import type { FormatRuntime, RegionAnswer } from '@molstar/seq-core/data';
import { assembly, createSeqSpec, genome } from '@molstar/seq-core/lang';
import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import { createLenses } from '../lens.js';
import { createSeqViewer, type SeqViewer } from '../viewer.js';
import { type Frames, installFrames } from './frames.js';

const N = 4_000_000;
const S = '/views/v/s';
const Chr = '/data/chr';

let frames: Frames;
let viewer: SeqViewer | undefined;
beforeEach(() => {
  frames = installFrames();
});
afterEach(() => {
  viewer?.retire();
  viewer = undefined;
  frames.restore();
});

/** A source of ranges at one level: a whole view of it is refused, a lens's window is a tile or two. */
function byRegion() {
  const asked: number[] = [];
  /** Once `hold`, an answer waits to be let. */
  const answers = { hold: false, waiting: [] as (() => void)[] };
  const runtime: FormatRuntime = {
    name: 'regions',
    formats: ['regions'],
    async open() {
      return {
        coverage: {
          systems: [{ name: 'chr', length: N, alphabet: 'dna' }],
          shapes: [{ system: 'chr', shape: 'ranges' }],
          levels: [1],
        },
        read: async (r): Promise<RegionAnswer> => {
          asked.push(r.start);
          if (answers.hold) await new Promise<void>((done) => answers.waiting.push(done));
          const table = {
            form: 'list',
            start: Int32Array.of(r.start + 5),
            end: Int32Array.of(r.start + 9),
            fields: [],
          };
          return { ok: true, tables: { ranges: table } as never };
        },
        dispose() {},
      };
    },
  };
  return { runtime, asked, answers };
}

describe('a lens over data read by region', () => {
  it('asks once it rests, and unsettles only itself', async () => {
    const { runtime, asked, answers } = byRegion();
    const b = createSeqSpec();
    const file = b.data.source('file', { format: 'regions', uri: 'regions:chr' });
    const c = b.data.sequence('chr', { alphabet: 'dna', letters: 'ACGT'.repeat(N / 4) });
    const items = b.data.ranges('items', { target: c, source: file });
    b.views.view('v', (v) => v.section('s', { of: c }).track('items').layer('l', { type: 'ranges', data: items }));
    const base = DefaultSeqViewerSpec();
    const first = createSeqViewer({
      ...base,
      ui: undefined,
      registry: [...(base.registry ?? []), { kind: 'format-runtime', runtime }],
    });
    viewer = first;
    await first.load(b.build());
    first.resize(800);
    first.view.setRange(S, 0, 500);
    await first.settle();
    frames.flush();
    expect(first.settled.value).toBe(true);
    const before = asked.length;
    answers.hold = true;

    const lens = createLenses(first).follower.value;
    const show = (position: number) => {
      lens.show({ section: S, system: Chr, position });
      lens.viewer.draw();
    };
    // what is first shown is asked for at once
    show(50_000);
    expect(asked.length).toBeGreaterThan(before);
    expect(lens.viewer.settled.value).toBe(false);
    expect(first.settled.value).toBe(true);
    expect(first.draw()!.rebuilt).toBe(false);
    const one = asked.length;
    // within what it asked for: nothing
    show(50_010);
    expect(asked.length).toBe(one);
    // a sweep: nothing until it rests
    for (let p = 60_000; p < 150_000; p += 10_000) show(p);
    expect(asked.length).toBe(one);
    frames.timers.fire(80);
    expect(asked.slice(one).every((s) => s > 137_000 && s < 143_000)).toBe(true);
    expect(asked.length).toBeGreaterThan(one);
    answers.hold = false;
    for (const done of answers.waiting) done();
    expect(await lens.viewer.settle()).toBe(true);
    expect(lens.viewer.settled.value).toBe(true);
    // hidden: it wants nothing
    lens.show(undefined);
    lens.viewer.draw();
    expect(lens.viewer.ambient!.keys.size).toBe(0);
  }, 5000);

  it('over a ring: the chromosome’s own line', async () => {
    const b = createSeqSpec();
    const g = b.data.assembly(
      'g',
      assembly(
        'Two',
        ['chr1', 'chr2'].map((name) => ({ name, length: 100_000 })),
      ),
    );
    b.views.view('v', (v) => {
      genome(v, 's', g, { layout: 'rings' } as never);
    });
    const first = createSeqViewer({ ...DefaultSeqViewerSpec(), ui: undefined });
    viewer = first;
    await first.load(b.build());
    first.resize(600, 600);
    await first.settle();
    const block = first.view.resolved.value!.sections[0].blocks![1];
    const ruler = {
      kind: 'track',
      id: 'x',
      params: {},
      children: [{ kind: 'layer', id: 'r', params: { type: 'ruler' } }],
    };
    const lenses = createLenses(first);
    (lenses as never as { pictures: unknown[] }).pictures.unshift({
      name: 'lab:ruler',
      picture: () => ({ tracks: [ruler] }),
    });
    lenses.follower.value.show({ section: S, system: block.axis.system, position: 40_000 });
    const lens = lenses.follower.value;
    expect(lens.shown.value).toMatchObject({ system: block.axis.system, start: 39_985, end: 40_016 });
    const section = lens.picture.value!.section;
    expect(section.layout).toBe('tracks');
    expect(section.stands).toBe(block);
    expect(lens.viewer.draw()!.layout.sections).toHaveLength(1);
  });
});
