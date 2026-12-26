/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a detail view shows of data in memory is in the frame that shows it (_spec/composition.md "Composition", In
// memory): counted in frames, timers and turns between the pointer's move and the letters, over a band of many chains
// too narrow for a letter of its own; a row that must be read says so meanwhile.

import { delayedRuntime, type FormatRuntime, inlineSeq, SeqRuntime, seqToValue } from '@molstar/seq-core/data';
import { createSeqSpec } from '@molstar/seq-core/lang';
import type { LettersLay } from '@molstar/seq-core/render';
import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { DefaultSeqViewerSpec } from '../default-spec.js';
import { describerFor } from '../describe.js';
import { createLenses, type Lens } from '../lens.js';
import { DomHostClock } from '../models/store.js';
import { LoadingMs } from '../viewer-frame.js';
import { createSeqViewer, type SeqViewer } from '../viewer.js';
import { type Frames, installFrames } from './frames.js';

const Chains = 60;
const N = 3000;
const S = '/views/v/s';
const chain = (i: number) => `/data/c${i}`;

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

/** A ribosome's band: its chains one after another on a row, two hundred positions a pixel. */
function ribosome(format?: string) {
  const b = createSeqSpec();
  const letters = 'ACGU'.repeat(N / 4);
  const chains = Array.from({ length: Chains }, (_, i) => {
    if (!format) return b.data.sequence(`c${i}`, { alphabet: 'rna', letters });
    const value = seqToValue(inlineSeq({ name: 'c', length: N }, { letters: { form: 'letters', start: 0, letters } }));
    const source = b.data.source(`f${i}`, { format, value: value as never });
    return b.data.sequence(`c${i}`, { alphabet: 'rna', source, name: 'c' });
  });
  b.views.view('v', (v) => {
    const s = v.section('s', {});
    chains.forEach((of, i) => s.block(`b${i}`, { of, label: `${i}` }));
    s.track('ruler').layer('r', { type: 'ruler' });
    s.track('letters').layer('l', { type: 'letters' });
  });
  return b.build();
}

async function make(runtime?: FormatRuntime, spec = ribosome(runtime?.formats[0])) {
  const base = DefaultSeqViewerSpec();
  const registry = [...base.registry!, ...(runtime ? [{ kind: 'format-runtime' as const, runtime }] : [])];
  const v = createSeqViewer({ ...base, ui: undefined, registry });
  viewer = v;
  await v.load(spec);
  v.resize(900);
  const settled = v.settle();
  await frames.timers.drive(settled);
  frames.flush();
  return v;
}

/** Whether the frame drew every letter its window has room for: its letters bands at letters, none waiting. */
function drawn(v: SeqViewer) {
  let n = 0;
  for (const band of v.frame!.layout.sections[0].lays)
    for (const l of band ?? []) {
      if (l.type.name !== 'letters') continue;
      const lay = l.lay as LettersLay;
      if (lay.step !== 'letters' || lay.pending.length) return false;
      n += lay.n;
    }
  return n >= 25;
}

/** The frames, timers and turns from a move to its letters. */
async function until(lens: Lens) {
  const cost = { frames: 0, timers: 0, turns: 0 };
  for (let i = 0; i < 20; i++) {
    lens.viewer.draw();
    cost.frames++;
    if (drawn(lens.viewer)) return cost;
    await new Promise((r) => setImmediate(r));
    cost.turns++;
    if (frames.timers.live) {
      frames.timers.fire(80);
      cost.timers++;
    }
  }
  return cost;
}

const AtOnce = { frames: 1, timers: 0, turns: 0 };

describe('letters in memory', () => {
  it('are in the lens’s first frame, from chain to chain, on a pin and in a zoomed view', async () => {
    const v = await make();
    const lenses = createLenses(v);
    const lens = lenses.follower.value;
    const costs = [];
    for (const [i, position] of [
      [0, 100],
      [7, 2900],
      [7, 1500],
      [40, 10],
      [41, 1200],
      [0, 100],
    ]) {
      lens.show({ section: S, system: chain(i), position });
      costs.push(await until(lens));
    }
    expect(costs).toEqual(costs.map(() => AtOnce));
    // a sweep drawn at each of its moves, no turn between: every one has its letters
    for (let i = 10; i < 30; i++) {
      lens.show({ section: S, system: chain(i), position: 700 });
      lens.viewer.draw();
      expect(drawn(lens.viewer)).toBe(true);
    }
    // a pin, panned past what it asked for
    const pin = lenses.pin()!;
    const at = pin.viewer.view.resolved.value!.sections[0].address;
    pin.viewer.view.setRange(at, 2600, 2630);
    pin.viewer.draw();
    expect(drawn(pin.viewer)).toBe(true);
    // the band itself, zoomed to letters on a chain never looked at
    v.view.setRange(S, 50 * N + 100, 50 * N + 160);
    v.draw();
    expect(drawn(v)).toBe(true);
  }, 5000);

  it('are read at a position of a view too far out to draw them, each chain its own, a molecule none', async () => {
    const b = createSeqSpec();
    const chains = ['A', 'C', 'G'].map((l, i) =>
      b.data.sequence(`c${i}`, { alphabet: 'rna', letters: l.repeat(4000 + i) }),
    );
    const atp = b.data.molecule('atp', { residues: ['ATP'], class: 'ligand' });
    b.views.view('v', (v) => {
      const s = v.section('s', {});
      [...chains, atp].forEach((of, i) => s.block(`b${i}`, { of, label: `${i}` }));
      s.track('letters').layer('l', { type: 'letters' });
    });
    const v = await make(undefined, b.build());
    const words = describerFor({
      spec: v.spec,
      store: v.store,
      addresses: v.addresses,
      view: v.view,
      layout: () => v.frame?.layout,
    });
    const said = (system: string, position: number) =>
      words
        .describe({ section: S, system, position })
        ?.rows.filter((r) => r.label === 'Letter')
        .map((r) => r.value);
    const all = () => [0, 1, 2].map((i) => said(chain(i), 3500)).concat([said('/data/atp', 0)]);
    expect(all()).toEqual([['A'], ['C'], ['G'], []]);
    // the same with one chain filling the view
    v.view.setRange(S, 4100, 4150);
    v.draw();
    expect(all()).toEqual([['A'], ['C'], ['G'], []]);
  }, 5000);

  it('a merged copy’s place, named without its block, has the letter of the block that stands for it', async () => {
    const b = createSeqSpec();
    const of = ['ACDEF', 'WYVTS'].map((l, i) =>
      b.data.sequence(`p${i}`, { alphabet: 'protein', letters: l.repeat(100) }),
    );
    const units: string[] = [];
    b.data.complex('cx', { name: 'cx' }, (c) => {
      units.push(...['q', 'a', 'b'].map((id, i) => c.unit(id, { of: of[i ? 0 : 1], chain: id })));
    });
    b.views.view('v', (v) => {
      const s = v.section('s', {});
      units.forEach((of, i) => s.block(`b${i}`, { of: of as never, label: `${i}` }));
      s.track('letters').layer('l', { type: 'letters' });
    });
    const v = await make(undefined, b.build());
    expect(v.view.resolved.value!.sections[0].blocks!.map((k) => k.systems.length)).toEqual([1, 2]);
    const words = describerFor({
      spec: v.spec,
      store: v.store,
      addresses: v.addresses,
      view: v.view,
      layout: () => v.frame?.layout,
    });
    const said = units.map(
      (system) => words.describe({ section: S, system, position: 2 })?.rows.find((r) => r.label === 'Letter')?.value,
    );
    expect(said).toEqual(['V', 'D', 'D']);
  }, 5000);

  it('read by region wait for the rest, and their row says so meanwhile', async () => {
    const v = await make(delayedRuntime(SeqRuntime, { delayMs: 40, clock: DomHostClock, formats: ['slow'] }));
    const lens = createLenses(v).follower.value;
    lens.show({ section: S, system: chain(0), position: 100 });
    lens.viewer.draw();
    lens.show({ section: S, system: chain(9), position: 100 });
    /** Whether the frame says it waits. */
    const says = () => {
      const { lists } = lens.viewer.draw()!;
      const { texts } = lists.passes.data;
      return Array.from(texts.str.subarray(0, texts.n), (i) => lists.string(i)).includes('Loading');
    };
    // a short wait says nothing: a word there and gone again flickers
    expect(says()).toBe(false);
    expect(drawn(lens.viewer)).toBe(false);
    expect(says()).toBe(false);
    // past it, by a frame of its own, though nothing else changed; from chain to chain it stays
    frames.flush();
    frames.timers.fire(LoadingMs);
    expect(frames.pending).toBeGreaterThan(0);
    expect(says()).toBe(true);
    lens.show({ section: S, system: chain(20), position: 100 });
    expect(says()).toBe(true);
  }, 5000);
});
