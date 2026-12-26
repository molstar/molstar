/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the store takes of a source in memory within the asking (_spec/store.md "Data", Store: In memory): `read`'s own
// answer and never one an override left behind, within a time and the byte bound, whatever the source does meanwhile.

import { describe, expect, it } from 'vitest';
import { dataKey } from '../keys.js';
import { inMemory, readWithNow, type OpenedSource, type RegionAnswer, type RegionRequest } from '../protocol.js';
import { DataStore, type StoreSettings, type Want } from '../store.js';
import { withSummaries } from '../summaries.js';
import { FakeClock, flush } from './synthetic.js';

/** A clock an answer spends: `spend` in the turn it is called in; what each turn answered is counted. */
class SpentClock extends FakeClock {
  private _spent = 0;
  readonly turns: number[] = [0];
  override now() {
    return super.now() + this._spent;
  }
  spend(ms: number) {
    this._spent += ms;
    this.turns[this.turns.length - 1]++;
  }
  override setTimeout(fn: () => void, ms: number) {
    return super.setTimeout(() => {
      this.turns.push(0);
      fn();
    }, ms);
  }
}

const S = '/data/c';
const Bins = 1024;
const Tiles = 255;
const coverage = {
  systems: [{ name: 'c', length: Tiles * Bins }],
  shapes: [{ system: 'c', shape: 'letters' }],
  levels: [1],
} as unknown as OpenedSource['coverage'];
const letters = (r: RegionRequest, letter = 'A'): RegionAnswer => ({
  ok: true,
  tables: { letters: { form: 'letters', start: r.start, letters: letter.repeat(r.end - r.start) } },
});
const held = (answer: (r: RegionRequest) => RegionAnswer = letters): OpenedSource => ({
  coverage,
  ...inMemory(answer),
  dispose() {},
});
const tiles = (from: number, to: number, priority: Want['priority'] = 'view'): Want => ({
  source: S,
  system: 'c',
  start: from * Bins,
  end: to * Bins,
  level: 1,
  priority,
});

function setup(source: (clock: SpentClock) => OpenedSource, settings?: Partial<StoreSettings>) {
  const clock = new SpentClock();
  const store = new DataStore({ clock, settings });
  store.attach(S, source(clock));
  const at = (tile: number) => store.get(dataKey(S, 'c', 1, tile));
  const count = (status: string) => Array.from({ length: Tiles }, (_, i) => at(i)?.status).filter((s) => s === status);
  return { clock, store, at, loaded: () => count('loaded').length };
}

describe('a source in memory', () => {
  it('an override of its `read` is what is read, however it was made', async () => {
    const n = (r: RegionRequest) => Promise.resolve(letters(r, 'N'));
    const inner = held();
    const made: OpenedSource[] = [
      Object.assign(Object.create(inner) as OpenedSource, { read: n }),
      { ...inner, read: n },
      Object.assign(held(), { read: n }),
    ];
    for (const source of made) {
      const { store, at } = setup(() => source);
      store.want([tiles(0, 1)]);
      expect(store.isAtHand(tiles(1, 2))).toBe(false);
      await flush();
      const e = at(0);
      expect(e?.status === 'loaded' && e.tables.letters?.letters.slice(0, 3)).toBe('NNN');
    }
  });

  it('answers within a time: what is in view first, the rest after it, in slices', async () => {
    const { clock, store, at, loaded } = setup((clock) =>
      held((r) => {
        clock.spend(2);
        return letters(r);
      }),
    );
    store.want([tiles(10, 250, 'prefetch'), tiles(5, 7)]);
    expect([at(5)?.status, at(6)?.status]).toEqual(['loaded', 'loaded']);
    expect(loaded()).toBeLessThan(10);
    expect(store.settled.value).toBe(false);
    await clock.advance(1000);
    expect(loaded()).toBe(242);
    expect(store.settled.value).toBe(true);
    // no turn ran past the time, but for the answer it was in
    expect(Math.max(...clock.turns)).toBeLessThanOrEqual(store.settings.nowMs / 2 + 1);
    expect(store.inFlight).toBe(0);
  });

  it('has one time a turn, however often it is asked in it, and the next turn its own', async () => {
    const { store, loaded } = setup((clock) =>
      held((r) => {
        clock.spend(2);
        return letters(r);
      }),
    );
    // (a frame asks for each layout it makes)
    for (let i = 1; i <= 3; i++) store.want([tiles(0, 80 * i)]);
    expect(loaded()).toBe(store.settings.nowMs / 2);
    await flush();
    store.want([tiles(0, 250)]);
    expect(loaded()).toBe(store.settings.nowMs);
  });

  it('counts the work of a read in memory that has no answer at once', () => {
    let reads = 0;
    const { store } = setup(
      (clock) => {
        const read = (r: RegionRequest) => {
          reads++;
          clock.spend(4);
          return Promise.resolve(letters(r));
        };
        return { coverage, read: readWithNow({ read }, () => undefined), dispose() {} };
      },
      { maxInFlight: 6 },
    );
    store.want([tiles(0, 6)]);
    expect(reads).toBe(store.settings.nowMs / 4);
  });

  it('`bring` takes its own first, while others wait for a turn that has no time left', () => {
    const { store, at, loaded } = setup((clock) =>
      held((r) => {
        clock.spend(2);
        return letters(r);
      }),
    );
    store.want([tiles(0, 100)]);
    const before = loaded();
    expect(store.bring([tiles(200, 201)])).toBe(true);
    expect(at(200)?.status).toBe('loaded');
    // one that waits already, too; and nothing else came with them
    expect(store.bring([tiles(90, 91)])).toBe(true);
    expect(at(90)?.status).toBe('loaded');
    expect(loaded()).toBe(before + 2);
  });

  it('never waits behind what is being read from elsewhere', () => {
    const { store, at } = setup(() => held(), { maxInFlight: 1 });
    store.attach('/data/far', { coverage, read: () => new Promise(() => {}), dispose() {} });
    store.want([{ ...tiles(0, 3), source: '/data/far' }, tiles(0, 1)]);
    expect(store.inFlight).toBe(1);
    expect(at(0)?.status).toBe('loaded');
  });

  it('is held to the byte bound while it answers', () => {
    let store: DataStore | undefined;
    let peak = 0;
    const s = setup(
      () =>
        held((r) => {
          peak = Math.max(peak, store?.bytes ?? 0);
          return letters(r);
        }),
      { maxBytes: 20_000 },
    );
    store = s.store;
    store.want([tiles(0, 200, 'prefetch')]);
    expect(peak).toBeGreaterThan(0);
    expect(peak).toBeLessThanOrEqual(20_000);
  });

  it('`bring` says nothing came when nothing could be kept', () => {
    const { store, at } = setup(() => held(), { maxBytes: 3000 });
    expect(store.bring([tiles(9, 10)])).toBe(true);
    expect(at(9)?.status).toBe('loaded');
    store.want([tiles(0, 4)]);
    expect(store.bring([tiles(20, 21)])).toBe(false);
    expect(at(20)).toBeUndefined();
  });

  it('may go, or come back, or the store with it, within its own answer', async () => {
    for (const how of ['detach', 'reattach', 'retire'] as const) {
      let once = false;
      const { store, at } = setup(() =>
        held((r) => {
          if (!once) {
            once = true;
            if (how === 'detach') store.detach(S);
            else if (how === 'reattach')
              store.reattach(
                S,
                held((q) => letters(q, 'B')),
              );
            else store.retire();
          }
          return letters(r);
        }),
      );
      store.want([tiles(0, 3)]);
      await flush();
      expect(store.inFlight, how).toBe(0);
      if (how !== 'reattach') expect([store.bytes, at(0)], how).toEqual([0, undefined]);
      else
        for (const i of [0, 1, 2]) {
          const e = at(i);
          expect(e?.status === 'loaded' && e.tables.letters?.letters[0]).toBe('B');
        }
    }
  });

  // (without the catch the throw leaves `want`, and the slot is out of the queue for good)
  it('an answer that throws does not reach who asked: the tile is tried again; no answer at once is a read', async () => {
    let calls = 0;
    const { clock, store, at } = setup(() =>
      held((r) => {
        if (!calls++) throw new Error('x');
        return letters(r);
      }),
    );
    store.want([tiles(0, 1)]);
    expect(at(0)?.status).toBe('pending');
    await clock.advance(store.settings.retry.baseMs);
    expect(at(0)?.status).toBe('loaded');
    const read = Object.assign((r: RegionRequest) => Promise.resolve(letters(r)), { now: () => undefined });
    const other = setup(() => ({ coverage, read, dispose() {} }));
    other.store.want([tiles(0, 1)]);
    expect(other.at(0)?.status).toBe('pending');
    await flush();
    expect(other.at(0)?.status).toBe('loaded');
  });

  // (a `now` made over an inner read without one would call what is not there, and call the source in memory)
  it('levels made over a source read by region are read too, those over one in memory are at hand', () => {
    const values = { ...coverage, shapes: [{ system: 'c', shape: 'values' }] } as unknown as OpenedSource['coverage'];
    const far: OpenedSource = { coverage: values, read: () => new Promise(() => {}), dispose() {} };
    const over = withSummaries(far);
    expect(over).not.toBe(far);
    expect(over.read.now).toBeUndefined();
    expect(withSummaries({ ...far, ...inMemory(letters) }).read.now).toBeDefined();
  });

  it('`readWithNow` keeps the `this` of a source that is a class', async () => {
    class Held {
      readonly letter = 'Z';
      read(r: RegionRequest) {
        return Promise.resolve(letters(r, this.letter));
      }
    }
    const r: RegionRequest = { system: 'c', start: 0, end: 2, level: 1, shapes: ['letters'] };
    const { signal } = new AbortController();
    expect(await readWithNow(new Held(), () => undefined)(r, signal)).toEqual(letters(r, 'Z'));
  });
});
