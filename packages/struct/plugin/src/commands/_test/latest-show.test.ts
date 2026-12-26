/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { describe, expect, it } from 'vitest';
import { LatestShow } from '../latest-show.js';

/** A lazy show over a state, each value's chunk held until `arrive(value)`. */
function lazyShow() {
  const shown = new State<string | undefined>(undefined);
  const shows = new LatestShow<string | undefined>(shown);
  const held = new Map<string, { open: () => void; gate: Promise<void> }>();
  const log: (string | undefined)[] = [];
  const show = (value: string | undefined) =>
    shows.show(value, async (last) => {
      if (value) {
        let open!: () => void;
        const gate = new Promise<void>((r) => (open = r));
        held.set(value, { open, gate });
        await gate;
      }
      if (!last()) return;
      log.push(value);
      shown.set(value);
    });
  const arrive = (value: string) => held.get(value)!.open();
  return { shown, shows, show, arrive, log };
}
const tick = () => new Promise<void>((r) => setTimeout(r, 0));

describe('the last asked wins (plugin › Loading › Lazy shows)', () => {
  it('a hide while the chunk loads', async () => {
    const l = lazyShow();
    const a = l.show('a');
    expect(l.shows.asked.value).toBe('a');
    await tick();
    expect(await l.show(undefined)).toBe(true);
    expect(l.shows.asked.value).toBeUndefined();
    l.arrive('a');
    expect(await a).toBe(false);
    expect(l.shown.value).toBeUndefined();
    expect(await l.show(undefined)).toBe(false);
  });

  it('another shown while the first loads, whichever chunk arrives first', async () => {
    const l = lazyShow();
    const a = l.show('a');
    const b = l.show('b');
    await tick();
    l.arrive('b');
    expect(await b).toBe(true);
    l.arrive('a');
    expect(await a).toBe(false);
    expect(l.log).toEqual(['b']);
  });

  it('the same asked twice is shown once, and one shown already is not shown again', async () => {
    const l = lazyShow();
    const both = [l.show('a'), l.show('a')];
    await tick();
    l.arrive('a');
    expect(await Promise.all(both)).toEqual([true, false]);
    expect(await l.show('a')).toBe(false);
    expect(l.log).toEqual(['a']);
  });

  it('a show that fails leaves what shows, and the next is asked afresh', async () => {
    const shown = new State<string | undefined>('a');
    const shows = new LatestShow<string | undefined>(shown);
    await expect(
      shows.show('b', () => {
        throw new Error('refused');
      }),
    ).rejects.toThrow('refused');
    expect(shows.asked.value).toBe('a');
    expect(await shows.show('b', () => shown.set('b'))).toBe(true);
  });
});
