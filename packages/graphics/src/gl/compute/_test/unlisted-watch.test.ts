/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { createUnlistedWatch } from '../sphere-raster-pass.js';

// The sphere raster releases a bound object's buffers by its owner's flag alone (a view may draw what another does not
// list); in debug mode a bound object that no view listed for a while and that is not disposed is reported, once
// (sphere-raster.md, Kernels).

type O = { name: string; state: { disposed: boolean } };
const object = (name: string): O => ({ name, state: { disposed: false } });

describe("the sphere raster's watch over bound objects no view lists", () => {
  it('reports a bound object unlisted for the limit, once', () => {
    const watch = createUnlistedWatch<O>(3);
    const a = object('a');
    const bound = new Set([a]);
    const said: string[][] = [];
    for (let i = 0; i < 6; ++i) said.push(watch.prepare(i === 0 ? [a] : [], bound).map((o) => o.name));
    expect(said).toEqual([[], [], [], ['a'], [], []]);
  });

  it('reports none listed by one view of several, nor a disposed one, nor one let go', () => {
    const watch = createUnlistedWatch<O>(3);
    const shown = object('shown');
    const disposed = object('disposed');
    const gone = object('gone');
    const bound = new Set([shown, disposed, gone]);
    const said: string[] = [];
    for (let i = 0; i < 10; ++i) {
      // two views a frame: the second lists none of them
      for (const list of [[shown], []]) said.push(...watch.prepare(list, bound).map((o) => o.name));
      if (i === 0) {
        disposed.state.disposed = true;
        bound.delete(gone);
      }
    }
    expect(said).toEqual([]);
  });

  it('counts again from an object bound anew after it was let go', () => {
    const watch = createUnlistedWatch<O>(2);
    const a = object('a');
    const bound = new Set([a]);
    expect(watch.prepare([], bound)).toEqual([]);
    expect(watch.prepare([], bound)).toEqual([]);
    expect(watch.prepare([], bound)).toEqual([a]);
    bound.delete(a);
    expect(watch.prepare([], bound)).toEqual([]);
    bound.add(a);
    expect(watch.prepare([], bound)).toEqual([]);
    expect(watch.prepare([], bound)).toEqual([]);
    expect(watch.prepare([], bound)).toEqual([a]);
  });
});
