/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The marks of a node's part (plugin › Selection › A selection of any kind, Marks): written through the engine's
// select manager, and kept unwritten while there is none, so the first write once it is there marks them.

import { State } from '@molstar/core/reactive';
import { describe, expect, it, vi } from 'vitest';
import { selectionMarks } from '../reactions.js';

describe('selectionMarks, a node’s part', () => {
  it('without a select manager nothing is marked and nothing counts as written; with one, the next write marks it', async () => {
    const parts = new State(new Map());
    const loci = { kind: 'particle-loci', particles: { count: 3 }, indices: 1 };
    const nodes = new State(new Map([['list', { kind: 'particles', loci, count: 1, words: '1 particle' }]]));
    const engine = {
      managers: { interactivity: undefined as unknown, structure: { selection: { modify: () => {} } } },
      state: { data: { cells: new Map() } },
    };
    const off = selectionMarks(engine as never, { parts, nodes } as never, { add: () => () => {} });
    parts.set(new Map());
    await Promise.resolve();
    const select = vi.fn();
    engine.managers.interactivity = { lociSelects: { select, deselect: vi.fn(), selectOnly: vi.fn() } };
    // another write (the atoms changed): the part not yet marked is marked now
    parts.set(new Map());
    await Promise.resolve();
    expect(select).toHaveBeenCalledWith({ loci }, false);
    off();
  });
});
