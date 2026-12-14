/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { DataLoci, EveryLoci, type Loci } from '@molstar/model/model/loci';
import { createMarkHistory } from '../mark-history.js';

const loci = (...elements: number[]): Loci => DataLoci('test', 0, elements, undefined, () => '');

/** the marks a history leaves on five elements: 1 highlighted, 2 selected */
function replay(history: ReturnType<typeof createMarkHistory>) {
  const state = [0, 0, 0, 0, 0];
  history.replay((l, action) => {
    const elements = l.kind === 'every-loci' ? [0, 1, 2, 3, 4] : ((l as { elements: number[] }).elements ?? []);
    for (const e of elements) {
      if (action === MarkerAction.Highlight) state[e] |= 1;
      else if (action === MarkerAction.RemoveHighlight) state[e] &= ~1;
      else if (action === MarkerAction.Select) state[e] |= 2;
      else if (action === MarkerAction.Deselect) state[e] &= ~2;
      else if (action === MarkerAction.Toggle) state[e] ^= 2;
      else if (action === MarkerAction.Clear) state[e] = 0;
    }
  });
  return state;
}

describe('a history of marks, for what is made later', () => {
  it('does not grow by hovers', () => {
    const history = createMarkHistory();
    history.record(loci(0, 1), MarkerAction.Select);
    for (let i = 0; i < 100; ++i) {
      const hovered = loci(i % 5);
      history.record(hovered, MarkerAction.Highlight);
      history.record(hovered, MarkerAction.RemoveHighlight);
    }
    expect(history.size).toBe(1);
    expect(replay(history)).toEqual([2, 2, 0, 0, 0]);
    // by loci equal, not the same
    history.record(loci(3), MarkerAction.Highlight);
    history.record(loci(3), MarkerAction.RemoveHighlight);
    expect(history.size).toBe(1);
  });

  it('keeps what a mark taken back leaves of others', () => {
    const history = createMarkHistory();
    history.record(loci(0, 1), MarkerAction.Highlight);
    history.record(loci(1, 2), MarkerAction.Highlight);
    history.record(loci(0, 1), MarkerAction.RemoveHighlight);
    expect(replay(history)).toEqual([0, 0, 1, 0, 0]);
    history.record(loci(1, 2), MarkerAction.Select);
    history.record(loci(2), MarkerAction.Toggle);
    history.record(loci(3), MarkerAction.Toggle);
    expect(replay(history)).toEqual([0, 2, 1, 2, 0]);
  });

  it('drops a kind by a mark of everything, and both by all cleared', () => {
    const history = createMarkHistory();
    history.record(loci(0), MarkerAction.Highlight);
    history.record(loci(1), MarkerAction.Select);
    history.record(loci(4), MarkerAction.Clear);
    history.record(EveryLoci, MarkerAction.RemoveHighlight);
    expect(replay(history)).toEqual([0, 2, 0, 0, 0]);
    history.record(EveryLoci, MarkerAction.Select);
    expect(replay(history)).toEqual([2, 2, 2, 2, 2]);
    history.record(loci(0), MarkerAction.Highlight);
    history.record(EveryLoci, MarkerAction.Clear);
    expect(history.size).toBe(0);
    // nothing marked: nothing to take back
    history.record(loci(0), MarkerAction.Deselect);
    history.record(loci(0), MarkerAction.Clear);
    expect(history.size).toBe(0);
  });
});
