/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Interval } from '@molstar/core/data/int/interval';
import { PCG } from '@molstar/core/data/util/hash-functions';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { ValueCell } from '@molstar/core/util/value-cell';
import { EveryLoci, type Loci } from '@molstar/model/model/loci';
import { createMarkers, getMarkedCount, getMarkersAverage } from '@molstar/graphics/geo/geometry/marker-data';
import type { GraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import { Visual } from '../visual.js';

const GroupCount = 8;
const InstanceCount = 125;
const Count = GroupCount * InstanceCount;

type Values = {
  tMarker: ValueCell<{ array: Uint8Array }>;
  markerAverage: ValueCell<number>;
  markerStatus: ValueCell<number>;
  markedCount?: ValueCell<number>;
};

/** The values `Visual.mark` reads, with the marked entries' count where `counted` */
function renderObject(counted: boolean) {
  const values = {
    ...createMarkers(Count, 'groupInstance'),
    uGroupCount: ValueCell.create(GroupCount),
    instanceCount: ValueCell.create(InstanceCount),
    uInstanceGranularity: ValueCell.create(false),
    ...(counted ? { markedCount: ValueCell.create(0) } : {}),
  };
  return { values } as unknown as GraphicsRenderObject;
}

/** A loci of the entries `[start, end)` */
const range = (start: number, end: number) => ({ kind: 'test-range', start, end }) as unknown as Loci;
const lociApply: Visual.LociApply = (loci, apply) => {
  if (loci === EveryLoci) return apply(Interval.ofLength(Count));
  const { start, end } = loci as unknown as { start: number; end: number };
  return apply(Interval.ofBounds(start, end));
};
const valuesOf = (ro: GraphicsRenderObject) => ro.values as unknown as Values;

const Actions = [
  MarkerAction.Highlight,
  MarkerAction.RemoveHighlight,
  MarkerAction.Select,
  MarkerAction.Deselect,
  MarkerAction.Toggle,
  MarkerAction.Clear,
  MarkerAction.MarkPrimary,
  MarkerAction.UnmarkPrimary,
  MarkerAction.MarkSecondary,
  MarkerAction.UnmarkSecondary,
];

describe('a mark by the marked count', () => {
  it('keeps the count by range and takes the exact average from it, the status as without it', () => {
    const counted = renderObject(true);
    const oracle = renderObject(false);
    const previous: Visual.PreviousMark = { loci: EveryLoci, action: MarkerAction.None, status: 0 };
    const oraclePrevious: Visual.PreviousMark = { loci: EveryLoci, action: MarkerAction.None, status: 0 };
    const rng = new PCG(7);
    let last: { loci: Loci; action: MarkerAction } | undefined;
    for (let step = 0; step < 400; ++step) {
      let loci: Loci;
      let action = Actions[rng.int() % Actions.length];
      const kind = rng.float();
      if (last && kind < 0.15) {
        // the reverse of the last mark on the same loci (a hover's clear)
        loci = last.loci;
        if (last.action === MarkerAction.Highlight) action = MarkerAction.RemoveHighlight;
        else if (last.action === MarkerAction.Select) action = MarkerAction.Deselect;
      } else if (kind < 0.22) loci = EveryLoci;
      else if (kind < 0.27) loci = range(0, Count);
      else {
        const start = rng.int() % Count;
        loci = range(start, Math.min(Count, start + 1 + (rng.int() % 40)));
      }
      last = { loci, action };

      const changed = Visual.mark(counted, loci, action, lociApply, previous);
      const oracleChanged = Visual.mark(oracle, loci, action, lociApply, oraclePrevious);
      const c = valuesOf(counted);
      const o = valuesOf(oracle);
      expect(changed).toBe(oracleChanged);
      expect(c.tMarker.ref.value.array).toEqual(o.tMarker.ref.value.array);
      const array = c.tMarker.ref.value.array;
      expect(c.markedCount!.ref.value).toBe(getMarkedCount(array, 0, Count));
      expect(c.markerAverage.ref.value).toBe(getMarkersAverage(array, Count));
      expect(c.markerStatus.ref.value).toBe(o.markerStatus.ref.value);
    }
  });
});
