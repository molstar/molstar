/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ValueCell } from '@molstar/core/util/value-cell';
import { VisualBands } from '../../repr/visual-bands.js';
import {
  getOccluderRange,
  getSceneOccluder,
  type OccluderObject,
  setOccluderContent,
  setOccluderGrid,
} from '../occluder-grid.js';

const lodsOf = (byInstance: boolean, lods: ArrayLike<number>[]) => lods.map((lod) => ({ lod, byInstance }));
const by = (byInstance: boolean, ...lods: ArrayLike<number>[]) => getOccluderRange(lodsOf(byInstance, lods));
const Every = [0, Infinity];

describe('getOccluderRange', () => {
  it('is every distance without a range, or where layers hand over from the camera on', () => {
    expect(by(false, [0, 0, 0])).toEqual(Every);
    for (const byInstance of [false, true]) {
      expect(by(byInstance, ...VisualBands.handOver([100, 1000], 50))).toEqual(Every);
      expect(by(byInstance, ...VisualBands.handOver([33.3, 77.7], 0.1).reverse())).toEqual(Every);
    }
    // a layer of every distance over one with a range (an overlay)
    expect(by(true, [500, 0, 50], [0, 0, 0])).toEqual(Every);
    // one laid over a hand-over it does not join
    expect(by(false, [-1000, 1000, 50], [900, 1200, 200], [950, 0, 50])).toEqual(Every);
  });

  it('is where a layer is drawn whole, the longest of ranges apart', () => {
    expect(by(false, [850, 1150, 0])).toEqual([850, 1150]);
    expect(by(false, [850, 1150, 50])).toEqual([900, 1100]);
    expect(by(false, [850, 0, 50])).toEqual([900, Infinity]);
    // a hand-over without its nearest layer, without its middle one
    const [near, middle, far] = VisualBands.handOver([100, 1000], 50);
    expect(by(false, middle, far)).toEqual([125, Infinity]);
    expect(by(false, near, far)).toEqual([1025, Infinity]);
    // fading in as another fades out, but later: a gap
    expect(by(false, [-50, 100, 50], [80, 200, 50])).toEqual([0, 50]);
  });

  it('is none where nothing is drawn whole, or by instances with a distance left out', () => {
    expect(by(false)).toBeUndefined();
    expect(by(false, [100, 150, 50])).toBeUndefined();
    // a copy is drawn by its center: one left out reaches into the range
    expect(by(true, [850, 1150, 0])).toBeUndefined();
    expect(by(true, [850, 0, 0])).toBeUndefined();
    expect(by(true, [-1, 0, 0])).toBeUndefined();
    expect(by(true, ...VisualBands.handOver([100], 50, 1000))).toBeUndefined();
  });

  it('does not join a range by fragment with one by instance', () => {
    const [near, far] = VisualBands.handOver([100], 50);
    expect(getOccluderRange([...lodsOf(false, [near]), ...lodsOf(true, [far])])).toEqual([0, 75]);
    expect(getOccluderRange([...lodsOf(true, [near]), ...lodsOf(false, [far])])).toEqual([125, Infinity]);
  });
});

describe('getSceneOccluder', () => {
  const gridOf = () =>
    ({ min: [0, 0, 0], max: [1, 1, 1], dimensions: [1, 1, 1], density: new Float32Array(1) }) as never;
  const object = (lod: ArrayLike<number>, content?: object, grid?: never, clipAt?: number) => {
    const state = {};
    setOccluderGrid(state, grid);
    setOccluderContent(state, content);
    const values = {
      dClipObjects: ValueCell.create(clipAt !== undefined),
      dClipVariant: ValueCell.create('pixel'),
      dClipping: ValueCell.create(false),
      uClipObjectCount: ValueCell.create(clipAt === undefined ? 0 : 1),
      uClipObjectFrame: ValueCell.create(new Array(16).fill(clipAt ?? 0)),
      uClipObjectShape: ValueCell.create(new Array(4).fill(0)),
      uLodRange: ValueCell.create(lod),
      dLodFadeInstance: ValueCell.create(false),
    };
    return { state, values } as unknown as OccluderObject;
  };
  const [near, far] = VisualBands.handOver([100], 50);

  it('takes the layers of a list as one, those without a grid too', () => {
    const list = {};
    const grid = gridOf();
    const [a, b] = [object(near, list, grid), object(far, list)];
    expect(getSceneOccluder([a, b])).toEqual({ grid, clip: a.values, range: Every });
    expect(getSceneOccluder([b, a])?.range).toEqual(Every);
    expect(getSceneOccluder([a])?.range).toEqual([0, 75]);
    expect(getSceneOccluder([b])).toBeUndefined();
    expect(getSceneOccluder([])).toBeUndefined();
  });

  it('keeps other lists and other cuts apart, the one drawn over the most distances taken', () => {
    const [one, two] = [{}, {}];
    const [gridOne, gridTwo] = [gridOf(), gridOf()];
    // a near layer of one list, a far one of another
    const apart = getSceneOccluder([object(near, one, gridOne), object(far, two, gridTwo)]);
    expect(apart?.grid).toBe(gridTwo);
    expect(apart?.range).toEqual([125, Infinity]);
    expect(getSceneOccluder([object(near, one, gridOne), object([0, 0, 0], two, gridTwo)])?.grid).toBe(gridTwo);
    // of one list, one of them cut
    expect(getSceneOccluder([object(near, one, gridOne), object(far, one, gridOne, 1)])?.range).toEqual([
      125,
      Infinity,
    ]);
    expect(getSceneOccluder([object(near, one, gridOne, 1), object(far, one, gridOne, 1)])?.range).toEqual(Every);
  });

  it("reads ranges by size on screen in the view's scale, none where it is not known", () => {
    const list = {};
    const screen = (lod: ArrayLike<number>) => [...Array.from(lod), 1];
    const [n, f] = VisualBands.handOverScreen([0.1], 0.4);
    const objects = [object(screen(n), list, gridOf()), object(screen(f), list)];
    expect(getSceneOccluder(objects, false, 0.001)?.range).toEqual(Every);
    const near = getSceneOccluder(objects.slice(0, 1), false, 0.001)!.range;
    expect(near[0]).toBe(0);
    expect(near[1]).toBeCloseTo(80, 6);
    expect(getSceneOccluder(objects.slice(0, 1), false, 0.002)!.range[1]).toBeCloseTo(40, 6);
    expect(getSceneOccluder(objects)).toBeUndefined();
  });

  it('is asked for one drawn at every distance alone', () => {
    const list = {};
    const objects = [object(near, list, gridOf()), object(far, list)];
    expect(getSceneOccluder(objects, true)?.range).toEqual(Every);
    expect(getSceneOccluder(objects.slice(0, 1), true)).toBeUndefined();
  });
});
