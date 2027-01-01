/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Interval } from '@molstar/core/data/int';
import { Mat4, Tensor } from '@molstar/core/math/linear-algebra';
import { Color } from '@molstar/core/util/color';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CustomProperties } from '@molstar/model/model/custom-property';
import type { Location } from '@molstar/model/model/location';
import { isPositionLocation } from '@molstar/model/model/position-location';
import { Grid, Volume } from '@molstar/model/model/volume';
import type { LodLevelsValue } from '../../../geo/geometry/lod-levels.js';
import type { MeshValues } from '../../../gl/renderable/mesh.js';
import { ColorTheme } from '../../../theme/color.js';
import { SizeTheme } from '../../../theme/size.js';
import { type IsosurfaceParams, getIsosurfaceParams, IsosurfaceRepresentation } from '../isosurface.js';
import { getVolumeLevelCell, getVolumeLevels } from '../levels.js';

const Dim = [34, 41, 30] as const;
const getBallValue = (i: number, j: number, k: number) => 11 - Math.hypot(i - 16, j - 21, k - 14);

/** A ball of radius 11 in a grid of an order of its own (`axes`), 1 Å a cell, or what `getValue` and `dim` make */
function createBall({
  axes = [2, 1, 0],
  periodic = false,
  instances = 1,
  dim = Dim as readonly number[],
  getValue = getBallValue,
} = {}): Volume {
  const space = Tensor.Space([...dim], axes, Float32Array);
  const data = space.create();
  for (let k = 0; k < dim[2]; k++) {
    for (let j = 0; j < dim[1]; j++) {
      for (let i = 0; i < dim[0]; i++) space.set(data, i, j, k, getValue(i, j, k));
    }
  }
  return {
    grid: {
      transform: { kind: 'matrix', matrix: Mat4.identity() },
      cells: Tensor.create(space, data),
      stats: { min: -30, max: 11, mean: 0, sigma: 1 },
      periodicity: periodic ? 'xyz' : 'none',
    } satisfies Grid,
    instances: Array.from({ length: instances }, () => ({ transform: Mat4.identity() })),
    sourceData: { kind: 'test', name: 'test', data: {} } as any,
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
    _localPropertyData: Object.create(null),
  };
}

async function create(volume: Volume, props: Partial<PD.Values<IsosurfaceParams>> = {}) {
  const repr = IsosurfaceRepresentation({} as any, getIsosurfaceParams);
  repr.setTheme({ color: ColorTheme.Empty, size: SizeTheme.Empty });
  const all = {
    ...PD.getDefaultValues(getIsosurfaceParams({} as any, volume)),
    isoValue: Volume.IsoValue.absolute(0.3),
    tryUseGpu: false,
    instanceGranularity: false,
    ...props,
  };
  await repr.createOrUpdate(all, volume).run();
  return repr;
}

const getValues = (repr: IsosurfaceRepresentation) => repr.renderObjects.map((ro) => ro.values as MeshValues);
const getLevels = (v: MeshValues) => v.lodLevels.ref.value as LodLevelsValue;
type IsosurfaceRepresentation = Awaited<ReturnType<typeof create>>;

describe('the levels of an isosurface alone', () => {
  it('are off by default, its surface one of no range', async () => {
    const repr = await create(createBall());
    expect(repr.props.lodTolerance).toBe(0);
    const values = getValues(repr);
    expect(values).toHaveLength(1);
    expect(getLevels(values[0])).toHaveLength(0);
    repr.destroy();
  });

  it('are an object a level, each from where half its cell is the tolerance to the next, of the same bounds', async () => {
    const volume = createBall();
    const repr = await create(volume, { lodTolerance: 2 });
    const values = getValues(repr);
    const { cells } = getVolumeLevels(volume, 'auto');
    expect(values).toHaveLength(cells.length);
    expect(cells.length).toBeGreaterThan(2);
    values.forEach((v, j) => {
      const levels = getLevels(v);
      expect(levels.pixelSize).toBe(2);
      expect(levels.ranges).toBe(true);
      expect(levels[0][0]).toBeCloseTo(j === 0 ? 0 : cells[j] / 4, 6);
      expect(levels[0][1]).toBe(j + 1 < cells.length ? cells[j + 1] / 4 : Infinity);
      // a coarser one tells it is none an export takes
      expect(levels).toHaveLength(j === 0 ? 1 : 2);
      if (j > 0) expect(levels[1][2]).toBe(0);
      expect(v.drawCount.ref.value).toBeGreaterThan(0);
      if (j > 0) expect(v.drawCount.ref.value).toBeLessThan(values[j - 1].drawCount.ref.value / 2.5);
      expect(v.invariantBoundingSphere.ref.value).toEqual(values[0].invariantBoundingSphere.ref.value);
    });
    repr.destroy();
  });

  it('are turned on and off with the finest surface as it is', async () => {
    const volume = createBall();
    const repr = await create(volume);
    const [finest] = repr.renderObjects;
    const version = (finest.values as MeshValues).aPosition.ref.version;
    await repr.createOrUpdate({ lodTolerance: 1 }).run();
    expect(repr.renderObjects.length).toBeGreaterThan(1);
    expect(repr.renderObjects[0]).toBe(finest);
    expect(getLevels(finest.values as MeshValues)[0][1]).toBeLessThan(Infinity);
    await repr.createOrUpdate({ lodTolerance: 0 }).run();
    expect(repr.renderObjects).toEqual([finest]);
    expect(getLevels(finest.values as MeshValues)).toHaveLength(0);
    expect((finest.values as MeshValues).aPosition.ref.version).toBe(version);
    repr.destroy();
  });

  it('keep their ranges and share their bounds while an iso value makes them again, one after another', async () => {
    const volume = createBall({ instances: 3 });
    const repr = await create(volume, { lodTolerance: 1 });
    const values = getValues(repr);
    const before = values.map((v) => v.drawCount.ref.value);
    let isEveryRange = true;
    let isOneSphere = true;
    const task = repr.createOrUpdate({ isoValue: Volume.IsoValue.absolute(4) });
    let done = false;
    let looks = 0;
    // wherever a frame may fall: the task lets others run as often as it can
    const look = async () => {
      while (!done) {
        isEveryRange &&= values.every((v) => getLevels(v).length > 0);
        const radii = values.map((v) => v.invariantBoundingSphere.ref.value.radius);
        const ofCells = values.map((v) => v.instanceGrid.ref.value.cellSpheres[3]);
        isOneSphere &&= new Set(radii).size === 1 && new Set(ofCells).size === 1;
        looks += 1;
        await new Promise((resolve) => setImmediate(resolve));
      }
    };
    await Promise.all([task.run(() => {}, 0).then(() => (done = true)), look()]);
    expect(looks).toBeGreaterThan(values.length);
    expect(isEveryRange).toBe(true);
    expect(isOneSphere).toBe(true);
    values.forEach((v, j) => expect(v.drawCount.ref.value).toBeLessThan(before[j]));
    repr.destroy();
  });

  it('are none left of a representation destroyed while they are made', async () => {
    const volume = createBall();
    const repr = IsosurfaceRepresentation({} as any, getIsosurfaceParams);
    repr.setTheme({ color: ColorTheme.Empty, size: SizeTheme.Empty });
    const props = { ...PD.getDefaultValues(getIsosurfaceParams({} as any, volume)), tryUseGpu: false, lodTolerance: 1 };
    let isDestroyed = false;
    let made = 0;
    const task = repr.createOrUpdate({ ...props, isoValue: Volume.IsoValue.absolute(0.3) }, volume).run(() => {
      made += 1;
      // (the second level is under way)
      if (made < 2 || isDestroyed) return;
      isDestroyed = true;
      repr.destroy();
    }, 0);
    await task;
    expect(isDestroyed).toBe(true);
    expect(repr.renderObjects.filter((o) => !o.state.disposed)).toEqual([]);
  });

  it('are culled and switched by the bounds of the surface made last', async () => {
    const volume = createBall({ instances: 3 });
    const getGridRadii = (repr: IsosurfaceRepresentation) =>
      getValues(repr).map((v) => {
        const { cellSpheres, cellCount } = v.instanceGrid.ref.value;
        return Array.from({ length: cellCount }, (_, i) => cellSpheres[i * 4 + 3]);
      });
    for (const lodTolerance of [0, 1]) {
      const repr = await create(volume, { lodTolerance, isoValue: Volume.IsoValue.absolute(8) });
      const small = getGridRadii(repr);
      await repr.createOrUpdate({ isoValue: Volume.IsoValue.absolute(0.3) }).run();
      const made = await create(volume, { lodTolerance });
      const radii = getGridRadii(repr);
      expect(radii[0][0]).toBeGreaterThan(small[0][0] + 5);
      expect(radii).toEqual(getGridRadii(made));
      made.destroy();
      repr.destroy();
    }
  });

  it('are none empty where a point is enclosed, and all where nothing is', async () => {
    const count = async (volume: Volume, isoValue: number) => {
      const repr = await create(volume, { lodTolerance: 1, isoValue: Volume.IsoValue.absolute(isoValue) });
      const counts = getValues(repr).map((v) => v.drawCount.ref.value);
      repr.destroy();
      return counts;
    };
    // a point between most of the lines its area is counted along
    const isPoint = (i: number, j: number, k: number) => +(i === 40 && j === 51 && k === 33);
    const point = await count(createBall({ dim: [90, 90, 90], getValue: isPoint }), 0.5);
    expect(point.length).toBeGreaterThan(3);
    for (const n of point) expect(n).toBeGreaterThan(0);
    for (const value of [1, 0.1, -0.7]) {
      const none = await count(createBall({ getValue: () => value }), value);
      expect(none.length).toBeGreaterThan(2);
      for (const n of none) expect(n, `${value}`).toBe(0);
    }
  });

  it('are picked and marked by instance where the finest is', async () => {
    // more cells of all copies than are marked one by one at the finest level alone
    const volume = createBall({ instances: 1200 });
    const repr = await create(volume, { lodTolerance: 1, instanceGranularity: 'auto' });
    const byInstance = getValues(repr).map((v) => v.uInstanceGranularity.ref.value);
    expect(byInstance.length).toBeGreaterThan(2);
    expect(new Set(byInstance)).toEqual(new Set([true]));
    await repr.createOrUpdate({}, createBall({ instances: 2 })).run();
    expect(new Set(getValues(repr).map((v) => v.uInstanceGranularity.ref.value))).toEqual(new Set([false]));
    repr.destroy();
  });

  // (the scale: how steep the values are is none of the surface's business)
  it.each([1, 0.02, 100])(
    'are colored by the position of the surface they stand for, of values by %s',
    async (scale) => {
      // waves too short for the coarser levels, whose surfaces are beside the volume's
      const volume = createBall({
        getValue: (i, j, k) => scale * (getBallValue(i, j, k) + 2 * Math.sin(i * 1.3) * Math.cos(j * 1.1)),
      });
      const isoValue = Volume.IsoValue.absolute(0.3 * scale);
      const getValue = Grid.makeGetTrilinearlyInterpolated(volume.grid, 'none');
      let off: number[] = [];
      const color = (location: Location) => {
        if (isPositionLocation(location)) off.push(Math.abs(getValue(location.position) / scale - 0.3));
        return Color(0);
      };
      const theme: ColorTheme<any> = { ...ColorTheme.Empty, factory: () => theme, granularity: 'vertex', color };
      const repr = await create(volume, { lodTolerance: 1, isoValue });
      repr.setTheme({ color: theme, size: SizeTheme.Empty });
      await repr.createOrUpdate({}, volume).run();
      const [finest, ...coarser] = getValues(repr).map((v) => v.uVertexCount.ref.value);
      const count = coarser.reduce((a, b) => a + b, finest);
      expect(coarser.length).toBeGreaterThan(1);
      expect(off).toHaveLength(count);
      // by the value at most a little off it, for nearly all of each level; else the nearest to it there is
      const isOff = off.map((v) => (v > 0.05 ? 1 : 0) as number);
      let start = 0;
      for (const n of [finest, ...coarser]) {
        expect(isOff.slice(start, start + n).reduce((a, b) => a + b, 0) / n).toBeLessThan(0.02);
        start += n;
      }
      // made colored too, not colored later alone
      off = [];
      const made = IsosurfaceRepresentation({} as any, getIsosurfaceParams);
      made.setTheme({ color: theme, size: SizeTheme.Empty });
      await made.createOrUpdate(repr.props, volume).run();
      expect(off.filter((v) => v > 0.05).length / count).toBeLessThan(0.02);
      made.destroy();
      repr.destroy();
    },
  );

  for (const [name, axes, periodic] of [
    ['x fastest', [2, 1, 0], false],
    ['z fastest', [0, 1, 2], false],
    ['around the cell of a crystal', [1, 2, 0], true],
  ] as const) {
    it(`pick, mark and color by the volume's cells: ${name}`, async () => {
      const volume = createBall({ axes: [...axes], periodic, instances: 2 });
      const repr = await create(volume, { lodTolerance: 1 });
      const { space, data } = volume.grid.cells;
      const levels = getVolumeLevels(volume, 'auto');
      expect(levels.periodic).toBe(periodic);
      repr.renderObjects.forEach((ro, j) => {
        const { aGroup, aPosition, uGroupCount, tMarker, uVertexCount } = ro.values as MeshValues;
        const { dim, step } = levels.grids[j];
        expect(uGroupCount.ref.value).toBe(dim[0] * dim[1] * dim[2]);
        for (let i = 0; i < uVertexCount.ref.value; i += Math.ceil(uVertexCount.ref.value / 20)) {
          const groupId = aGroup.ref.value[i];
          const loci = repr.getLoci({ objectId: ro.id, instanceId: 1, groupId }) as Volume.Cell.Loci;
          expect(Volume.Cell.isLoci(loci)).toBe(true);
          const cell = Interval.start(loci.elements[0].indices as Interval);
          expect(cell).toBe(j === 0 ? groupId : getVolumeLevelCell(volume, levels, j, groupId));
          // beside the vertex, and of the surface
          const coords = space.getCoords(cell, [0, 0, 0]);
          for (let k = 0; k < 3; ++k) {
            const d = Math.abs(aPosition.ref.value[i * 3 + k] - coords[k]);
            expect(Math.min(d, periodic ? Dim[k] - d : d)).toBeLessThanOrEqual(1.5 * step[k] + 0.5);
          }
          expect(Math.abs(data[cell])).toBeLessThan(4 * step[0]);
          // marked there and nowhere else
          expect(repr.mark(loci, MarkerAction.Highlight)).toBe(true);
          const marker = tMarker.ref.value.array;
          const count = uGroupCount.ref.value;
          expect(marker[count + groupId]).toBeGreaterThan(0);
          expect(marker.subarray(0, 2 * count).filter((m) => m > 0)).toHaveLength(1);
          repr.mark(loci, MarkerAction.RemoveHighlight);
        }
      });
      // all of a copy, and a cell toggled once whatever the cells of the volume in one of a level
      const at = (i: number) => Interval.ofSingleton(i as Volume.InstanceIndex);
      repr.mark(Volume.Loci(volume, at(1)), MarkerAction.Select);
      const middle = Volume.Cell.Loci(volume, [
        { indices: Interval.ofBounds(0, 64) as unknown as Interval<Volume.CellIndex>, instances: at(0) },
      ]);
      repr.mark(middle, MarkerAction.Toggle);
      for (const { tMarker, uGroupCount } of getValues(repr)) {
        const marker = tMarker.ref.value.array;
        const count = uGroupCount.ref.value;
        expect(marker[0]).toBeGreaterThan(0);
        expect(marker.subarray(count, 2 * count).every((m) => m > 0)).toBe(true);
      }
      repr.destroy();
    });
  }
});
