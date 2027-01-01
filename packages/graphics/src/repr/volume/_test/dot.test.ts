/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Ludovic Autin <autin@scripps.edu>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { getDataWords } from '../../../geo/geometry/center-group.js';
import { describe, expect, it } from 'vitest';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { Grid, Volume } from '@molstar/model/model/volume';
import { Mat4, Tensor } from '@molstar/core/math/linear-algebra';
import type { Spheres } from '../../../geo/geometry/spheres/spheres.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { LodLevelsValue } from '../../../geo/geometry/lod-levels.js';
import type { SpheresValues } from '../../../gl/renderable/spheres.js';
import { ColorTheme } from '../../../theme/color.js';
import type { SizeTheme } from '../../../theme/size.js';
import { UniformSizeTheme } from '../../../theme/size/uniform.js';
import { createVolumeSphereImpostor, VolumeSphereImpostorVisual, VolumeSphereParams } from '../dot.js';

function createTestVolume(dimensions: [number, number, number], data: number[]): Volume {
  return {
    grid: {
      transform: { kind: 'matrix', matrix: Mat4.identity() },
      cells: Tensor.create(Tensor.Space(dimensions, [2, 1, 0]), Tensor.Data1(data)),
      stats: { min: 0, max: 1, mean: 0.5, sigma: 0.5 },
    } satisfies Grid,
    instances: [{ transform: Mat4.identity() }],
    sourceData: { kind: 'test', name: 'test', data: {} } as any,
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
    _localPropertyData: Object.create(null),
  };
}

/** The group of each sphere, in the order of the geometry */
/** the groups an int32 as its bits */
const groupsOf = (spheres: Spheres) =>
  Array.from({ length: spheres.sphereCount }, (_, i) => getDataWords(spheres.positionGroup.ref.value.array)[i * 4 + 3]);

describe('volume dot representation', () => {
  it('adds sphere impostor dots in Morton order for LOD sampling', () => {
    const volume = createTestVolume([2, 2, 2], [1, 1, 1, 1, 1, 1, 1, 1]);
    const spheres = createVolumeSphereImpostor(
      undefined as any,
      volume,
      0,
      undefined as any,
      {
        isoValue: Volume.IsoValue.absolute(0.5),
        perturbPositions: false,
        lodPixelSize: 3,
      } as any,
    );

    expect(groupsOf(spheres)).toEqual([0, 4, 2, 6, 1, 5, 3, 7]);
  });

  it('measures what its levels cover, where it has levels and is asked to', () => {
    const volume = createTestVolume([2, 2, 2], [1, 1, 1, 1, 1, 1, 1, 1]);
    const hasCover = (lodPixelSize: number, ...isCoverKept: [] | [boolean]) => {
      const props = { isoValue: Volume.IsoValue.absolute(0.5), perturbPositions: false, lodPixelSize } as any;
      const args = [undefined as any, volume, 0, undefined as any, props, undefined] as const;
      const spheres = createVolumeSphereImpostor(...args, ...isCoverKept);
      spheres.shaderData.update({ lodPixelSize, sizeFactor: 1, lodRadius: 1 } as any);
      return !!spheres.shaderData.lodLevels.ref.value.cover;
    };
    expect(hasCover(3)).toBe(true);
    // a particle list's target: its levels' sizes and distances those of every target
    expect(hasCover(3, false)).toBe(false);
    expect(hasCover(0)).toBe(false);
  });

  it('has levels of the size of the dots as it is, by what they cover where all have one', async () => {
    const n = 24;
    const inBall = (i: number) =>
      +(Math.hypot((i % n) - 12, (Math.floor(i / n) % n) - 12, Math.floor(i / n / n) - 12) < 9);
    const volume = createTestVolume(
      [n, n, n],
      Array.from({ length: n ** 3 }, (_, i) => inBall(i)),
    );
    const visual = VolumeSphereImpostorVisual(0);
    const props = {
      ...PD.getDefaultValues(VolumeSphereParams),
      isoValue: Volume.IsoValue.absolute(0.5),
      lodPixelSize: 3,
      sizeFactor: 1,
    };
    const update = async (size: SizeTheme<any>, more: Partial<typeof props> = {}) => {
      const theme = { color: ColorTheme.Empty, size };
      await visual.createOrUpdate({} as any, theme, { ...props, ...more }, { volume, key: 0 });
      return (visual.renderObject!.values as SpheresValues).lodLevels.ref.value as LodLevelsValue;
    };
    const uniform = (value: number) => UniformSizeTheme({} as any, { value });
    const scales = (v: LodLevelsValue) => v.map((l) => l[3]);

    const small = await update(uniform(0.3));
    expect(small.radius).toBeCloseTo(0.3, 5);
    expect(small[1][3]).toBeCloseTo(Math.sqrt(7), 1);
    // at once, not at the update after
    const large = await update(uniform(1.5));
    expect(large.radius).toBeCloseTo(1.5, 5);
    expect(large[1][3]).toBeLessThan(1.8);
    expect(scales(await update(uniform(1.5)))).toEqual(scales(large));
    // the strides of the dots they are, by the size theme or the factor: none of a stride a small factor has made long
    const factored = await update(uniform(1.5), { sizeFactor: 0.2 });
    expect(factored.map((l) => l[4])).toEqual(small.map((l) => l[4]));
    factored.forEach((l, j) => expect(l[3]).toBeCloseTo(small[j][3], 4));

    // of sizes of their own: none is measured as the largest, of which the others cover less
    const byCell: SizeTheme<any> = {
      factory: () => byCell,
      granularity: 'group',
      size: (location) => ((location as Volume.Cell.Location).cell % 2 ? 1.5 : 0.1),
      props: {},
    };
    const several = await update(byCell);
    expect(several.radius).toBeCloseTo(1.5, 1);
    several.forEach((l) => expect(l[3]).toBeCloseTo(Math.cbrt(l[4]), 4));
    // and of one again
    expect(scales(await update(uniform(1.5)))).toEqual(scales(large));
    visual.destroy();
  });

  it('adds sphere impostor dots in row-major order when no LOD levels are configured', () => {
    const volume = createTestVolume([2, 2, 2], [1, 1, 1, 1, 1, 1, 1, 1]);
    const spheres = createVolumeSphereImpostor(
      undefined as any,
      volume,
      0,
      undefined as any,
      {
        isoValue: Volume.IsoValue.absolute(0.5),
        perturbPositions: false,
        lodPixelSize: 0,
      } as any,
    );

    expect(groupsOf(spheres)).toEqual([0, 1, 2, 3, 4, 5, 6, 7]);
  });
});
