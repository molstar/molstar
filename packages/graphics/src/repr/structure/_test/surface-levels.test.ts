/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import fs from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { Sphere3D } from '@molstar/core/math/geometry';
import { PrincipalAxes } from '@molstar/core/math/linear-algebra/matrix/principal-axes';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { SortedArray } from '@molstar/core/data/int';
import { ValueCell } from '@molstar/core/util';
import { CIF } from '@molstar/io/reader/cif';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { Structure, type Unit } from '@molstar/model/model/structure';
import { MolecularSurfaceCalculationParams } from '@molstar/core/math/geometry/molecular-surface';
import { computeMarchingCubesMesh } from '../../../geo/util/marching-cubes/algorithm.js';
import { Mesh } from '../../../geo/geometry/mesh/mesh.js';
import { PhysicalSizeThemeProvider } from '../../../theme/size/physical.js';
import { computeStructureGaussianDensity, DefaultGaussianDensityProps } from '../visual/util/gaussian.js';
import { computeStructureMolecularSurface } from '../visual/util/molecular-surface.js';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import { LodWholeCount } from '@molstar/graphics/gl/renderable';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { BlobSurfaceLevels, BlobSurfaceMeshParams } from '../visual/blob-surface-mesh.js';
import { getBlobSurfaceBoundingSphere } from '../visual/util/blob-surface.js';
import { getBlobSurfaceLevelResolutions } from '../visual/util/blob-surface-levels.js';
import {
  applySurfaceLevel,
  AutoFinestResolution,
  getMeshLevelOffset,
  getMovedPositions,
  getSurfaceLevelOffset,
  getSurfaceLevelPropsOffset,
  getSurfaceLevelsOutwards,
  getSurfaceLevelResolutions,
  getSurfaceLevels,
  getSurfaceLevelToken,
  getSurfaceViewLevels,
  getUnitLevelProps,
  getUnitThickness,
  isSurfaceLevelChanged,
  setSurfaceLevelDrawn,
  SurfaceLevelError,
  SurfaceLevelsParams,
} from '../visual/util/surface-levels.js';

describe("a surface's levels of detail", () => {
  it('are the grid and coarser ones of twice the spacing, each over its range', () => {
    const props = { resolution: 1, lodTolerance: 2, lodMemory: 0, lodRange: undefined };
    const levels = getSurfaceLevels(props);
    expect(levels.map((l) => l.resolution)).toEqual([1, 2, 4, 8]);
    // a level from where a pixel covers its error over the tolerance, to the next's start; its index the third
    expect(levels[0].lodRange).toEqual([0, (SurfaceLevelError * 2) / 2, 0]);
    expect(levels[1].lodRange).toEqual([(SurfaceLevelError * 2) / 2, (SurfaceLevelError * 4) / 2, 1]);
    expect(levels[3].lodRange).toEqual([(SurfaceLevelError * 8) / 2, Infinity, 3]);
    // to the coarsest grid a surface holds at, a grid at least twice the spacing of the one before, four at most
    expect(getSurfaceLevels({ ...props, resolution: 3 }).map((l) => l.resolution)).toEqual([3, 8]);
    expect(getSurfaceLevels({ ...props, resolution: 2 }).map((l) => l.resolution)).toEqual([2, 4, 8]);
    expect(getSurfaceLevels({ ...props, resolution: 0.5 }).map((l) => l.resolution)).toEqual([0.5, 1.26, 3.175, 8]);
    // as a view's levels: the same ranges
    const view = getSurfaceViewLevels(levels)!;
    expect(view.map((l) => [l[0], l[1]])).toEqual(levels.map((l) => [l.lodRange![0], l.lodRange![1]]));
    expect(view.ranges).toBe(true);
    expect(view.pixelSize).toBe(2);
  });

  it("are of the quality's grid, not the grid given, and made at it as it is", () => {
    const props = { quality: 'lower' as const, resolution: 1, lodTolerance: 2, lodMemory: 0, lodRange: undefined };
    const levels = getSurfaceLevels(props);
    expect(levels.map((l) => l.resolution)).toEqual([3, 8]);
    expect(levels.map((l) => l.quality)).toEqual(['custom', 'custom']);
    expect(levels[1].lodRange).toEqual([(SurfaceLevelError * 8) / 2, Infinity, 1]);
    // no coarser grid: the props, their quality kept
    const lowest = { ...props, quality: 'lowest' as const };
    expect(getSurfaceLevels(lowest)[0]).toBe(lowest);
  });

  it("with the quality by a structure's size: from a fine grid near a view to that quality's", () => {
    // a large structure's: the finest what a unit near a view affords
    expect(getSurfaceLevelResolutions(8, true)).toEqual([AutoFinestResolution, 1.26, 3.175, 8]);
    expect(getSurfaceLevelResolutions(3, true)).toEqual([AutoFinestResolution, 1.225, 3]);
    expect(getSurfaceLevelResolutions(1.3, true)).toEqual([AutoFinestResolution, 1.3]);
    // no grid of twice the spacing, or the quality's finer: its own alone
    expect(getSurfaceLevelResolutions(0.8, true)).toEqual([0.8]);
    expect(getSurfaceLevelResolutions(0.3, true)).toEqual([0.3]);
    // a quality given: from its grid to the coarsest a surface holds at
    expect(getSurfaceLevelResolutions(0.8, false)).toEqual([0.8, 1.724, 3.713, 8]);
    expect(getSurfaceLevelResolutions(8, false)).toEqual([8]);
  });

  /** a unit of atoms at `positions`, as far as its thickness reads it */
  const unitAt = (positions: number[]) => ({ principalAxes: PrincipalAxes.ofPositions(positions) }) as unknown as Unit;
  /** atoms 1.5 Å apart along a line in direction `d` */
  const line = (d: readonly [number, number, number]) => {
    const l = Math.hypot(...d);
    return unitAt(Array.from({ length: 90 }, (_, i) => (Math.floor(i / 3) * 1.5 * d[i % 3]) / l));
  };

  it('are of a grid the unit holds, whatever way it is turned, in order', async () => {
    const props = { resolution: 1, lodTolerance: 2, lodMemory: 0, lodRange: undefined };
    const grids = (unit: Unit, p: Parameters<typeof getSurfaceLevels>[0] = props) =>
      getSurfaceLevels(p).map((l) => getUnitLevelProps(unit, l).resolution);
    const crambin = (await loadCrambin()).units[0];
    expect(getUnitThickness(crambin)).toBeCloseTo(20.6, 0);
    expect(grids(crambin)).toEqual([1, 2, 4, 8]);
    // a line of atoms, an atom: a grid that holds it
    for (const d of [
      [0, 0, 1],
      [1, 1, 1],
      [3, -1, 2],
    ] as const) {
      expect(getUnitThickness(line(d))).toBeCloseTo(3.4, 1);
      expect(grids(line(d))).toEqual([1, 1, 1, 1]);
    }
    expect(grids(unitAt([5, 5, 5]))).toEqual([1, 2, 2, 2]);
    // the ranges as given: every level's alike
    const coarsest = getSurfaceLevels(props)[3];
    expect(getUnitLevelProps(line([1, 1, 1]), coarsest)).toEqual({ ...coarsest, resolution: 1 });
    // grids not of twice the spacing: none finer than the one before
    const half = grids(line([1, 1, 1]), { ...props, resolution: 0.5 });
    expect(half).toEqual([...half].sort((a, b) => a - b));
    // no level: its grid as asked for
    const whole = { ...coarsest, lodFinest: undefined };
    expect(getUnitLevelProps(line([1, 1, 1]), whole)).toBe(whole);
    // the grid a whole structure affords: every unit's
    const affords = { ...coarsest, lodAffords: true };
    expect(getUnitLevelProps(line([1, 1, 1]), affords)).toBe(affords);
  });

  it("of a short helix' molecular surface: none empty", async () => {
    const crambin = await loadCrambin();
    const elements = crambin.units[0].elements.filter((e) => {
      const seq = crambin.model.atomicHierarchy.residues.label_seq_id.value(
        crambin.model.atomicHierarchy.residueAtomSegments.index[e],
      );
      return seq >= 7 && seq <= 19;
    });
    const helix = Structure.create([crambin.units[0].getChild(SortedArray.ofSortedArray(elements))]);
    const levels = getSurfaceLevels({ resolution: 1, lodTolerance: 2, lodMemory: 0, lodRange: undefined });
    for (const level of levels) {
      const { resolution } = getUnitLevelProps(helix.units[0], level);
      expect((await createSurface(helix, 'molecular', resolution)).triangleCount).toBeGreaterThan(20);
    }
  });

  it("of a blob surface are grids by the blobs' size, each made as it is", () => {
    const defaults = PD.getDefaultValues(BlobSurfaceMeshParams);
    // a large structure's (`auto`, 8 Å): from the fine grid to its own, both coarsened to blobs of 30 Å
    expect(getBlobSurfaceLevelResolutions(8, true, defaults)).toEqual([5.188, 20]);
    // a quality given: to the lowest quality's, so coarsened (small blobs are lost past it)
    expect(getBlobSurfaceLevelResolutions(1, false, { ...defaults, blobSize: 8 })).toEqual([1.75, 3.5, 7, 14]);
    // not coarsened: as any surface's
    expect(getBlobSurfaceLevelResolutions(1, false, { ...defaults, adjustResolution: false })).toEqual([1, 2, 4, 8]);
    // a small structure's: its own grid alone
    expect(getBlobSurfaceLevelResolutions(0.5, true, defaults)).toEqual([0.5]);

    const props = { ...defaults, quality: 'custom' as const, resolution: 1, blobSize: 8, lodTolerance: 2 };
    const levels = BlobSurfaceLevels.getLevels(props);
    expect(levels.map((l) => l.resolution)).toEqual([1.75, 3.5, 7, 14]);
    expect(levels.every((l) => l.adjustResolution === false)).toBe(true);
    // none: the props, coarsened by the visual
    const off = { ...props, lodTolerance: 0 };
    expect(BlobSurfaceLevels.getLevels(off)[0]).toBe(off);
  });

  it('are the props alone without a tolerance or a coarser grid', () => {
    const off = { resolution: 1, lodTolerance: 0, lodMemory: 0, lodRange: undefined };
    expect(getSurfaceLevels(off)).toEqual([off]);
    expect(getSurfaceLevels(off)[0]).toBe(off);
    expect(getSurfaceViewLevels(getSurfaceLevels(off))).toBeUndefined();
    const coarse = { resolution: 8, lodTolerance: 2, lodMemory: 0, lodRange: undefined };
    expect(getSurfaceLevels(coarse)).toEqual([coarse]);
    expect(getSurfaceLevels({ ...coarse, resolution: 5 }).length).toBe(1);
    // a range left from before is dropped
    expect(getSurfaceLevels({ ...off, lodRange: [0, 1] as const })[0].lodRange).toBeUndefined();
  });

  it('give a geometry its range and the one before it: the coarsest drawn over both, a finer one not till set', () => {
    const coarsest = { lodLevels: ValueCell.create([] as LodLevelsValue) };
    applySurfaceLevel(coarsest, { lodTolerance: 2, lodRange: [2, Infinity] });
    expect(coarsest.lodLevels.ref.value.map((l) => [l[0], l[1], l[2]])).toEqual([
      [2, Infinity, LodWholeCount],
      [0, 2, LodWholeCount],
    ]);
    expect(coarsest.lodLevels.ref.value.ranges).toBe(true);
    expect(coarsest.lodLevels.ref.value.pixelSize).toBe(2);

    const finer = { lodLevels: ValueCell.create([] as LodLevelsValue) };
    applySurfaceLevel(finer, { lodTolerance: 2, lodRange: [0.5, 1] });
    expect(finer.lodLevels.ref.value.map((l) => [l[0], l[1], l[2]])).toEqual([
      [0.5, 1, 0],
      [0, 0.5, 0],
    ]);
    // set in place: the value what its geometry was made with
    const token = getSurfaceLevelToken(finer);
    const version = finer.lodLevels.ref.version;
    expect(setSurfaceLevelDrawn(finer, true, false)).toBe(true);
    expect(finer.lodLevels.ref.value.map((l) => l[2])).toEqual([LodWholeCount, 0]);
    expect(finer.lodLevels.ref.version).not.toBe(version);
    expect(setSurfaceLevelDrawn(finer, true, false)).toBe(false);
    expect(setSurfaceLevelDrawn(finer, true, true)).toBe(true);
    expect(finer.lodLevels.ref.value.map((l) => l[2])).toEqual([LodWholeCount, LodWholeCount]);
    expect(getSurfaceLevelToken(finer)).toBe(token);
    // made again: another
    applySurfaceLevel(finer, { lodTolerance: 2, lodRange: [0.5, 1] });
    expect(getSurfaceLevelToken(finer)).not.toBe(token);

    // the finest: nothing before it
    const finest = { lodLevels: ValueCell.create([] as LodLevelsValue) };
    applySurfaceLevel(finest, { lodTolerance: 2, lodRange: [0, 0.5] });
    expect(finest.lodLevels.ref.value.length).toBe(1);
    expect(setSurfaceLevelDrawn(finest, true, true)).toBe(true);
    // no level: none
    applySurfaceLevel(finest, { lodTolerance: 0, lodRange: undefined });
    expect(finest.lodLevels.ref.value.length).toBe(0);
    expect(setSurfaceLevelDrawn(finest, true, true)).toBe(false);
  });

  it('change with the tolerance or the range', () => {
    const a = { lodTolerance: 2, lodMemory: 0, lodRange: [0, 1] as const };
    expect(isSurfaceLevelChanged(a, { ...a, lodRange: [0, 1] })).toBe(false);
    expect(isSurfaceLevelChanged(a, { ...a, lodMemory: 64 })).toBe(false);
    expect(isSurfaceLevelChanged(a, { ...a, lodRange: [0, 2] })).toBe(true);
    expect(isSurfaceLevelChanged(a, { ...a, lodTolerance: 4 })).toBe(true);
    expect(isSurfaceLevelChanged(a, { ...a, lodRange: undefined })).toBe(true);
    expect(isSurfaceLevelChanged(a, { ...a, lodCoarsest: 4 })).toBe(true);
  });
});

const examples = path.resolve(import.meta.dirname, '../../../../../../data/examples');

/** crambin (327 atoms), one chain */
async function loadCrambin() {
  const parsed = await CIF.parse(fs.readFileSync(path.join(examples, '1crn.cif'), 'utf8')).run();
  if (parsed.isError) throw new Error(parsed.message);
  const trajectory = await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run();
  return Structure.ofModel(trajectory.representative);
}

const sizeTheme = PhysicalSizeThemeProvider.factory(
  {} as never,
  PD.getDefaultValues(PhysicalSizeThemeProvider.getParams({} as never)),
);

/** A structure's surface of a kind at a grid on the CPU, in model space */
async function createSurface(structure: Structure, kind: 'gaussian' | 'molecular', resolution: number) {
  if (kind === 'gaussian') {
    const props = { ...DefaultGaussianDensityProps, resolution };
    const d = await computeStructureGaussianDensity(structure, sizeTheme, props).run();
    const isoLevel = Math.exp(-props.smoothness) / d.radiusFactor;
    const mesh = await computeMarchingCubesMesh({ isoLevel, scalarField: d.field, idField: d.idField }).run();
    Mesh.transform(mesh, d.transform);
    return mesh;
  }
  const props = {
    ...PD.getDefaultValues(MolecularSurfaceCalculationParams),
    resolution,
    ignoreHydrogens: true,
    traceOnly: false,
    includeParent: false,
  };
  const d = await computeStructureMolecularSurface(structure, sizeTheme, props as never).run();
  const mesh = await computeMarchingCubesMesh({
    isoLevel: props.probeRadius,
    scalarField: d.field,
    idField: d.idField,
  }).run();
  Mesh.transform(mesh, d.transform);
  return mesh;
}

/** The area (Å²) a mesh covers seen along x, y and z on average, in cells of 0.25 Å, its vertices at `v` (drawn) */
function getProjectedArea(mesh: Mesh, v: ArrayLike<number> = mesh.vertexBuffer.ref.value) {
  const ix = mesh.indexBuffer.ref.value;
  const cell = 0.25;
  let sum = 0;
  for (const [ax, ay] of [
    [1, 2],
    [0, 2],
    [0, 1],
  ]) {
    const covered = new Set<number>();
    for (let i = 0; i < mesh.triangleCount * 3; i += 3) {
      const [a, b, c] = [ix[i] * 3, ix[i + 1] * 3, ix[i + 2] * 3];
      const xs = [v[a + ax], v[b + ax], v[c + ax]];
      const ys = [v[a + ay], v[b + ay], v[c + ay]];
      const d = (xs[1] - xs[0]) * (ys[2] - ys[0]) - (xs[2] - xs[0]) * (ys[1] - ys[0]);
      if (d === 0) continue;
      for (let gx = Math.floor(Math.min(...xs) / cell); gx <= Math.ceil(Math.max(...xs) / cell); ++gx) {
        for (let gy = Math.floor(Math.min(...ys) / cell); gy <= Math.ceil(Math.max(...ys) / cell); ++gy) {
          const [px, py] = [(gx + 0.5) * cell, (gy + 0.5) * cell];
          const s = ((xs[1] - px) * (ys[2] - py) - (xs[2] - px) * (ys[1] - py)) / d;
          const t = ((xs[2] - px) * (ys[0] - py) - (xs[0] - px) * (ys[2] - py)) / d;
          if (s >= 0 && t >= 0 && s + t <= 1) covered.add(gx * 100_003 + gy);
        }
      }
    }
    sum += covered.size * cell * cell;
  }
  return sum / 3;
}

describe("a surface's coarser levels", () => {
  it('are offset by their finest grid: none for the finest or without levels, within half their cell', () => {
    const levels = getSurfaceLevels({ resolution: 1, lodTolerance: 2, lodMemory: 0, lodRange: undefined });
    expect(levels.map((l) => l.lodFinest)).toEqual([1, 1, 1, 1]);
    // one grid (no tolerance, or none coarser): never offset, a finest grid given or not
    for (const one of [
      { resolution: 4, lodTolerance: 0, lodMemory: 0, lodRange: undefined, lodFinest: 1 },
      { resolution: 8, lodTolerance: 2, lodMemory: 0, lodRange: [0, 1, 1] as const, lodFinest: 1 },
    ]) {
      const [single] = getSurfaceLevels(one);
      expect(single.lodFinest).toBeUndefined();
      expect(getSurfaceLevelPropsOffset('molecular', single)).toBe(0);
    }
    expect(getSurfaceLevelPropsOffset('molecular', levels[0])).toBe(0);
    expect(getSurfaceLevelPropsOffset('molecular', { resolution: 8 })).toBe(0);
    // a molecular surface's coarser grid thinner (out, above 0); a Gaussian's and a blob's as they are
    expect(getSurfaceLevelPropsOffset('molecular', levels[2])).toBeGreaterThan(0);
    expect(getSurfaceLevelPropsOffset('gaussian', levels[2])).toBe(0);
    expect(getSurfaceLevelPropsOffset('blob', levels[2])).toBe(0);
    for (const grid of [2, 4, 8, 16, 32]) {
      expect(Math.abs(getSurfaceLevelOffset('molecular', grid, 0.5))).toBeLessThanOrEqual(SurfaceLevelError * grid);
    }
  });

  it('have the same bounds, out by the farthest any is drawn: an instance is of one level at any distance', () => {
    const levels = getSurfaceLevels({ resolution: 1, lodTolerance: 2, lodMemory: 0, lodRange: undefined });
    expect(levels.length).toBe(4);
    const outwards = levels.map((l) => getSurfaceLevelsOutwards('molecular', l));
    expect(outwards[0]).toBe(getSurfaceLevelPropsOffset('molecular', levels[3]));
    expect(outwards[0]).toBeGreaterThan(0);
    expect(new Set(outwards).size).toBe(1);
    const atoms = Sphere3D.create(Vec3.create(1, 2, 3), 20);
    const blob = { blobSize: 4, radiusOffset: 0, smoothness: 1.5 };
    const radii = levels.map((l) => {
      const props = { ...blob, lodCoarsest: l.lodCoarsest };
      return getBlobSurfaceBoundingSphere(Sphere3D(), atoms, 1.7, props, l.resolution).radius;
    });
    expect(new Set(radii).size).toBe(1);
    // without levels each surface's own
    expect(getSurfaceLevelsOutwards('molecular', { resolution: 8 })).toBe(0);
  });

  it("cover about the finest's area drawn at a coarse grid, a molecular surface's", async () => {
    const structure = await loadCrambin();
    const finest = getProjectedArea(await createSurface(structure, 'molecular', 1));
    const level = await createSurface(structure, 'molecular', 4);
    // 13 % less
    expect(getProjectedArea(level) / finest - 1).toBeLessThan(-0.1);
    // drawn along its own normals (the vertex stage's)
    const offset = getMeshLevelOffset(level, getSurfaceLevelOffset('molecular', 4, 1));
    expect(offset).not.toBe(0);
    expect(Math.abs(getProjectedArea(level, getMovedPositions(level, offset)) / finest - 1)).toBeLessThan(0.05);
  });

  it("are drawn at their offset, their vertices as made: its level's value, its bounds out by it", async () => {
    const structure = await loadCrambin();
    const level = await createSurface(structure, 'molecular', 4);
    const made = Float32Array.from(level.vertexBuffer.ref.value);
    const radius = level.boundingSphere.radius;
    const [, , own] = getSurfaceLevels({ resolution: 1, lodTolerance: 2, lodMemory: 0, lodRange: undefined });
    expect(own.resolution).toBe(4);
    // levels that are objects of their own: their maker's bounds, the same for each
    applySurfaceLevel(level, own, 'molecular');
    expect(level.boundingSphere.radius).toBe(radius);
    // a target's, of one object
    const props = { ...own, lodCoarsest: undefined };
    const outwards = getSurfaceLevelPropsOffset('molecular', props);
    applySurfaceLevel(level, props, 'molecular');
    const levels = level.lodLevels.ref.value;
    // the level's range and the one before it, at its offset along its own normals
    for (const l of levels) expect(l[7]).toBe(getMeshLevelOffset(level, outwards));
    expect(Array.from(level.vertexBuffer.ref.value)).toEqual(Array.from(made));
    expect(level.boundingSphere.radius).toBeCloseTo(radius + outwards, 4);
    // again (made again in place): the bounds out once
    applySurfaceLevel(level, props, 'molecular');
    expect(level.boundingSphere.radius).toBeCloseTo(radius + outwards, 4);
    // a Gaussian's none; the finest's none
    applySurfaceLevel(level, props, 'gaussian');
    expect(level.lodLevels.ref.value[0][7]).toBeUndefined();
    applySurfaceLevel(level, { ...props, resolution: 1 }, 'molecular');
    expect(level.lodLevels.ref.value[0][7]).toBeUndefined();
  });

  it("are Gaussian surfaces about the finest's area to 4 Å as made", async () => {
    const structure = await loadCrambin();
    const finest = getProjectedArea(await createSurface(structure, 'gaussian', 1));
    for (const grid of [2, 4]) {
      const level = getProjectedArea(await createSurface(structure, 'gaussian', grid));
      expect(Math.abs(level / finest - 1), `${grid} Å`).toBeLessThan(0.05);
    }
  });
});
