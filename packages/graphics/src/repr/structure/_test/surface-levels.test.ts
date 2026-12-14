/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ValueCell } from '@molstar/core/util';
import type { LodLevelsValue } from '@molstar/graphics/geo/geometry/lod-levels';
import { LodWholeCount } from '@molstar/graphics/gl/renderable';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { BlobSurfaceLevels, BlobSurfaceMeshParams } from '../visual/blob-surface-mesh.js';
import { getBlobSurfaceLevelResolutions } from '../visual/util/blob-surface-levels.js';
import {
  applySurfaceLevel,
  AutoFinestResolution,
  getSurfaceLevelResolutions,
  getSurfaceLevels,
  getSurfaceLevelToken,
  getSurfaceViewLevels,
  isSurfaceLevelChanged,
  setSurfaceLevelDrawn,
  SurfaceLevelError,
} from '../visual/util/surface-levels.js';

describe("a surface's levels of detail", () => {
  it('are the grid and coarser ones of twice the spacing, each over its range', () => {
    const props = { resolution: 1, lodTolerance: 2, lodMemory: 0, lodRange: undefined };
    const levels = getSurfaceLevels(props);
    expect(levels.map((l) => l.resolution)).toEqual([1, 2, 4, 8]);
    // a level from where a pixel covers its error over the tolerance, to the next's start
    expect(levels[0].lodRange).toEqual([0, (SurfaceLevelError * 2) / 2]);
    expect(levels[1].lodRange).toEqual([(SurfaceLevelError * 2) / 2, (SurfaceLevelError * 4) / 2]);
    expect(levels[3].lodRange).toEqual([(SurfaceLevelError * 8) / 2, Infinity]);
    // to the coarsest grid a surface holds at, a grid at least twice the spacing of the one before, four at most
    expect(getSurfaceLevels({ ...props, resolution: 3 }).map((l) => l.resolution)).toEqual([3, 8]);
    expect(getSurfaceLevels({ ...props, resolution: 2 }).map((l) => l.resolution)).toEqual([2, 4, 8]);
    expect(getSurfaceLevels({ ...props, resolution: 0.5 }).map((l) => l.resolution)).toEqual([0.5, 1.26, 3.175, 8]);
    // as a view's levels: the same ranges
    const view = getSurfaceViewLevels(levels)!;
    expect(view.map((l) => [l[0], l[1]])).toEqual(levels.map((l) => [...l.lodRange!]));
    expect(view.ranges).toBe(true);
    expect(view.pixelSize).toBe(2);
  });

  it("are of the quality's grid, not the grid given, and made at it as it is", () => {
    const props = { quality: 'lower' as const, resolution: 1, lodTolerance: 2, lodMemory: 0, lodRange: undefined };
    const levels = getSurfaceLevels(props);
    expect(levels.map((l) => l.resolution)).toEqual([3, 8]);
    expect(levels.map((l) => l.quality)).toEqual(['custom', 'custom']);
    expect(levels[1].lodRange).toEqual([(SurfaceLevelError * 8) / 2, Infinity]);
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
  });
});
