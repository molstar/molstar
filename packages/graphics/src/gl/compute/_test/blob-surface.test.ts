/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Box3D } from '@molstar/core/math/geometry/primitives/box3d';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import {
  getBlobClusteringBytes,
  getBlobClusteringSize,
  getBlobShKernels,
  getBlobShMaxDegree,
  getBlobGridSegmentRecords,
  getBlobVec4s,
} from '../blob-surface.js';
import { getWgslKernel } from '../../webgpu/shader/kernel-registry.js';
import { BlobShFitMaxDegree, BlobShFitWorkgroupSize, getBlobShFitLayout } from '../blob-sh-layout.js';

describe('getBlobClusteringBytes', () => {
  const box = Box3D.create(Vec3.create(0, 0, 0), Vec3.create(100, 60, 40));

  it("counts the cells of the clustering's grid", () => {
    const size = getBlobClusteringSize(box, 5000, 8);
    const { cellCount } = getBlobGridSegmentRecords([{ atomStart: 0, atomCount: 5000, box }], 8);
    expect(size).toEqual({ cells: cellCount, atoms: 5000 });
    expect(getBlobClusteringSize(box, 0, 8)).toEqual({ cells: 0, atoms: 0 });
  });

  it('bounds the atoms, the cells and the blobs of the shape', () => {
    // as many groups as the fewer of cells and atoms
    expect(getBlobClusteringBytes({ cells: 10, atoms: 1000 })).toBe(16 * 1000);
    expect(getBlobClusteringBytes({ cells: 100_000, atoms: 1000 })).toBe(4 * 100_001);
    // spherical harmonics of degree 6: 288 B a blob
    expect(16 * getBlobVec4s(6)).toBe(288);
    expect(getBlobClusteringBytes({ cells: 2000, atoms: 1000 }, 6)).toBe(288 * 1000);
  });
});

describe('getBlobShFitLayout', () => {
  it("fits the normal equations of the largest degree in a workgroup's guaranteed memory", () => {
    const { terms, triangle, perThread, workgroupBytes } = getBlobShFitLayout(
      BlobShFitMaxDegree,
      BlobShFitWorkgroupSize,
    );
    expect(terms).toBe((BlobShFitMaxDegree + 1) ** 2);
    // every entry of the triangle and the right-hand side has a thread
    expect(perThread * BlobShFitWorkgroupSize).toBeGreaterThanOrEqual(triangle + terms);
    expect(workgroupBytes).toBeLessThanOrEqual(16_384);
    // degree 6: 49 terms, 1225 + 49 entries, five a thread
    expect(getBlobShFitLayout(6, 256)).toEqual({
      terms: 49,
      legendre: 28,
      triangle: 1225,
      perThread: 5,
      workgroupBytes: 14_572,
    });
    // degree 7 would not fit
    expect(getBlobShFitLayout(7, 256).workgroupBytes).toBeGreaterThan(16_384);
  });
});

describe('getBlobShMaxDegree', () => {
  it("takes the largest degree whose fit fits the device's workgroup memory", () => {
    const degree = (bytes: number) => getBlobShMaxDegree({ maxWorkgroupStorageSize: bytes });
    expect(degree(16_384)).toBe(6);
    expect(degree(32_768)).toBe(8);
    expect(degree(49_152)).toBe(10);
    // the params' largest degree, 12, at most
    expect(degree(1 << 30)).toBe(12);
  });

  it('takes the kernels compiled for a degree past the default ones', () => {
    const registered = getBlobShKernels(6);
    expect(getBlobShKernels(-1)).toBe(registered);
    expect(getBlobShKernels(2)).toBe(registered);
    const eight = getBlobShKernels(8);
    expect(eight).toBe(getBlobShKernels(8));
    expect(eight.fit.name).toBe('blob-fit-sh-8');
    // registered with the blob surface's kernels, their arrays sized by the degree
    expect(getWgslKernel(eight.fit.name)).toContain('const MaxTerms = 81;');
    expect(getWgslKernel(eight.fill.name)).toContain('const MaxTerms = 81;');
    expect(getWgslKernel('blob-fit-sh')).toContain('const MaxTerms = 49;');
  });
});
