/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Task } from '@molstar/core/task';
import { Asset, type AssetManager, DefaultAssetManager } from '@molstar/core/util/assets';
import type { DataType } from '@molstar/core/util/data-source';

// Tiny maps made in the test, never read from the network: a CCP4 file (a 1,024-byte header and float32 values) of a
// Gaussian blob on an n³ grid (9³: its peak on a grid point).

/** A CCP4 map of an n³ grid (little endian, mode 2), a blob of height `peak` at its center, `cell` Å a side. */
export function ccp4Map(name: string, o: { n?: number; peak?: number; cell?: number } = {}) {
  const n = o.n ?? 9;
  const peak = o.peak ?? 1;
  const cell = o.cell ?? 16;
  const values = new Float32Array(n * n * n);
  const c = (n - 1) / 2;
  let min = Infinity;
  let max = -Infinity;
  let sum = 0;
  for (let z = 0, i = 0; z < n; z++)
    for (let y = 0; y < n; y++)
      for (let x = 0; x < n; x++, i++) {
        const d2 = (x - c) ** 2 + (y - c) ** 2 + (z - c) ** 2;
        const v = peak * Math.exp(-d2 / 4);
        values[i] = v;
        min = Math.min(min, v);
        max = Math.max(max, v);
        sum += v;
      }
  const bytes = new Uint8Array(1024 + values.byteLength);
  const view = new DataView(bytes.buffer);
  const int = (w: number, v: number) => view.setInt32(w * 4, v, true);
  const float = (w: number, v: number) => view.setFloat32(w * 4, v, true);
  int(0, n);
  int(1, n);
  int(2, n);
  int(3, 2);
  int(4, 0);
  int(5, 0);
  int(6, 0);
  int(7, n);
  int(8, n);
  int(9, n);
  float(10, cell);
  float(11, cell);
  float(12, cell);
  float(13, 90);
  float(14, 90);
  float(15, 90);
  int(16, 1);
  int(17, 2);
  int(18, 3);
  float(19, min);
  float(20, max);
  float(21, sum / values.length);
  int(22, 1);
  int(23, 0);
  bytes.set([77, 65, 80, 32], 52 * 4); // 'MAP '
  bytes.set([68, 65, 0, 0], 53 * 4); // little endian
  bytes.set(new Uint8Array(values.buffer), 1024);
  return { name, bytes };
}

/** A density server's header for an entry: one sampling, two channels (2Fo-Fc, Fo-Fc), one detail level. */
export function densityHeader(n = 9) {
  const info = { mean: 0, min: -1, max: 1, sigma: 0.25 };
  return {
    formatVersion: '1.0.0',
    axisOrder: [0, 1, 2],
    origin: [0, 0, 0],
    dimensions: [1, 1, 1],
    spacegroup: { number: 1, size: [16, 16, 16], angles: [90, 90, 90], isPeriodic: false },
    channels: ['2FO-FC', 'FO-FC'],
    valueType: 'float32',
    blockSize: 96,
    sampling: [{ byteOffset: 0, rate: 1, sampleCount: [n, n, n], valuesInfo: [info, info] }],
    availablePrecisions: [{ precision: 0, maxVoxels: 1_000_000 }],
    isAvailable: true,
  };
}

/** An asset manager serving `files` by URL (any other URL fails at once, never fetched): what a host's server would. */
export class MemoryAssets extends DefaultAssetManager {
  constructor(readonly files: Readonly<Record<string, Uint8Array>>) {
    super();
  }

  override resolve<T extends DataType>(asset: Asset, type: T, options?: boolean | AssetManager.ResolveOptions) {
    if (!Asset.isUrl(asset)) return super.resolve(asset, type, options);
    const bytes = this.files[asset.url];
    if (!bytes)
      return Task.create(`Read ${asset.url}`, async () => {
        throw new Error(`Not served: ${asset.url}`);
      });
    // as a network read: the body's size checked against `maxBytes` (the manager's own, for a file)
    return super.resolve(Asset.File(new File([bytes as BlobPart], 'served')), type, options);
  }
}
