/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Task } from '@molstar/core/task';
import { Asset, type AssetManager, DefaultAssetManager } from '@molstar/core/util/assets';
import type { DataType } from '@molstar/core/util/data-source';

// Tiny maps made in the test, never read from the network: `testing`'s CCP4 map (a Gaussian blob on an n³ grid).

export { ccp4Map } from '../../../testing.js';

/** A density server's header for an entry: one sampling, two channels (2Fo-Fc, Fo-Fc), `levels` detail levels (one). */
export function densityHeader(n = 9, levels = 1) {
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
    availablePrecisions: Array.from({ length: levels }, (_, i) => ({ precision: i, maxVoxels: 1_000_000 * 8 ** i })),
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
