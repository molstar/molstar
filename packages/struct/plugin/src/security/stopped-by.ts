/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { AssetManager } from '@molstar/core/util/assets';

/**
 * `assets` whose every read ends with `signal` too (plugin › Security › Reads, `stoppedBy`): for what reads with no
 * signal of its own (a custom property's attach), whose task sees an abort only between a download's chunks.
 */
export function stoppedBy(assets: AssetManager, signal: AbortSignal): AssetManager {
  return Object.assign(Object.create(assets) as AssetManager, {
    resolve: ((asset, type, options) => {
      const given = typeof options === 'object' ? options : options === undefined ? {} : { store: options };
      const both = given.signal ? AbortSignal.any([given.signal, signal]) : signal;
      return assets.resolve(asset, type, { ...given, signal: both });
    }) as AssetManager['resolve'],
  });
}
