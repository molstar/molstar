/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The files of a document, kept for a checkpoint (`_spec/commands.md`, History › Files of a step): what its cells hold
// when it is taken, given to them again when it is restored, instead of asking the network.

import type { StateObjectCell } from '@molstar/core/state';
import { Asset, type AssetManager } from '@molstar/core/util/assets';
import type { AddressNames } from './address-names.js';
import type { KeptAsset } from './assets.js';
import type { ReadGrants } from './grants.js';

/** By how it was read (`readKeyOf`), or the file's id; one let go of is out of it. */
export type FilesOfStep = Map<string, KeptAsset>;

export class KeptFiles {
  /** Those a cell reading again is given now: the restored document's, or the one a failed run is taken back to. */
  source: ReadonlyMap<string, KeptAsset> | undefined;
  /** What the restore under way asks the network for, by name; none: nobody asks. */
  readAgain: Set<string> | undefined;

  constructor(
    private readonly manager: () => AssetManager | undefined,
    private readonly grants: ReadGrants,
    readonly names: AddressNames,
  ) {}

  /** What `cells` read and hold (an archive's entries aside: `MvsxArchives` holds them). */
  of(cells: Iterable<StateObjectCell>): FilesOfStep {
    const manager = this.manager();
    const out: FilesOfStep = new Map();
    if (!manager?.keep) return out;
    const add = (key: string, asset: Asset | undefined) => {
      const kept = asset && !out.has(key) ? manager.keep!(asset) : undefined;
      if (kept) out.set(key, kept);
    };
    for (const { transform } of cells) {
      const params = transform.params as Record<string, unknown> | undefined;
      if (!params) continue;
      for (const { key, asset } of this.grants.readsOf(params)) if (!asset.url.startsWith('arcp:')) add(key, asset);
      for (const key in params) {
        const v = params[key] as Asset | null | undefined;
        if (typeof v === 'object' && v?.kind === 'file' && typeof v.id === 'string') add(v.id, v);
      }
    }
    return out;
  }

  /** What `asset` is read from again (`PolicyAssetManagerOptions.again`). */
  again(asset: Asset, key: string): KeptAsset | undefined {
    const kept = this.source?.get(key);
    if (!kept && Asset.isUrl(asset)) this.readAgain?.add(this.names.of(asset.url));
    return kept;
  }
}
