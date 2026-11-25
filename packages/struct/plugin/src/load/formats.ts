/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The readers every composition that loads has beside mmCIF (plugin › Loading › Formats): PDB and GRO, the commonest
// structure files. Registered with the engine by the `data-loads` feature's `init`, from this chunk.

import type { PluginRegistryEntry } from '@molstar/plugin/spec';
import { Gro } from '@molstar/plugin/state/formats/trajectory/gro';
import { Pdb } from '@molstar/plugin/state/formats/trajectory/pdb';

export const LoadFormats: readonly PluginRegistryEntry[] = [Pdb, Gro];
