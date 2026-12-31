/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { registerBridges } from '@molstar/seq-core/render/bridge-load';
import { PairsType } from '@molstar/seq-core/render/pairs';
import { regionPairs, regionState } from '@molstar/seq-core/render/pairs-region';
import { builtInPart } from './part.js';

// a bridge's ribbons are the pairs layer in it, read by its region reader (as `built-ins.ts` registers them)
registerBridges(regionPairs, regionState);

/** Pairs of positions as arcs, chords, ribbons or dots, and the bridges between sections. */
export const PairsPart = /* @__PURE__ */ builtInPart('pairs', [{ kind: 'layer-type', type: PairsType }]);
