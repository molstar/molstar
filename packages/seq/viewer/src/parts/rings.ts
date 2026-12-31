/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { RingsLayout } from '@molstar/seq-core/render/layout/rings';
import { builtInPart } from './part.js';

/** Sections as rings: a genome's chromosomes, a plasmid. Links across a ring are `PairsPart`'s. */
export const RingsPart = /* @__PURE__ */ builtInPart('rings', [{ kind: 'layout', layout: RingsLayout }]);
