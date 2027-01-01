/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Every sequence part, its code in the start (plugin › Sequence › Parts).

import type { SequencePart } from '../part.js';
import { GridPart } from './grid.js';
import { PairsPart } from './pairs.js';
import { RegionsPart } from './regions.js';
import { RingsPart } from './rings.js';
import { RowsPart } from './rows.js';

export const AllSequenceParts: readonly SequencePart[] = [RingsPart, PairsPart, GridPart, RowsPart, RegionsPart];
