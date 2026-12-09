/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @molstar/core/repr/def: expansion of definitions (_spec/definitions.md "Expansion"): the derived tree a holder
// computes from, every use replaced by its instance, bounded, instances shared by their inputs and kept across calls
// by a caller's cache; the uses a def's edit reaches.

export { type ExpandCache, expandCache } from './cache.js';
export { type ExpandOptions, type Expansion, expand } from './expand.js';
export { DefIssues } from './issues.js';
export { usesOf } from './uses.js';
