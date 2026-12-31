/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The sequence parts as lazy loaders (plugin › Sequence › Parts): each a declaration, its code a chunk of its own
// fetched when a SeqViewSpec first asks for it. A part's module is reached by `import()` alone.

import type { LazySequencePart } from '../part.js';

export const LazyRings: LazySequencePart = {
  id: 'seq-rings',
  title: 'Rings',
  draws: ['rings'],
  load: async () => (await import('./rings.js')).RingsPart,
};
export const LazyPairs: LazySequencePart = {
  id: 'seq-pairs',
  title: 'Pairs',
  draws: ['pairs', 'bridge'],
  load: async () => (await import('./pairs.js')).PairsPart,
};
export const LazyGrid: LazySequencePart = {
  id: 'seq-grid',
  title: 'Grids and matrices',
  draws: ['grid', 'matrix'],
  load: async () => (await import('./grid.js')).GridPart,
};
export const LazyRows: LazySequencePart = {
  id: 'seq-rows',
  title: 'Alignment rows and logos',
  draws: ['rows', 'logo'],
  load: async () => (await import('./rows.js')).RowsPart,
};
export const LazyRegions: LazySequencePart = {
  id: 'seq-regions',
  title: 'Bands, frames and variants',
  draws: ['bands', 'frame', 'variants'],
  load: async () => (await import('./regions.js')).RegionsPart,
};

export const AllLazySequenceParts: readonly LazySequencePart[] = [
  LazyRings,
  LazyPairs,
  LazyGrid,
  LazyRows,
  LazyRegions,
];
