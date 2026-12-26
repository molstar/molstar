/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// RCSB's Struct* shapes (the package's `_spec`): ids the stub and the loaded part share. No engine code.

import type { Ref } from '@molstar/struct-plugin';

export const RcsbId = 'rcsb';
export const ValidationLabelId = 'rcsb.validation';

/** v5's theme names (`ValidationReport.Tag`). */
export const ValidationThemes = {
  geometryQuality: 'rcsb-geometry-quality',
  densityFit: 'rcsb-density-fit',
  randomCoilIndex: 'rcsb-random-coil-index',
} as const;

/** The report's sequence tracks (plugin › Sequence › Tracks). */
export const ValidationTracks = {
  geometry: 'rcsb.geometry',
  densityFit: 'rcsb.density-fit',
  randomCoilIndex: 'rcsb.random-coil-index',
} as const;

/** v5's clashes representation (`ValidationReport.Tag.Clashes`). */
export const ClashesRepresentation = 'rcsb-clashes';

export const RcsbCommandIds = {
  showClashes: 'rcsb.show-clashes',
  selectClashes: 'rcsb.select-clashes',
} as const;

export interface StructureArgs {
  readonly structure: Ref;
}
