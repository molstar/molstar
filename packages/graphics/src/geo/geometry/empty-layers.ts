/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { createEmptyClippingMember, createEmptyClippingShared } from './clipping-data.js';
import { createEmptyEmissiveMember, createEmptyEmissiveShared } from './emissive-data.js';
import { createEmptyOverpaintMember, createEmptyOverpaintShared } from './overpaint-data.js';
import { createEmptySubstanceMember, createEmptySubstanceShared } from './substance-data.js';
import { createEmptyTransparencyMember, createEmptyTransparencyShared } from './transparency-data.js';
import { createEmptyWiggleMember, createEmptyWiggleShared } from './wiggle-data.js';

/** The empty layers' cells a merged member owns: its record's (each layer's texture and aggregates) */
export function createEmptyLayersMember() {
  return {
    ...createEmptyOverpaintMember(),
    ...createEmptyTransparencyMember(),
    ...createEmptyEmissiveMember(),
    ...createEmptySubstanceMember(),
    ...createEmptyClippingMember(),
    ...createEmptyWiggleMember(),
  };
}

/** The empty layers' other cells: a merged visual's template's for its members */
export function createEmptyLayersShared() {
  return {
    ...createEmptyOverpaintShared(),
    ...createEmptyTransparencyShared(),
    ...createEmptyEmissiveShared(),
    ...createEmptySubstanceShared(),
    ...createEmptyClippingShared(),
    ...createEmptyWiggleShared(),
  };
}

export type LayerKind = 'overpaint' | 'transparency' | 'emissive' | 'substance' | 'clipping' | 'wiggle';

const SharedByKind: { [k in LayerKind]: () => object } = {
  overpaint: createEmptyOverpaintShared,
  transparency: createEmptyTransparencyShared,
  emissive: createEmptyEmissiveShared,
  substance: createEmptySubstanceShared,
  clipping: createEmptyClippingShared,
  wiggle: createEmptyWiggleShared,
};

/**
 * The cells of layer `kind` beside its record's made `values`' own (fresh, empty): before the layer is written through
 * a merged member's values, whose others are its visual's template's (every member's)
 */
export function ownLayerCells(values: object, kind: LayerKind) {
  Object.assign(values, SharedByKind[kind]());
}
