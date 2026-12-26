/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The charges' sequence track (the package's `_spec`, Plugin part; plugin › Sequence › Tracks): each residue's charge in
// the set read (its atoms' sum) as a bar up or down, in the theme's colors, its cell the hover line's words. Read from
// the file; another set drawn when it is set.

import { continuousColor, type SequenceTrackProvider, trackProperty } from '@molstar/struct-plugin/extension';
import { ChargeColors } from '../partial-charges/color.js';
import { readTypeId, SbNcbrPartialChargesPropertyProvider as Charges } from '../partial-charges/property.js';
import { chargeText, residueChargeAt } from './charges.js';
import { ChargeTrackId } from './types.js';

const read = trackProperty(Charges, 'the partial charges', 'its file');

export const ChargeTrack: SequenceTrackProvider = {
  id: ChargeTrackId,
  label: 'Partial charge',
  prepare: ({ data, assets, signal }) => read(data?.models, assets, signal),
  version: ({ data }) => (data && Charges.get(data.model).value ? readTypeId(data.model) : undefined),
  layer({ data }) {
    const charges = data && Charges.get(data.model).value;
    if (!charges) throw new Error('its file has no partial charges');
    const max = charges.maxAbsoluteResidueCharges.get(readTypeId(data.model)) || 1;
    const { Negative, Zero, Positive } = ChargeColors;
    return {
      values: residueChargeAt,
      domain: [-max, max],
      color: continuousColor([Negative, Zero, Positive], [-max, max]),
    };
  },
  cell(_r, at) {
    const charge = at && residueChargeAt(at);
    return charge === undefined ? undefined : chargeText(charge);
  },
};
