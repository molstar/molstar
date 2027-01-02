/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The charges' sequence track (the package's `_spec`, Plugin part; plugin › Sequence › Tracks): each residue's charge in
// the set read (its atoms' sum) as a bar up or down, in the theme's colors, its cell the hover line's words. Read from
// the file; another set drawn when it is set.

import type { Model } from '@molstar/model/model/structure';
import { continuousColor, type SequenceTrackProvider, trackProperty } from '@molstar/struct-plugin/extension';
import { ChargeColors } from '../partial-charges/color.js';
import { readTypeId, SbNcbrPartialChargesPropertyProvider as Charges } from '../partial-charges/property.js';
import { chargeText, residueChargeAt } from './charges.js';
import { ChargeTrackId } from './types.js';

export const ChargeTrack: SequenceTrackProvider = {
  id: ChargeTrackId,
  label: 'Partial charge',
  ...trackProperty(Charges, 'the partial charges', 'its file'),
  layer({ data }) {
    const charged = (data?.models ?? []).filter((m) => Charges.get(m).value);
    if (!charged.length) throw new Error('its file has no partial charges');
    // each model by the set it reads, all on one scale, as the theme's
    const maxOf = (m: Model) => Charges.get(m).value!.maxAbsoluteResidueCharges.get(readTypeId(m)) ?? 0;
    const max = Math.max(...charged.map(maxOf)) || 1;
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
