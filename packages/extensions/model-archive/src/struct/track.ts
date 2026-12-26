/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The confidence track (the package's `_spec`, Plugin part; plugin › Sequence › Tracks): each residue's pLDDT under
// the letters, a Seq* `values` layer colored by the confidence theme's four bands (Seq*'s `binned` palette over the
// value; the bins' edges just above 50, 70 and 90, so a score on an edge is in the lower band as the theme's "above"
// rule has it, the value itself true), its cell the hover line's words. A structure with no pLDDT draws nothing.

import { binnedColor, type SequenceTrackProvider } from '@molstar/struct-plugin/extension';
import { PlddtBands } from '../quality-assessment/plddt-bands.js';
import { plddtAt, plddtWords } from './quality.js';
import { ConfidenceTrackId } from './types.js';

/**
 * How far above a band's edge its bin starts: the palette's bins are closed and the higher one takes a shared edge, so
 * an edge moved up by this puts a score of exactly 90 in "Confident" (the theme: above 90 is Very high). Far under the
 * scores' resolution.
 */
export const BandEdgeShift = 1e-9;

const Bands = [...PlddtBands].reverse();
/** The bands as Seq*'s binned palette over the value, from the lowest (edges 0, 50, 70, 90, 100). */
export const ConfidenceEdges = [0, ...Bands.slice(1).map((b) => b.above + BandEdgeShift), 100];
export const ConfidenceColors = Bands.map((b) => b.color);

export const ConfidenceTrack: SequenceTrackProvider = {
  id: ConfidenceTrackId,
  label: 'Confidence',
  layer: () => ({ values: plddtAt, domain: [0, 100], color: binnedColor(ConfidenceEdges, ConfidenceColors) }),
  cell(_r, at) {
    const score = at && plddtAt(at);
    if (score === undefined) return undefined;
    const { value, band } = plddtWords(score);
    return { text: value, note: band.toLowerCase() };
  },
};
