/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Sequence node's words (viewer › Sequence): its facts on its Scene row and in its inspector's header ("3 tracks ·
// auto", "whole chains" past the size gate), and the tracks in the composition's order. Eager and small: Scene draws
// the row before the inspector's chunk loads.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { Ref, StructPlugin } from '@molstar/struct-plugin';
import { BandTracks, type StructSequenceModel } from '@molstar/struct-plugin/default';

export const FollowBehavior = 'sequence.behavior.follow';

/** The tracks the band can show, in the composition's order (the built-ins; extensions' after them by order). */
export const TrackOrder: readonly string[] = Object.keys(BandTracks);

/** A track's name in the inspector. */
export const TrackLabels: Readonly<Record<string, string>> = { ruler: 'Ruler', letters: 'Letters' };

const plural = (n: number, word: string) => `${n} ${word}${n === 1 ? '' : 's'}`;

/** Whether the band follows the focus and a load (`sequence.behavior.follow` on): "auto" on the row. */
export function followsState(plugin: StructPlugin): ReadonlyState<boolean> {
  return derive(plugin.models.behaviors, (list) => list.find((b) => b.id === FollowBehavior)?.enabled === true);
}

/**
 * The Sequence node's facts (EC-125): its tracks shown, "auto" while it follows, "whole chains" while the band shows
 * this structure past the size gate.
 */
export function sequenceFacts(plugin: StructPlugin, seq: StructSequenceModel, structure: Ref): ReadonlyState<string> {
  return derive([seq.bands, followsState(plugin), seq.wholeChains, seq.structure], (_bands, auto, whole, shown) =>
    [
      plural(seq.band(structure).tracks.length, 'track'),
      ...(auto ? ['auto'] : []),
      ...(whole && shown === structure ? ['whole chains'] : []),
    ].join(' · '),
  );
}
