/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the band's extension tracks were drawn from (plugin › Sequence › Tracks): the structure, so its models, and
// each provider's version; what is behind it while the frames move, and the keys a read and its failure are kept by.

import { Model } from '@molstar/model/model/structure/model';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { SequenceTrackContext, SequenceTrackProvider } from '../../spec.js';

/** What the tracks in the band's description were drawn from. */
export interface TracksDrawn {
  readonly structure?: Structure;
  /** By track drawn, or still to be (its data being read): its provider's `version`. */
  readonly versions: ReadonlyMap<string, unknown>;
}

/** The same kept with a step: it holds no structure in memory (one gone is drawn again). */
export interface TracksSaved {
  readonly structure?: WeakRef<Structure>;
  readonly versions: ReadonlyMap<string, unknown>;
}

export const NoTracks: TracksDrawn = { versions: new Map() };

export const saveTracks = ({ structure, versions }: TracksDrawn): TracksSaved => ({
  ...(structure ? { structure: new WeakRef(structure) } : {}),
  versions,
});

export const restoreTracks = ({ structure, versions }: TracksSaved): TracksDrawn => ({
  structure: structure?.deref(),
  versions,
});

export function sameModels(a: Structure | undefined, b: Structure | undefined): boolean {
  if (a === b) return true;
  if (!a || !b || a.models.length !== b.models.length) return false;
  for (let i = 0; i < a.models.length; i++) if (a.models[i] !== b.models[i]) return false;
  return true;
}

/** A provider's version; one that throws has none. */
export function versionOf(p: SequenceTrackProvider, at: SequenceTrackContext): unknown {
  try {
    return p.version?.(at);
  } catch {
    return undefined;
  }
}

const ModelIds = new WeakMap<Model, number>();
let modelIds = 0;
/** What a read, and a failure, of a track is kept by: the track, the structure and its models. */
export function trackKey(track: string, { structure, data }: SequenceTrackContext): string {
  let key = `${structure}\0${track}`;
  for (const m of data?.models ?? []) {
    let id = ModelIds.get(m);
    if (id === undefined) ModelIds.set(m, (id = ++modelIds));
    key += `\0${id}`;
  }
  return key;
}

/** How a track whose picture is behind the 3D view says so: the frame it was drawn from, else that it is on its way. */
export function behindNote(drawn: Structure | undefined, now: Structure | undefined): string {
  const m = drawn?.models[0];
  return m && !sameModels(drawn, now) ? `frame ${Model.TrajectoryInfo.get(m).index + 1}` : 'updating';
}
