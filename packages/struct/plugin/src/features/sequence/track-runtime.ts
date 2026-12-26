/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The extensions' tracks in the band's description (plugin › Sequence › Tracks, Following): their layers, the reads
// they wait for, what failed and is tried again, and how they follow the structure's model, frame and versions.

import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { Ref } from '../../models/scene-types.js';
import { codeMessage } from '../../reporting/codes.js';
import type { StructIssue } from '../../reporting/log.js';
import type { SequenceTrackContext, StructFeatureContext } from '../../spec.js';
import { trackContext } from './band.js';
import type { TrackBehind } from './cells.js';
import type { TrackLayers } from './describe.js';
import type { SequenceState, TrackLeftOut } from './index.js';
import { type DescribedTrack, SecondaryTrack } from './track-secondary.js';
import {
  behindNote,
  NoTracks,
  restoreTracks,
  sameModels,
  saveTracks,
  trackKey,
  type TracksDrawn,
  type TracksSaved,
  versionOf,
} from './track-state.js';

/** How long no frame comes before the tracks are drawn again: past a scrub's or a playing engine's frame. */
const RestMs = 100;

/** The band the tracks are drawn in (the runtime's). */
export interface TrackHost {
  readonly state: SequenceState;
  /** Counts the roots the band was given. */
  shown(): number;
  /** Describes a structure (again). */
  show(ref: Ref): Promise<void>;
  /** Work a settle waits for. */
  wait(work: Promise<unknown>): void;
}

export class TrackRuntime {
  /** The tracks with data, in the band's order: the built-in one, then the extensions'. */
  readonly providers: readonly DescribedTrack[];
  readonly #ctx: StructFeatureContext;
  readonly #host: TrackHost;
  readonly #off: (() => void) | undefined;
  #disposed = false;

  constructor(ctx: StructFeatureContext, host: TrackHost) {
    this.#ctx = ctx;
    this.#host = host;
    this.providers = [SecondaryTrack, ...(ctx.sequenceTracks ?? [])];
    // playing stopped: the tracks behind follow the frame it stopped at
    this.#off = ctx.models.trajectory?.listen(() => {
      const ref = host.state.structure.value;
      if (this.#behind.size && ref) this.#followAtRest(ref);
    });
  }

  dispose() {
    this.#disposed = true;
    this.#off?.();
    this.#endRest();
  }

  /** A track drawn from another model or frame than the structure's now: what it was drawn from. */
  behind(track: string): TrackBehind | undefined {
    return this.#behind.get(track);
  }

  /** Frames came, and it waits for them to rest: a settle source. */
  get resting(): boolean {
    return this.#rest !== undefined;
  }

  /** The description drawn has no track. */
  clear() {
    this.#setDrawn(NoTracks);
    this.#leaves(undefined);
  }

  /** What the tracks in the description were drawn from, kept with it in a step. */
  save(): TracksSaved {
    return saveTracks(this.#drawn);
  }

  restore(saved: TracksSaved) {
    this.#setDrawn(restoreTracks(saved));
  }

  /** A structure gone: one back under its ref (an undo) is asked again. */
  forget(ref: Ref) {
    this.#leaves(ref);
    for (const key of this.#failed.keys()) if (key.startsWith(`${ref}\0`)) this.#failed.delete(key);
  }

  /**
   * The extensions' tracks for a structure (plugin › Sequence › Tracks): a provider that throws, or a track nobody
   * provides, is left out, said once for the structure and its model (`struct.sequence.track-failed`, a warning;
   * EC-123); the band kept.
   */
  layers(ref: Ref): TrackLayers {
    const providers = new Map(this.providers.map((t) => [t.id, t] as const));
    const at = trackContext(this.#ctx, ref);
    const versions = new Map<string, unknown>();
    const coming = new Set<string>();
    this.#setDrawn({ structure: at.data, versions });
    // described now, in this task: what is left out of it told once it is
    this.#left.clear();
    queueMicrotask(() => this.#tellLeft());
    return {
      label: (track) => providers.get(track)?.label,
      readsPositions: (track) => providers.get(track)?.readsPositions,
      coming: (track) => coming.has(track),
      layer: (track) => {
        const p = providers.get(track);
        // a lazy extension's track before its part is in (a session's band, a default track): the part loads, then the
        // band is described again; not a failure
        const owner = p?.owner;
        if (owner && p?.loaded && !p.loaded()) {
          this.#loadOwner(track, owner, ref);
          coming.add(track);
          return undefined;
        }
        const key = trackKey(track, at);
        try {
          if (!p) throw new Error('no part provides it');
          versions.set(track, versionOf(p, at));
          // its data to be read first (a report a session's band needs): read, then the band described again
          if (!this.#failed.has(key) && this.#prepare(p, at, key)) {
            coming.add(track);
            return undefined;
          }
          const layer = p.layer(at);
          // drawn: a later failure is said again
          this.#failed.delete(key);
          return layer;
        } catch (e) {
          this.#fails(track, ref, key, e);
          return undefined;
        }
      },
    };
  }

  /** A track of a structure left out, said once until it draws (`struct.sequence.track-failed`, a warning), with Retry. */
  #fails(track: string, structure: Ref, key: string, e: unknown) {
    const code = 'struct.sequence.track-failed';
    const provider = this.providers.find((t) => t.id === track);
    const issue: StructIssue = {
      code,
      severity: 'warning',
      message: codeMessage(code, {
        track: provider?.label ?? track,
        message: (e as { message?: string } | undefined)?.message ?? String(e),
      }),
      source: track,
      // one no part provides has nothing to try again
      ...(provider ? { action: { label: 'Retry', command: 'sequence.add-track', params: { structure, track } } } : {}),
    };
    // the first why stays: what a track not read then throws says less
    const known = this.#failed.get(key);
    this.#left.set(track, { structure, track, issue: known ?? issue });
    queueMicrotask(() => this.#tellLeft());
    if (known) return;
    this.#failed.set(key, issue);
    this.#ctx.report(issue);
  }

  /** What is left out of the description, by track (plugin › Sequence › Tracks, Left out). */
  readonly #left = new Map<string, TrackLeftOut>();

  #tellLeft() {
    if (!this.#disposed) this.#host.state.leftOut.set([...this.#left.values()]);
  }

  /** The description is of another structure, or of none. */
  #leaves(ref: Ref | undefined) {
    for (const [track, l] of this.#left) if (ref === undefined || l.structure === ref) this.#left.delete(track);
    this.#tellLeft();
  }

  /** The tracks that could not be read or drawn and why, by track, structure and model (`trackKey`). */
  readonly #failed = new Map<string, StructIssue>();

  failed(structure: Ref, track: string): boolean {
    return this.#failed.has(trackKey(track, trackContext(this.#ctx, structure)));
  }

  retry(structure: Ref, track: string) {
    this.#failed.delete(trackKey(track, trackContext(this.#ctx, structure)));
  }

  /** The tracks reading their data (`trackKey`): one read each. */
  readonly #reads = new Set<string>();
  /** The tracks just read: drawn with what they have, never asked to read again by the show their reads ended with. */
  readonly #read = new Set<string>();

  /** Reads what a track draws, when it has something to read: true, and the band shown again once it is in. */
  #prepare(p: DescribedTrack, at: SequenceTrackContext, key: string): boolean {
    if (this.#read.has(key)) return false;
    if (this.#reads.has(key)) return true;
    const reading = p.prepare?.({ ...at, assets: this.#ctx.engine.managers.asset });
    if (!reading) return false;
    this.#reads.add(key);
    const shown = this.#host.shown();
    const done = reading
      .catch((e) => this.#fails(p.id, at.structure, key, e))
      .then(() => {
        this.#reads.delete(key);
        if (this.#disposed || (shown !== this.#host.shown() && this.#host.state.structure.value !== at.structure))
          return;
        this.#read.add(key);
        if (this.#behind.size) {
          // the picture before stays until all of the next is read; a frame that came meanwhile is followed instead
          for (const k of this.#reads) if (k.startsWith(`${at.structure}\0`)) return;
          if (!sameModels(at.data, this.#ctx.models.scene.structureData(at.structure))) {
            this.#read.clear();
            return this.#followAtRest(at.structure);
          }
        }
        try {
          return this.#host.show(at.structure);
        } finally {
          this.#read.clear();
        }
      });
    this.#host.wait(done);
    return true;
  }

  // ---- the tracks follow the structure (plugin › Sequence › Tracks, Following) ----

  /** What the tracks in the description were drawn from. */
  #drawn: TracksDrawn = NoTracks;
  /** The tracks drawn from another model or frame (or other positions) than the structure's now. */
  readonly #behind = new Map<string, TrackBehind>();
  /** The wait for the frames to rest, and the structure it began with. */
  #rest: ReturnType<typeof setTimeout> | undefined;
  #restOf: Structure | undefined;

  #setDrawn(drawn: TracksDrawn) {
    this.#drawn = drawn;
    this.#behind.clear();
    this.#endRest();
  }

  #endRest() {
    clearTimeout(this.#rest);
    this.#rest = undefined;
    this.#restOf = undefined;
  }

  /**
   * The structure as it is now against what the tracks were drawn from: another model or frame (other positions, for a
   * track that reads them) is described once the frames rest; a provider's own change (another charge set, the membrane
   * shown or hidden) at once.
   */
  follow(ref: Ref) {
    const { structure, versions } = this.#drawn;
    if (!versions.size || this.#host.state.source.value !== 'structure') return;
    const at = trackContext(this.#ctx, ref);
    const same = sameModels(structure, at.data);
    let changed = false;
    this.#behind.clear();
    for (const t of this.providers) {
      if (!versions.has(t.id)) continue;
      if (
        (!same && !(structure && at.data && t.sameFor?.(structure, at.data))) ||
        (t.readsPositions && structure !== at.data)
      )
        this.#behind.set(t.id, { structure, note: behindNote(structure, at.data) });
      else if (!Object.is(versionOf(t, at), versions.get(t.id))) changed = true;
    }
    if (this.#behind.size) this.#followAtRest(ref);
    else {
      this.#endRest();
      if (changed) void this.#host.show(ref);
    }
  }

  /**
   * Describes the band again once no frame came for `RestMs` and nothing plays its frames. Why: a description a frame
   * would hold back the playing, and what is behind says so meanwhile (`trackCells`).
   */
  #followAtRest(ref: Ref) {
    const scene = this.#ctx.models.scene;
    const now = scene.structureData(ref);
    const playing = this.#ctx.models.trajectory?.value.playing;
    if (playing !== undefined && (playing === ref || sameModels(scene.structureData(playing), now)))
      return this.#endRest();
    // another structure's update starts no wait over
    if (this.#rest !== undefined && this.#restOf === now) return;
    this.#endRest();
    this.#restOf = now;
    this.#rest = setTimeout(() => {
      this.#endRest();
      if (!this.#disposed && this.#behind.size && this.#host.state.structure.value === ref) this.#again(ref);
    }, RestMs);
  }

  /** The band described again, once what its tracks read of this model is in: the picture before stays meanwhile. */
  #again(ref: Ref) {
    const at = trackContext(this.#ctx, ref);
    let reading = false;
    for (const t of this.providers) {
      const key = trackKey(t.id, at);
      if (!this.#behind.has(t.id) || this.#failed.has(key) || (t.owner && t.loaded && !t.loaded())) continue;
      try {
        reading = this.#prepare(t, at, key) || reading;
      } catch {
        // the description says it
      }
    }
    if (!reading) void this.#host.show(ref);
  }

  /** The lazy parts loading for a track, by owner: one load each; the band shown again when it is in. */
  readonly #owners = new Map<string, Promise<void>>();

  #loadOwner(track: string, owner: string, ref: Ref) {
    if (this.#owners.has(owner)) return;
    const done = this.#ctx.extensions
      .load(owner)
      .then((r) => {
        if (!r.ok) {
          return this.#fails(track, ref, trackKey(track, trackContext(this.#ctx, ref)), r);
        }
        if (!this.#disposed && this.#host.state.structure.value === ref) return this.#host.show(ref);
      })
      .finally(() => {
        this.#owners.delete(owner);
      });
    this.#owners.set(owner, done);
    this.#host.wait(done);
  }
}
