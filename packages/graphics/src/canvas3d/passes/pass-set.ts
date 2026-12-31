/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Subject } from 'rxjs';
import type { ClipGhostPass } from './clip-ghost.js';
import type { DpoitPass } from './dpoit.js';
import type { IlluminationPass } from './illumination.js';
import type { MultiSamplePass } from './multi-sample.js';
import type { SplatLightPass } from './splat-light.js';
import type { VolumePass } from './volume.js';
import type { WboitPass } from './wboit.js';

/**
 * The optional passes a context draws with, by kind: their classes, imported by the app that composes them (not by
 * the passes: a bundle without one has none of its code). Each absent one falls back as an unsupported one does: the
 * transparency modes to blended, volumes drawn at full resolution, no clip ghost, no
 * light of splats that add theirs, illumination unsupported, multi-sampling not drawn (its props kept)
 */
export interface PassSet {
  readonly wboit?: typeof WboitPass;
  readonly dpoit?: typeof DpoitPass;
  readonly volume?: typeof VolumePass;
  readonly clipGhost?: typeof ClipGhostPass;
  readonly splatLight?: typeof SplatLightPass;
  readonly illumination?: typeof IlluminationPass;
  readonly multiSample?: typeof MultiSamplePass;
}

export type PassKind = keyof PassSet;

export const PassKinds: readonly PassKind[] = [
  'wboit',
  'dpoit',
  'volume',
  'clipGhost',
  'splatLight',
  'illumination',
  'multiSample',
];

/**
 * The passes of a context (`Canvas3DContext.Attribs.passes`), read where drawn, so that a pass added later is drawn
 * from then on and one removed falls back. Added again, a pass is counted (and removed with the last `remove`), as the
 * plugin's registries count; another class of a kind present is an error
 */
export class PassRegistry {
  private readonly set: { -readonly [K in PassKind]?: PassSet[K] } = {};
  private readonly counts = new Map<unknown, number>();
  /** advanced on every change */
  version = 0;
  /** after `add` and `remove` changed what is present */
  readonly changed = new Subject<void>();

  constructor(passes: PassSet = {}) {
    for (const kind of PassKinds) {
      const pass = passes[kind];
      if (!pass) continue;
      (this.set as Record<PassKind, unknown>)[kind] = pass;
      this.counts.set(pass, 1);
    }
  }

  get<K extends PassKind>(kind: K): PassSet[K] {
    return this.set[kind];
  }

  has(kind: PassKind) {
    return this.set[kind] !== undefined;
  }

  /** Why `passes` can't be added: another class of a kind present */
  findConflict(passes: PassSet): string | undefined {
    for (const kind of PassKinds) {
      const pass = passes[kind];
      const present = this.set[kind];
      if (pass && present && present !== pass) return `Canvas pass '${kind}' is already present as a different class.`;
    }
    return undefined;
  }

  /** Adds the passes of `passes`; an error where another class of a kind is present (nothing added) */
  add(passes: PassSet) {
    const conflict = this.findConflict(passes);
    if (conflict) throw new Error(conflict);
    let changed = false;
    for (const kind of PassKinds) {
      const pass = passes[kind];
      if (!pass) continue;
      const count = this.counts.get(pass) ?? 0;
      this.counts.set(pass, count + 1);
      if (count > 0) continue;
      (this.set as Record<PassKind, unknown>)[kind] = pass;
      changed = true;
    }
    if (changed) this.update();
  }

  /** Removes the passes of `passes` once removed as often as added; another class of a kind is left */
  remove(passes: PassSet) {
    let changed = false;
    for (const kind of PassKinds) {
      const pass = passes[kind];
      if (!pass || this.set[kind] !== pass) continue;
      const count = this.counts.get(pass) ?? 1;
      if (count > 1) {
        this.counts.set(pass, count - 1);
        continue;
      }
      this.counts.delete(pass);
      delete this.set[kind];
      changed = true;
    }
    if (changed) this.update();
  }

  private update() {
    this.version += 1;
    this.changed.next();
  }
}
