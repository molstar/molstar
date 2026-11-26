/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `config.sequence` (plugin › Sequence, Configuration): the structure link's size gate. The defaults are Seq*'s
// `DefaultSyncLimits` written out (a test holds them equal), so the eager bundle carries none of Seq*.

/** Seq*'s size gate a direction: past `maxRuns` runs or `maxLength` positions, whole chains (`units`) or nothing. */
export interface SequenceSyncLimits {
  readonly maxRuns: number;
  readonly maxLength: number;
  readonly over: 'units' | 'skip';
}

export interface SequenceConfig {
  sequence: {
    syncLimits: {
      /** Seq*'s hover gate: 2,000 runs, 20,000 positions, whole chains past it. */
      hover: SequenceSyncLimits;
      /** Seq*'s selection gate: 20,000 runs, 200,000 positions, whole chains past it. */
      select: SequenceSyncLimits;
      /** 50,000: a structure with more polymer residues links whole chains only ("whole chains"). */
      residues: number;
    };
  };
}

export function SequenceConfigDefaults(): SequenceConfig {
  return {
    sequence: {
      syncLimits: {
        hover: { maxRuns: 2_000, maxLength: 20_000, over: 'units' },
        select: { maxRuns: 20_000, maxLength: 200_000, over: 'units' },
        residues: 50_000,
      },
    },
  };
}
