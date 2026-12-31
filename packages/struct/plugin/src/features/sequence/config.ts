/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `config.sequence` (plugin › Sequence, Configuration): the structure link's size gate, the numbers the band's ruler
// starts with, whether the band waits until it is wanted. The gate's defaults are Seq*'s
// `DefaultSyncLimits` written out (a test holds them equal), so the eager bundle carries none of Seq*.

/** Seq*'s size gate a direction: past `maxRuns` runs or `maxLength` positions, whole chains (`units`) or nothing. */
export interface SequenceSyncLimits {
  readonly maxRuns: number;
  readonly maxLength: number;
  readonly over: 'units' | 'skip';
}

export interface SequenceConfig {
  sequence: {
    /**
     * The numbers the band's ruler counts by to begin with (`sequence.set-numbering`): `label` (the default), the place
     * in the chain's full sequence as the file gives it; `auth`, the author's.
     */
    numbering: 'auth' | 'label';
    /**
     * Show no structure, and load none of Seq*'s code, until the band is wanted (`models.sequence.want`): a page's
     * picture that may never have a sequence beside it. Default false: as a load lands.
     */
    onDemand: boolean;
    /**
     * Name the band's tracks in a column beside them: a page that shows a SeqViewSpec of its own, whose rows are told
     * apart by their names. Default false: a structure's chains are named on the ruler's line.
     */
    trackNames: boolean;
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
      numbering: 'label',
      onDemand: false,
      trackNames: false,
      syncLimits: {
        hover: { maxRuns: 2_000, maxLength: 20_000, over: 'units' },
        select: { maxRuns: 20_000, maxLength: 200_000, over: 'units' },
        residues: 50_000,
      },
    },
  };
}
