/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The files part (`parts/files.ts`): the names it has from the start are those of the readers it fetches.

import { expect, it } from 'vitest';
import { AlignmentFileRuntime } from '@molstar/seq-core/data/alignment-readers';
import { AlignmentRuntime } from '@molstar/seq-core/data/alignment-source';
import { FastaRuntime } from '@molstar/seq-core/data/fasta';
import { RecordsRuntime } from '@molstar/seq-core/data/records';
import { BedRuntime } from '@molstar/seq-core/runtimes/bed';
import { BigWigRuntime } from '@molstar/seq-core/runtimes/bigwig';
import { GenbankRuntime } from '@molstar/seq-core/runtimes/genbank';
import { GffRuntime } from '@molstar/seq-core/runtimes/gff';
import { MmcifRuntime } from '@molstar/seq-core/runtimes/mmcif';
import { VcfRuntime } from '@molstar/seq-core/runtimes/vcf';
import { FilesPart } from '../parts/files.js';

it('names every format of its readers, once', () => {
  const readers = [
    RecordsRuntime,
    FastaRuntime,
    AlignmentFileRuntime,
    AlignmentRuntime,
    BedRuntime,
    GffRuntime,
    GenbankRuntime,
    BigWigRuntime,
    VcfRuntime,
    MmcifRuntime,
  ];
  const named = FilesPart.registry.flatMap((e) => (e.kind === 'format-runtime' ? e.runtime.formats : []));
  expect([...named].sort()).toEqual([...new Set(readers.flatMap((r) => r.formats))].sort());
});
