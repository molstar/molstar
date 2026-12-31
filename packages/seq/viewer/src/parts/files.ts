/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { FormatRuntime } from '@molstar/seq-core/data';
import { builtInPart } from './part.js';

const reader = (name: string, formats: readonly string[], load: () => Promise<FormatRuntime>) => ({
  kind: 'format-runtime' as const,
  runtime: { name, formats, open: async (source, ctx) => (await load()).open(source, ctx) } satisfies FormatRuntime,
});

/**
 * Every file format Seq* reads past its own, each reader fetched when a source is first one of its formats. The names
 * are here from the start, for a viewer's formats are set as it is made. GFF3 is read as records, as in the default
 * viewer's spec, so a SeqViewSpec draws the same in both.
 */
export const FilesPart = /* @__PURE__ */ builtInPart('files', [
  reader(
    'records',
    ['tsv', 'csv', 'json', 'msgpack', 'gff3'],
    async () => (await import('@molstar/seq-core/data/records')).RecordsRuntime,
  ),
  reader('fasta', ['fasta'], async () => (await import('@molstar/seq-core/data/fasta')).FastaRuntime),
  reader(
    'alignment-file',
    ['aligned-fasta', 'stockholm'],
    async () => (await import('@molstar/seq-core/data/alignment-readers')).AlignmentFileRuntime,
  ),
  reader(
    'alignment',
    ['alignment'],
    async () => (await import('@molstar/seq-core/data/alignment-source')).AlignmentRuntime,
  ),
  reader(
    'bed',
    ['bed', 'bedgraph', 'bedpe', 'chrom-sizes'],
    async () => (await import('@molstar/seq-core/runtimes/bed')).BedRuntime,
  ),
  reader('gff', ['gtf'], async () => (await import('@molstar/seq-core/runtimes/gff')).GffRuntime),
  reader('genbank', ['genbank'], async () => (await import('@molstar/seq-core/runtimes/genbank')).GenbankRuntime),
  reader('bigwig', ['bigwig'], async () => (await import('@molstar/seq-core/runtimes/bigwig')).BigWigRuntime),
  reader('vcf', ['vcf'], async () => (await import('@molstar/seq-core/runtimes/vcf')).VcfRuntime),
  reader('mmcif', ['mmcif'], async () => (await import('@molstar/seq-core/runtimes/mmcif')).MmcifRuntime),
]);
