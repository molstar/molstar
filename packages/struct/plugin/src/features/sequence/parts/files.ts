/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/**
 * The files a SeqViewSpec's sources may be (plugin › Sequence, Parts): tables (TSV, CSV, JSON), FASTA, alignments, BED,
 * GenBank, bigWig, VCF and the rest Seq* reads. It has no lazy loader: named as it is, it fetches a reader at the first
 * source of its formats.
 */
export { FilesPart } from '@molstar/seq-viewer/parts/files';
