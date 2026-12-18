/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { PCG } from '@molstar/core/data/util/hash-functions';

// The genome formats' files: UCSC hg38's cytobands, TP53's region of Ensembl's GFF3 and GENCODE's GTF, and ClinVar's
// sites file (TP53's pages) with its index recorded as pages (`fixtures/genomes/sources.json`), and files written by the
// generators below (a test compares each with its generator): BED12 genes and variants on small generated chromosomes,
// and a misread BED, GFF3, VCF and GenBank file whose bad lines the runtimes say.

/** UCSC hg38's `cytoBandIdeo.txt.gz`, read from its recording (`cytoBandIdeo.txt.gz.pages.json`). */
export const CytobandsFile = 'fixtures/genomes/cytoBandIdeo.txt.gz';

/** Ensembl GRCh38 release 116's GFF3 cut to TP53's region (chromosome `17`), read from its recording. */
export const EnsemblTp53File = 'fixtures/genomes/Homo_sapiens.GRCh38.116.chr.TP53.gff3.gz';
/** GENCODE v50's GTF cut to TP53's region (`chr17`), read from its recording. */
export const GencodeTp53File = 'fixtures/genomes/gencode.v50.annotation.TP53.gtf.gz';
/** TP53's region in GRCh38 (0-based, end exclusive): the gene and its neighbour WRAP53's start. */
export const Tp53Region: readonly [number, number] = [7_660_000, 7_690_000];

/** NCBI ClinVar's GRCh38 sites of 2024-01-07 (BGZF), read by region from its recording: TP53's pages only. */
export const ClinvarFile = 'fixtures/genomes/clinvar_20240107.vcf.gz';
/** ClinVar's tabix index, named by the source (never `<uri>.tbi`), recorded whole. */
export const ClinvarIndexFile = 'fixtures/genomes/clinvar_20240107.vcf.gz.tbi';

/** The examples' files read from recordings (`<uri>.pages.json`): only these are asked for one. */
export const RecordedFiles: readonly string[] = [
  CytobandsFile,
  EnsemblTp53File,
  GencodeTp53File,
  ClinvarFile,
  ClinvarIndexFile,
];

/** chr17's length in GRCh38 (the cytobands' last band ends there). */
export const Chr17Length = 83_257_441;

/** BED12 genes on `chrG`, generated. */
export const GeneratedBedFile = 'fixtures/genomes/generated-genes.bed';
export const GeneratedSystem = 'chrG';
export const GeneratedLength = 60_000;

/** A BED with lines the runtime leaves out or reads in part, each said. */
export const MisreadBedFile = 'fixtures/genomes/misread.bed';

/** The generated genes: 24 BED12 lines, exons as blocks, a thick CDS, both strands, sorted. */
export function generatedGenesBed(): string {
  const rng = new PCG(17);
  const lines: string[] = ['track name=genes description="Generated BED12 genes"'];
  let at = 500;
  for (let g = 0; g < 24 && at < GeneratedLength - 3000; g++) {
    const length = 800 + Math.floor(rng.float() * 1600);
    const start = at;
    const end = start + length;
    const exons = 1 + Math.floor(rng.float() * 4);
    const step = Math.floor(length / exons);
    const sizes: number[] = [];
    const starts: number[] = [];
    for (let e = 0; e < exons; e++) {
      const s = e * step;
      starts.push(s);
      sizes.push(e === exons - 1 ? length - s : Math.max(60, Math.floor(step * (0.3 + 0.4 * rng.float()))));
    }
    const strand = rng.float() < 0.5 ? '+' : '-';
    const score = Math.floor(rng.float() * 1000);
    lines.push(
      [
        GeneratedSystem,
        start,
        end,
        `gene${g + 1}`,
        score,
        strand,
        start + Math.floor(sizes[0] / 3),
        end - Math.floor(sizes[exons - 1] / 3),
        '0,0,0',
        exons,
        `${sizes.join(',')},`,
        `${starts.join(',')},`,
      ].join('\t'),
    );
    at = end + 200 + Math.floor(rng.float() * 2000);
  }
  return `${lines.join('\n')}\n`;
}

/** A misread BED6: two good lines and one of each fault the runtime says (a line number each). */
export function misreadBed(): string {
  return [
    '# a BED6 with faults',
    'chrG\t100\t900\tgood1\t500\t+',
    'chrG\t1000\t800\tend-before-start\t0\t+',
    'chrG\tten\t2000\tnot-a-number\t0\t-',
    'chrG\t2100\t2600\tbad-strand\t0\t*',
    'chrG\t3000\t3600\tbad-score\thigh\t-',
    'chrG 4000 4800 spaces 10 +',
    'chrG\t5000\t5900\tgood2\t700\t-\textra',
    '',
  ].join('\n');
}

/** A GFF3 with lines the runtime leaves out or reads flat, each said. */
export const MisreadGffFile = 'fixtures/genomes/misread.gff3';

/** A misread GFF3: a gene with two transcripts read, and one of each fault the runtime says (a line number each). */
export function misreadGff(): string {
  const l = (...c: (string | number)[]) => c.join('\t');
  return [
    '##gff-version 3',
    '##sequence-region chrG 1 7000',
    l('chrG', 'gen', 'gene', 101, 2400, '.', '+', '.', 'ID=gene:A;Name=GOOD'),
    l('chrG', 'gen', 'mRNA', 101, 2400, '.', '+', '.', 'ID=tx:A1;Parent=gene:A;Name=GOOD-201'),
    l('chrG', 'gen', 'exon', 101, 400, '.', '+', '.', 'Parent=tx:A1'),
    l('chrG', 'gen', 'exon', 1801, 2400, '.', '+', '.', 'Parent=tx:A1'),
    l('chrG', 'gen', 'CDS', 201, 400, '.', '+', '0', 'Parent=tx:A1'),
    l('chrG', 'gen', 'CDS', 1801, 2200, '.', '+', '2', 'Parent=tx:A1'),
    l('chrG', 'gen', 'gene', 3000, 2800, '.', '+', '.', 'ID=gene:end-before-start'),
    l('chrG', 'gen', 'gene', 'ten', 3500, '.', '-', '.', 'ID=gene:not-a-number'),
    l('chrG', 'gen', 'gene', 3600, 3900),
    l('chrG', 'gen', 'exon', 4001, 4200, '.', '-', '.', 'Parent=tx:nobody'),
    l('chrG', 'gen', 'mRNA', 4501, 5000, '.', '-', '.', 'ID=tx:loop1;Parent=tx:loop2'),
    l('chrG', 'gen', 'mRNA', 4501, 5000, '.', '-', '.', 'ID=tx:loop2;Parent=tx:loop1'),
    l('chrG', 'gen', 'gene', 5501, 6500, '.', '+', '.', 'ID=gene:B;Name=PROKARYOTE-LIKE'),
    l('chrG', 'gen', 'CDS', 5501, 6500, '.', '+', '0', 'ID=cds:B;Parent=gene:B'),
    '',
  ].join('\n');
}

/** Variants on `chrG` (20 kb), generated: SNVs, a few multi-allelic, indels, and two long deletions over SNVs. */
export const GeneratedVcfFile = 'fixtures/genomes/generated-variants.vcf';
export const GeneratedVcfLength = 20_000;

/** The generated variants: a VCF 4.2 with its contig's length, sorted, every category the runtime reads. */
export function generatedVariantsVcf(): string {
  const rng = new PCG(23);
  const base = () => 'ACGT'[Math.floor(rng.float() * 4)];
  const other = (b: string) => 'ACGT'.replace(b, '')[Math.floor(rng.float() * 3)];
  const rows: [number, string][] = [];
  const line = (pos: number, id: string, ref: string, alt: string, info: string) =>
    rows.push([pos, [GeneratedSystem, pos, id, ref, alt, '.', 'PASS', info].join('\t')]);
  for (let pos = 150, k = 1; pos < GeneratedVcfLength - 200; pos += 120 + Math.floor(rng.float() * 500), k++) {
    const r = rng.float();
    const ref = base();
    const af = (x: number) => (Math.floor(x * 1000) / 1000).toFixed(3);
    if (r < 0.6) line(pos, `snv${k}`, ref, other(ref), `AF=${af(rng.float() / 2)}`);
    else if (r < 0.7) {
      const a = other(ref);
      const b = 'ACGT'.replace(ref, '').replace(a, '')[0];
      line(pos, `multi${k}`, ref, `${a},${b}`, `AF=${af(rng.float() / 4)},${af(rng.float() / 4)}`);
    } else if (r < 0.8) line(pos, `ins${k}`, ref, ref + base() + base() + base(), 'AF=0.010');
    else if (r < 0.9) line(pos, `del${k}`, ref + base() + base() + base() + base(), ref, 'AF=0.020');
    else line(pos, `mnv${k}`, ref + base(), other(ref) + base(), 'AF=0.005');
  }
  // two long deletions, each one item across the SNVs it covers: a symbolic one to its END, a sequence-resolved one
  line(4001, 'sv1', 'N', '<DEL>', 'SVTYPE=DEL;END=9000;AF=0.100');
  let long = '';
  for (let i = 0; i < 600; i++) long += base();
  line(12_001, 'sv2', long, long[0], 'AF=0.050');
  rows.sort((a, b) => a[0] - b[0]);
  return `${[
    '##fileformat=VCFv4.2',
    `##contig=<ID=${GeneratedSystem},length=${GeneratedVcfLength}>`,
    '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">',
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of the structural variant">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End of the variant">',
    '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',
    ...rows.map((r) => r[1]),
  ].join('\n')}\n`;
}

/** Genotypes of 40 samples on `chrG` (20 kb), generated: a matrix's file, read whole. */
export const GeneratedGenotypesFile = 'fixtures/genomes/generated-genotypes.vcf';
/** The samples of the generated genotypes, and those of them that carry the long deletion. */
export const GenotypeSampleCount = 40;
export const LongDeletionCarriers: readonly number[] = [2, 3, 4, 10, 11, 26];
/** The long deletion's extent (0-based, end exclusive): `<DEL>` from 6,001 to its `END`, 11,000. */
export const LongDeletionExtent: readonly [number, number] = [6000, 11_000];

/**
 * The generated genotypes: SNVs every 150 to 450 positions (a few multi-allelic) and one long deletion over them, each
 * with `GT` and `DS` for 40 samples: diploid calls drawn from the allele's frequency (phased now and then), the last
 * eight samples haploid (a male's chrX), and calls partly made or missing at times (EC-220 to EC-222).
 */
export function generatedGenotypesVcf(): string {
  const rng = new PCG(29);
  const S = GenotypeSampleCount;
  const base = () => 'ACGT'[Math.floor(rng.float() * 4)];
  const other = (b: string) => 'ACGT'.replace(b, '')[Math.floor(rng.float() * 3)];
  const rows: [number, string][] = [];
  const call = (s: number, af: number, alts: number) => {
    const r = rng.float();
    if (r < 0.03) return s >= S - 8 ? '.' : './.';
    const allele = () => (rng.float() < af ? 1 + Math.floor(rng.float() * alts) : 0);
    if (s >= S - 8) return `${allele()}`;
    if (r < 0.05) return `./${allele()}`;
    return `${allele()}${rng.float() < 0.3 ? '|' : '/'}${allele()}`;
  };
  const dosage = (gt: string, alts: number) =>
    Array.from({ length: alts }, (_, k) =>
      gt.includes('.')
        ? '.'
        : gt
            .split(/[/|]/)
            .filter((a) => a === `${k + 1}`)
            .length.toFixed(1),
    ).join(',');
  for (let pos = 120, k = 1; pos < GeneratedVcfLength - 200; pos += 150 + Math.floor(rng.float() * 300), k++) {
    const ref = base();
    const alts = rng.float() < 0.1 ? 2 : 1;
    const a = other(ref);
    const alt = alts === 2 ? `${a},${'ACGT'.replace(ref, '').replace(a, '')[0]}` : a;
    const af = 0.05 + rng.float() * 0.5;
    const cols: string[] = [];
    for (let s = 0; s < S; s++) {
      const gt = call(s, af, alts);
      cols.push(`${gt}:${dosage(gt, alts)}`);
    }
    rows.push([pos, [GeneratedSystem, pos, `rs${k}`, ref, alt, '.', 'PASS', '.', 'GT:DS', ...cols].join('\t')]);
  }
  const del = Array.from({ length: S }, (_, s) =>
    LongDeletionCarriers.includes(s) ? (s === LongDeletionCarriers[0] ? '1/1:2.0' : '0/1:1.0') : '0/0:0.0',
  );
  const [ds, de] = LongDeletionExtent;
  rows.push([
    ds + 1,
    [GeneratedSystem, ds + 1, 'sv1', 'N', '<DEL>', '.', 'PASS', `SVTYPE=DEL;END=${de}`, 'GT:DS', ...del].join('\t'),
  ]);
  rows.sort((x, y) => x[0] - y[0]);
  const names = Array.from({ length: S }, (_, s) => `S${String(s + 1).padStart(2, '0')}`);
  return `${[
    '##fileformat=VCFv4.2',
    `##contig=<ID=${GeneratedSystem},length=${GeneratedVcfLength}>`,
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of the structural variant">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End of the variant">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=DS,Number=A,Type=Float,Description="Dosage of each ALT allele">',
    `#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t${names.join('\t')}`,
    ...rows.map((r) => r[1]),
  ].join('\n')}\n`;
}

/** A VCF with lines the runtime leaves out or reads in part, each said. */
export const MisreadVcfFile = 'fixtures/genomes/misread.vcf';

/** A misread VCF: good lines and one of each fault the runtime says (a line number each). */
export function misreadVcf(): string {
  const l = (...c: (string | number)[]) => c.join('\t');
  return [
    '##fileformat=VCFv4.2',
    '##contig=<ID=chrG,length=7000>',
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">',
    '##INFO=<ID=BROKEN>',
    '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO',
    l('chrG', 500, 'good1', 'A', 'G', 50, 'PASS', 'DP=20'),
    l('chrG', 'ten', 'not-a-number', 'A', 'G', 50, 'PASS', 'DP=20'),
    l('chrG', 1500, 'no-ref', '', 'G', 50, 'PASS', 'DP=20'),
    l('chrG', 2000, 'short-line', 'A'),
    l('chrG', 2500, 'bad-depth', 'C', 'T', 'high', 'PASS', 'DP=many;XX=1'),
    l('chrG', 3000, 'star', 'G', 'C,*', 30, 'PASS', 'DP=8'),
    l('chrG', 6990, 'past-end', 'ACGTACGTACGTACGTACGT', 'A', 40, 'PASS', 'DP=5'),
    l('chrG', 7500, 'outside', 'A', 'T', 40, 'PASS', 'DP=5'),
    l('chrG', 5000, 'good2', 'T', 'TA', 60, 'PASS', 'DP=30'),
    '',
  ].join('\n');
}

/** A GenBank file with features the runtime leaves out or reads in part, each said. */
export const MisreadGenbankFile = 'fixtures/genomes/misread.gb';
export const MisreadGenbankSystem = 'misread';

/**
 * A misread GenBank file: a record whose good features are read and one of each fault the runtime says (a line number
 * each), more letters than its LOCUS says, a CONTIG record not read, and a last record cut short (no `//`).
 */
export function misreadGenbank(): string {
  const rng = new PCG(29);
  let letters = '';
  for (let i = 0; i < 1260; i++) letters += 'acgt'[Math.floor(rng.float() * 4)];
  const origin: string[] = [];
  for (let at = 0; at < letters.length; at += 60) {
    const blocks: string[] = [];
    for (let k = at; k < at + 60; k += 10) blocks.push(letters.slice(k, k + 10));
    origin.push(`${String(at + 1).padStart(9)} ${blocks.join(' ')}`);
  }
  const f = (key: string, location: string, ...qualifiers: string[]) => [
    `     ${key.padEnd(16)}${location}`,
    ...qualifiers.map((q) => `                     /${q}`),
  ];
  return [
    `LOCUS       ${MisreadGenbankSystem}                 1200 bp    DNA     linear   SYN 22-NOV-2026`,
    'DEFINITION  A misread GenBank record (generated).',
    'ACCESSION   MR000001',
    'VERSION     MR000001.1',
    'KEYWORDS    .',
    'SOURCE      synthetic construct',
    '  ORGANISM  synthetic construct',
    '            other sequences; artificial sequences.',
    'REFERENCE   1  (bases 1 to 1200)',
    '  TITLE     Generated',
    'FEATURES             Location/Qualifiers',
    ...f('gene', '101..400', 'gene="good"'),
    ...f('CDS', 'join(101..200,301..400)', 'gene="good"', 'product="a protein"', 'translation="MK1V"'),
    ...f('gene', 'J00194.1:100..202', 'gene="remote"'),
    ...f('misc_feature', '450^451', 'label="site between bases"'),
    ...f('gene', '1100..1300', 'gene="past the end"'),
    ...f('gene', 'join(500..600', 'gene="malformed"'),
    ...f('misc_feature', '700.710', 'label="approximate"'),
    ...f('repeat_region', '<900..>1000', 'label="partial"'),
    'ORIGIN',
    ...origin,
    '//',
    'LOCUS       assembly               50000 bp    DNA     linear   CON 22-NOV-2026',
    'DEFINITION  An assembly of other records.',
    'CONTIG      join(AB000001.1:1..25000,gap(100),AB000002.1:1..24900)',
    '//',
    'LOCUS       cut                       60 bp    DNA     linear   SYN 22-NOV-2026',
    'ORIGIN',
    `        1 ${letters.slice(0, 10)}`,
    '',
  ].join('\n');
}
