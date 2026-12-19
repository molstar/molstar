/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Codon maps (_spec/resolve.md "Resolve", Maps): a protein on its gene, from exons and a strand, as the runs of its
// coding sequence: fine place `c` (residue `c / 3`) to a nucleotide. On the minus strand the coding sequence starts at
// the highest exon's end and reads downward (EC-15), so an exon junction may split a codon. And the status of a
// residue against the letters of both, through an NCBI genetic code (EC-16).

import { ImplicitLinear, type Linear, type Run, RunsLinear } from './linear.js';

/**
 * The exons as genomic pieces: an exon that ends before it starts crosses the origin of a cyclic gene of `size`
 * positions and is two pieces, `[start, size)` then `[0, end)` (EC-11); without a size it is left out.
 */
function pieces(starts: ArrayLike<number>, ends: ArrayLike<number>, size?: number): [number, number][] {
  const out: [number, number][] = [];
  for (let i = 0; i < Math.min(starts.length, ends.length); i++) {
    if (ends[i] >= starts[i]) out.push([starts[i], ends[i]]);
    else if (size !== undefined) out.push([starts[i], size], [0, ends[i]]);
  }
  return out;
}

/**
 * The runs of a coding sequence: exons in genomic order, `strand` the way the protein runs; on the minus strand from
 * the last piece downward. `size` is a cyclic gene's length, for an exon over its origin.
 */
export function codonRuns(starts: ArrayLike<number>, ends: ArrayLike<number>, strand: '+' | '-', size?: number): Run[] {
  const list = pieces(starts, ends, size);
  if (strand === '-') list.reverse();
  const runs: Run[] = [];
  let c = 0;
  for (const [s, e] of list) {
    const length = e - s;
    if (length <= 0) continue;
    runs.push(strand === '+' ? { from: c, to: s, length, dir: 1 } : { from: c, to: e - 1, length, dir: -1 });
    c += length;
  }
  return runs;
}

/** Whether an exon crosses the origin and no size says where it splits. */
export function hasUnsplitExon(starts: ArrayLike<number>, ends: ArrayLike<number>, size?: number): boolean {
  if (size !== undefined) return false;
  for (let i = 0; i < Math.min(starts.length, ends.length); i++) if (ends[i] < starts[i]) return true;
  return false;
}

/** The cheapest encoding of a codon map's linear part: arithmetic within one piece, else its runs. */
export function codonLinear(
  starts: ArrayLike<number>,
  ends: ArrayLike<number>,
  strand: '+' | '-',
  size?: number,
): Linear {
  const runs = codonRuns(starts, ends, strand, size);
  if (runs.length === 1) {
    const r = runs[0];
    return new ImplicitLinear(r.to, r.dir, 0, r.length);
  }
  return new RunsLinear(runs);
}

/** How many nucleotides the coding sequence has. */
export function codingLength(runs: readonly Run[]): number {
  let n = 0;
  for (const r of runs) n += r.length;
  return n;
}

// ---- translation ----

const Bases = 'TCAG';

/** A genetic code: amino acids of the 64 codons in TCAG order, and the codons it starts at (read as M when first). */
export interface GeneticCode {
  readonly id: number;
  readonly aminoAcids: string;
  readonly starts: string;
}

/**
 * The NCBI genetic codes by id (_spec/resolve.md "Resolve", Genetic codes): every table NCBI's `gc.prt` lists, its amino
 * acids (`ncbieaa`) and starts (`sncbieaa`: `M` a start, `*` a stop, `-` neither) as it writes them. Ids NCBI never
 * assigned (7, 8, 17–20) have none.
 */
export const GeneticCodes: Readonly<Record<number, GeneticCode>> = {
  /** Standard */
  1: {
    id: 1,
    aminoAcids: 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    starts: '---M------**--*----M---------------M----------------------------',
  },
  /** Vertebrate Mitochondrial */
  2: {
    id: 2,
    aminoAcids: 'FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG',
    starts: '----------**--------------------MMMM----------**---M------------',
  },
  /** Yeast Mitochondrial */
  3: {
    id: 3,
    aminoAcids: 'FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    starts: '----------**----------------------MM---------------M------------',
  },
  /** Mold, Protozoan and Coelenterate Mitochondrial; Spiroplasma and other mollicutes */
  4: {
    id: 4,
    aminoAcids: 'FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    starts: '--MM------**-------M------------MMMM---------------M------------',
  },
  /** Invertebrate Mitochondrial */
  5: {
    id: 5,
    aminoAcids: 'FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG',
    starts: '---M------**--------------------MMMM---------------M------------',
  },
  /** Ciliate Nuclear; Dasycladacean Nuclear; Hexamita Nuclear */
  6: {
    id: 6,
    aminoAcids: 'FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    starts: '--------------*--------------------M----------------------------',
  },
  /** Echinoderm Mitochondrial; Flatworm Mitochondrial */
  9: {
    id: 9,
    aminoAcids: 'FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG',
    starts: '----------**-----------------------M---------------M------------',
  },
  /** Euplotid Nuclear */
  10: {
    id: 10,
    aminoAcids: 'FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    starts: '----------**-----------------------M----------------------------',
  },
  /** Bacterial, Archaeal and Plant Plastid */
  11: {
    id: 11,
    aminoAcids: 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    starts: '---M------**--*----M------------MMMM---------------M------------',
  },
  /** Alternative Yeast Nuclear */
  12: {
    id: 12,
    aminoAcids: 'FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    starts: '----------**--*----M---------------M----------------------------',
  },
  /** Ascidian Mitochondrial */
  13: {
    id: 13,
    aminoAcids: 'FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG',
    starts: '---M------**----------------------MM---------------M------------',
  },
  /** Alternative Flatworm Mitochondrial */
  14: {
    id: 14,
    aminoAcids: 'FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG',
    starts: '-----------*-----------------------M----------------------------',
  },
  /** Blepharisma Macronuclear */
  15: {
    id: 15,
    aminoAcids: 'FFLLSSSSYY*QCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    starts: '----------*---*--------------------M----------------------------',
  },
  /** Chlorophycean Mitochondrial */
  16: {
    id: 16,
    aminoAcids: 'FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    starts: '----------*---*--------------------M----------------------------',
  },
  /** Trematode Mitochondrial */
  21: {
    id: 21,
    aminoAcids: 'FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG',
    starts: '----------**-----------------------M---------------M------------',
  },
  /** Scenedesmus obliquus Mitochondrial */
  22: {
    id: 22,
    aminoAcids: 'FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    starts: '------*---*---*--------------------M----------------------------',
  },
  /** Thraustochytrium Mitochondrial */
  23: {
    id: 23,
    aminoAcids: 'FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    starts: '--*-------**--*-----------------M--M---------------M------------',
  },
  /** Rhabdopleuridae Mitochondrial */
  24: {
    id: 24,
    aminoAcids: 'FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG',
    starts: '---M------**-------M---------------M---------------M------------',
  },
  /** Candidate Division SR1 and Gracilibacteria */
  25: {
    id: 25,
    aminoAcids: 'FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    starts: '---M------**-----------------------M---------------M------------',
  },
  /** Pachysolen tannophilus Nuclear */
  26: {
    id: 26,
    aminoAcids: 'FFLLSSSSYY**CC*WLLLAPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    starts: '----------**--*----M---------------M----------------------------',
  },
  /** Karyorelict Nuclear */
  27: {
    id: 27,
    aminoAcids: 'FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    starts: '--------------*--------------------M----------------------------',
  },
  /** Condylostoma Nuclear */
  28: {
    id: 28,
    aminoAcids: 'FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    starts: '----------**--*--------------------M----------------------------',
  },
  /** A ciliate's nuclear code: TAA and TAG tyrosine */
  29: {
    id: 29,
    aminoAcids: 'FFLLSSSSYYYYCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    starts: '--------------*--------------------M----------------------------',
  },
  /** Peritrich Nuclear */
  30: {
    id: 30,
    aminoAcids: 'FFLLSSSSYYEECC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    starts: '--------------*--------------------M----------------------------',
  },
  /** Blastocrithidia Nuclear */
  31: {
    id: 31,
    aminoAcids: 'FFLLSSSSYYEECCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    starts: '----------**-----------------------M----------------------------',
  },
  /** Balanophoraceae Plastid */
  32: {
    id: 32,
    aminoAcids: 'FFLLSSSSYY*WCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG',
    starts: '---M------*---*----M------------MMMM---------------M------------',
  },
  /** Cephalodiscidae Mitochondrial */
  33: {
    id: 33,
    aminoAcids: 'FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG',
    starts: '---M-------*-------M---------------M---------------M------------',
  },
};

/** The code a codon map without a `table` reads with: the standard one. */
export const DefaultGeneticCode = 1;

const Standard = GeneticCodes[DefaultGeneticCode];

/** IUPAC nucleotide codes as the bases they stand for (U as T). */
export const Iupac: Readonly<Record<string, string>> = {
  A: 'A',
  C: 'C',
  G: 'G',
  T: 'T',
  U: 'T',
  R: 'AG',
  Y: 'CT',
  K: 'GT',
  M: 'AC',
  S: 'CG',
  W: 'AT',
  B: 'CGT',
  D: 'AGT',
  H: 'ACT',
  V: 'ACG',
  N: 'ACGT',
};

/** The concrete codons a codon of IUPAC letters stands for (an unknown letter is N). */
function concrete(codon: string): string[] {
  let out = [''];
  for (const b of codon.toUpperCase()) {
    const set = Iupac[b] ?? Iupac.N;
    out = out.flatMap((p) => [...set].map((x) => p + x));
  }
  return out;
}

function codonIndex(c: string): number {
  return Bases.indexOf(c[0]) * 16 + Bases.indexOf(c[1]) * 4 + Bases.indexOf(c[2]);
}

/**
 * The residues a codon pairs with: the amino acids of every concrete codon its IUPAC letters stand for; a stop pairs
 * with nothing, but TGA with Sec (U) and TAG with Pyl (O); the first codon pairs with M when it is a start of the code.
 */
export function residuesOf(codon: string, first: boolean, code: GeneticCode = Standard): Set<string> {
  const out = new Set<string>();
  if (codon.length !== 3) return out;
  for (const c of concrete(codon)) {
    const i = codonIndex(c);
    const aa = code.aminoAcids[i];
    if (aa === '*') {
      if (c === 'TGA') out.add('U');
      if (c === 'TAG') out.add('O');
    } else out.add(aa);
    if (first && code.starts[i] === 'M') out.add('M');
  }
  return out;
}

/** A codon's amino acid in a code: `*` a stop, X when its letters stand for several. */
export function translateCodon(codon: string, code: GeneticCode = Standard): string {
  const all = new Set(concrete(codon).map((c) => code.aminoAcids[codonIndex(c)]));
  return all.size === 1 ? [...all][0] : 'X';
}

/** Whether a residue pairs with its codon: it is one the codon may encode; an unknown residue (X) pairs with any. */
export function codonPairs(residue: string, codon: string, first: boolean, code: GeneticCode = Standard): boolean {
  const r = residue.toUpperCase();
  if (r === 'X') return codon.length === 3;
  return residuesOf(codon, first, code).has(r);
}

const Complement: Readonly<Record<string, string>> = {
  A: 'T',
  C: 'G',
  G: 'C',
  T: 'A',
  U: 'A',
  R: 'Y',
  Y: 'R',
  K: 'M',
  M: 'K',
  S: 'S',
  W: 'W',
  B: 'V',
  V: 'B',
  D: 'H',
  H: 'D',
  N: 'N',
};

/** Complements by character code (ASCII), for DNA and for RNA (A pairs with U): made once, read with no allocation. */
const ComplementCodes = [false, true].map((rna) => {
  const t = new Uint16Array(128);
  for (let i = 0; i < 128; i++) t[i] = i;
  for (const [k, v] of Object.entries(Complement)) {
    const out = rna && v === 'T' ? 'U' : v;
    t[k.charCodeAt(0)] = out.charCodeAt(0);
    t[k.toLowerCase().charCodeAt(0)] = out.toLowerCase().charCodeAt(0);
  }
  return t;
});

/** A nucleotide letter's complement (IUPAC; RNA's A pairs with U), by character code; any other letter as it is. */
export function complementCode(code: number, rna = false): number {
  return code < 128 ? ComplementCodes[rna ? 1 : 0][code] : code;
}

/**
 * The status of each residue of a protein against its gene's letters through a codon map's linear part: `unpaired`
 * where its triplet is not whole, `conflict` where the codon cannot encode it, else `paired`. A minus-strand codon is
 * read on the complement.
 */
export function codonStatus(
  linear: Linear,
  protein: string,
  gene: string,
  code: GeneticCode = Standard,
): ('paired' | 'conflict' | 'unpaired')[] {
  const out: ('paired' | 'conflict' | 'unpaired')[] = [];
  for (let k = 0; k < protein.length; k++) {
    let codon = '';
    for (const r of linear.forward(3 * k, 3 * k + 3))
      for (let i = 0; i < r.length; i++) {
        const b = gene[r.to + r.dir * i]?.toUpperCase() ?? 'N';
        codon += r.dir === 1 ? b : (Complement[b] ?? 'N');
      }
    if (codon.length !== 3) out.push('unpaired');
    else out.push(codonPairs(protein[k], codon, k === 0, code) ? 'paired' : 'conflict');
  }
  return out;
}
