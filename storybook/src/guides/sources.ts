/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the lesson and the guide state is from here, or measured in the structure's file.

export interface Source {
  /** As the lesson cites it. */
  readonly short: string;
  readonly title: string;
  readonly where: string;
  readonly url: string;
  readonly says: string;
}

export const Sources = {
  structure: {
    short: 'Kleywegt et al. 1994',
    title:
      'Crystal structures of cellular retinoic acid binding proteins I and II in complex with all-trans-retinoic acid and a synthetic retinoid',
    where: 'Structure 2, 1241–1258; the structure is PDB 1CBS',
    url: 'https://doi.org/10.1016/S0969-2126(94)00125-1',
    says: 'Arg 132, Tyr 134 and Arg 111 hold the acid; the edge of its ring can be reached from outside',
  },
  signal: {
    short: 'Al Tanoury et al. 2013',
    title: 'Vitamin A and retinoid signaling: genomic and nongenomic effects',
    where: 'Journal of Lipid Research 54, 1761–1775',
    url: 'https://doi.org/10.1194/jlr.R030833',
    says: 'Vitamin A acts mainly through retinoic acid, which regulates genes',
  },
  carrier: {
    short: 'Vaezeslami et al. 2006',
    title:
      'The structure of apo-wild-type cellular retinoic acid binding protein II at 1.4 Å and its relationship to ligand binding and nuclear translocation',
    where: 'Journal of Molecular Biology 363, 687–701',
    url: 'https://doi.org/10.1016/j.jmb.2006.08.059',
    says: 'The protein keeps the acid dissolved and brings it to the nucleus',
  },
  waters: {
    short: 'Vaezeslami et al. 2008',
    title:
      'Structural analysis of site-directed mutants of cellular retinoic acid-binding protein II addresses the relationship between structural integrity and ligand binding',
    where: 'Acta Crystallographica D 64, 1228–1239',
    url: 'https://doi.org/10.1107/S0907444908032216',
    says: 'A chain of waters runs from Arg 111 to the entrance and keeps the protein firm',
  },
  numbers: {
    short: 'Tomlinson et al. 2021',
    title:
      'Structure–functional relationship of cellular retinoic acid-binding proteins I and II interacting with natural and synthetic ligands',
    where: 'Acta Crystallographica D 77',
    url: 'https://pmc.ncbi.nlm.nih.gov/articles/PMC7869897/',
    says: 'The same three residues, numbered 112, 133 and 135; a water bridges to the first',
  },
  file: {
    short: 'PDB 1CBS',
    title: 'The structure’s file',
    where: 'Protein Data Bank',
    url: 'https://www.rcsb.org/structure/1CBS',
    says: 'Every distance in the lesson is measured in it',
  },
  uniprot: {
    short: 'UniProt P29373',
    title: 'Cellular retinoic acid-binding protein 2, human',
    where: 'UniProt',
    url: 'https://www.uniprot.org/uniprotkb/P29373/entry',
    says: 'The sequence starts one residue earlier, with Met 1',
  },
} as const satisfies Record<string, Source>;

export type SourceId = keyof typeof Sources;
