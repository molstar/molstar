/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The numbers of the talk, each with where it is from: to change a chart, change its rows.

// #region survival
// Björkholm et al. 2011: 3,173 patients in Sweden,
// % alive after five years, for their age
export const Survival = [
  { years: '1973–79', alive: 21 },
  { years: '1980–86', alive: 23 },
  { years: '1987–93', alive: 37 },
  { years: '1994–2000', alive: 54 },
  { years: '2001–08', alive: 80, now: true },
];
// #endregion

/** How much ponatinib halves the growth of cells with each mutant, nM (O'Hare et al. 2009, table 2). */
export const Potency = [
  { name: 'no mutation', nM: 0.5 },
  { name: 'F317L', nM: 1.1 },
  { name: 'H396P', nM: 1.1 },
  { name: 'M351T', nM: 1.5 },
  { name: 'T315A', nM: 1.6 },
  { name: 'M244V', nM: 2.2 },
  { name: 'Q252H', nM: 2.2 },
  { name: 'Y253F', nM: 2.8 },
  { name: 'G250E', nM: 4.1 },
  { name: 'Y253H', nM: 6.2 },
  { name: 'F317V', nM: 10 },
  { name: 'F359V', nM: 10 },
  { name: 'T315I', nM: 11 },
  { name: 'E255K', nM: 14 },
  { name: 'E255V', nM: 36 },
  { name: 'no BCR-ABL', nM: 1713, other: true },
].map((row) => ({ ...row, residue: Number(/^[A-Z](\d+)[A-Z]$/.exec(row.name)?.[1]) || undefined }));

/** Human chromosomes 9 and 22, and where they break: in ABL1 and in BCR (GRCh38, millions of letters). */
export const Swap = { nine: { length: 138.4, at: 130.8 }, twentyTwo: { length: 50.8, at: 23.2 } };
