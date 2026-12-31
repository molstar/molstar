/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/** What `focus.set` takes for a place: residues as the paper numbers them, an atom by its name. */
type Place = string;

export interface Task {
  /** The entry of the PDB. */
  readonly entry: string;
  readonly title: string;
  readonly about: string;
  readonly question: string;
  readonly hint: string;
  /** Where the answer is seen, and what is measured there. */
  readonly look: Place;
  readonly distances?: readonly (readonly [Place, Place])[];
  readonly answer: string;
}

// (each answer measured in the entry's own coordinates)
export const Tasks: readonly Task[] = [
  {
    entry: '1hew',
    title: 'An enzyme and its sugar',
    about: 'Lysozyme from egg white opens the walls of bacteria. Here it holds three sugars of such a wall.',
    question: 'Two flat amino acids stand side by side at the first sugar. Which are they?',
    hint: 'Click a sugar: what is around it appears. Point at an amino acid to read its name.',
    look: 'B:1',
    answer: 'The tryptophans 62 and 63. Each has a hydrogen bond to the sugar, 2.9 Å long.',
  },
  {
    entry: '2dn1',
    title: 'How blood holds oxygen',
    about: 'Hemoglobin, with oxygen bound. In every chain an iron atom sits in the middle of a flat heme.',
    question: 'The iron has oxygen on one side and a histidine on the other. Which is nearer to it?',
    hint: 'Open Selection, then Measure and label, choose Distance, and click the two atoms.',
    look: 'A (ASM-1):143',
    distances: [
      ['A (ASM-1):142.FE', 'A (ASM-1):143.O1'],
      ['A (ASM-1):142.FE', 'A (ASM-1):87.NE2'],
    ],
    answer: 'The oxygen: 1.8 Å from the iron. Histidine 87 is 2.1 Å away.',
  },
  {
    entry: '1tup',
    title: 'Reading DNA',
    about: 'p53 stops a damaged cell from dividing. It finds its genes by touching the bases of the DNA.',
    question: 'One amino acid of chain B holds a guanine with two bonds at once. Which?',
    hint: 'Follow chain B into the wide groove of the DNA, and click what reaches furthest in.',
    look: 'B:280',
    distances: [
      ['B:280.NH1', 'E:1013.O6'],
      ['B:280.NH2', 'E:1013.N7'],
    ],
    answer: 'Arginine 280. Both of its bonds to guanine 1013 are 2.8 Å long. In many tumors this arginine is changed.',
  },
];
