/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The pictures of the lesson the guide builds, each a list of parts. A slide shows its region of this file as it is, so
// what stands on it is what draws the picture beside it.

import { angle, background, color, distance, focus, type Part, show, structure, words } from '@molstar/parts-extension';

// #region protein
const protein = [
  // its fold, and retinoic acid
  show('cartoon', 'polymer', { color: '#a9c6c0' }),
  show('sticks', 'ligand', { carbons: '#e07a1f' }),
];

const first = [
  structure('1cbs', protein),
  background('#fbf8f1'), // the page's paper
];
// #endregion

// #region around
const around = [
  // the fold steps back
  show('cartoon', 'polymer', { color: '#a9c6c0', opacity: 0.25 }),
  show('sticks', 'ligand', { carbons: '#e07a1f' }),
];
// #endregion

// #region pocket
const water = 'resn HOH and resi 309';
const oxygen = 'resn REA and name O1';
const large = { size: 1 }; // read from afar

const pocket = (holds: string) => [
  show('sticks', [holds, water], {
    carbons: '#1f6f78',
  }),
  distance(oxygen, 'resi 134 and name OH', large),
  distance(oxygen, 'resi 132 and name NH2', large),
  focus([holds, water], {
    radius: 0, // the camera alone
    from: [6, 0, 5],
  }),
];

const lesson = pocket('resi 111+132+134');
// #endregion

// #region water
const throughWater = [distance('resn REA and name O2', water, large), distance(water, 'resi 111 and name NH2', large)];
// #endregion

// #region angle
const atWater = [
  angle(
    'resn REA and name O2', // the acid
    water,
    'resi 111 and name NH2',
    { color: '#e07a1f', size: 1 },
  ),
  focus([water, 'resi 111+134'], {
    radius: 0, // the camera alone
    from: [0, 1, 0],
  }),
];
// #endregion

// #region words
const named = [
  words({
    name: 'holders',
    select: 'resi 111+132+134',
    about: 'Holds the acid in place',
  }),
  pocket('holders'),
];
// #endregion

// #region wrong
const wrong = color('orange', 'resn RET');
// #endregion

// #region student
const alsoHolds = [
  show('sticks', 'resi 54 and polymer', {
    carbons: '#1f6f78', // as the others
  }),
  distance('resi 54 and name OG1', water, large),
];
// #endregion

// #region evening
export const evening = [
  background('#101a22'),
  color('#35566b', 'polymer and elem C'),
  color('#ffb84d', 'organic and elem C'),
  color('#7fe0cf', 'resi 54+111+132+134 and elem C'),
];
// #endregion

export interface PictureOf {
  /** What holds the acid, its distances, the camera on it. */
  readonly pocket?: boolean;
  readonly angle?: boolean;
  /** The three residues by a word of the page's own. */
  readonly named?: boolean;
  /** A color for a molecule that is not there. */
  readonly wrong?: boolean;
  /** What else holds the water. */
  readonly also?: boolean;
  readonly look?: 'day' | 'night';
  /** No paper behind it: the page shows through (the guide's cover). */
  readonly bare?: boolean;
}

/** The whole picture of a step. */
export function pictureOf(is: PictureOf): Part {
  if (!is.pocket) return [first, is.look === 'night' && evening, is.bare && background('transparent')];
  const inside = [
    around,
    is.named ? named : lesson,
    is.angle ? atWater : throughWater,
    is.wrong && wrong,
    is.also && alsoHolds,
  ];
  return [structure('1cbs', inside), background('#fbf8f1'), is.look === 'night' && evening];
}
