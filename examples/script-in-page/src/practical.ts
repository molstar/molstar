/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/** What the students begin with: the commands of the course's PyMOL years, as they were. */
export const Begin = `load 1cbs.bcif
as cartoon, polymer
color lightblue, polymer
show sticks, resn REA
color orange, resn REA
hide everything, solvent
zoom resn REA, 8`;

/** The exercises' commands, each written under what is there. */
export const Exercises: Readonly<Record<string, string>> = {
  pocket: `select pocket, byres (polymer within 4 of resn REA)
show sticks, pocket
color marine, pocket
deselect`,
  acid: `show sticks, resi 111+132+134
color red, resi 111+132+134`,
};

/** What the page itself asks of the picture. */
export const Count = 'count_atoms (byres (polymer within 4 of resn REA)) and name CA';
