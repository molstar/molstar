/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { AddedWord } from '@molstar/struct-plugin';

/** Kyte and Doolittle's hydropathy of the amino acids: above 0 they avoid water. */
const Hydropathy: Readonly<Record<string, number>> = {
  ...{ ILE: 4.5, VAL: 4.2, LEU: 3.8, PHE: 2.8, CYS: 2.5, MET: 1.9, ALA: 1.8, GLY: -0.4, THR: -0.7, SER: -0.8 },
  ...{ TRP: -0.9, TYR: -1.3, PRO: -1.6, HIS: -3.2, GLU: -3.5, GLN: -3.5, ASP: -3.5, ASN: -3.5, LYS: -3.9, ARG: -4.5 },
};

/** The page's own words, for every selection and command its readers type. */
export const Words: AddedWord[] = [
  // a selection by a name
  {
    name: 'pocket',
    about: 'Residues within 5 Å of the retinoic acid',
    select: 'byres (polymer within 5 of organic)',
  },
  // a value for some residues, a row each
  {
    name: 'role',
    about: 'What a residue does: anchor (holds the acid group) or lid (the helices over the pocket)',
    values: [
      ...[111, 132, 134].map((residue) => ({ chain: 'A', residue, value: 'anchor' })),
      ...Array.from({ length: 22 }, (_, i) => ({ chain: 'A', residue: 15 + i, value: 'lid' })),
    ],
  },
  // a value for every residue, by a function
  {
    name: 'hydropathy',
    about: 'Kyte-Doolittle hydropathy, -4.5 to 4.5',
    value: (residue) => Hydropathy[residue.label_comp_id],
  },
  // a command
  {
    name: 'pocketview',
    about: 'Sticks around a selection, and a closer look',
    args: { around: 'selection', radius: 5 },
    run: 'show sticks, byres (polymer within $radius of $around); zoom $around',
  },
  // a command as a function: `plugin` runs others, in the same undo step
  {
    name: 'paint',
    about: 'Colors a selection and says how much it was',
    args: { what: 'selection', color: 'color' },
    async run({ what, color }, plugin) {
      await plugin.commands.run('representation.color', { target: what, color });
      return `Painted ${plugin.targets.resolve(what).count.residues} residues`;
    },
  },
];
