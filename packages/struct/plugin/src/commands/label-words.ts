/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Struct*'s words in labels (plugin › Commands, Label words): the structure domain's initialisms and spellings, added
// to ui's label rule (`nameToLabel`, ui's styles §2) for every form, params row and command sentence.

import { addLabelWords, type LabelWords } from '@molstar/ui/forms/labels';

export const StructLabelWords = {
  // file formats and methods; the measures; the molecule types (secondary structure's color keys)
  initialisms: ['pdb', 'cif', 'nmr', 'em', 'rmsd', 'sasa', 'dna', 'rna'],
  spelled: {
    pdbe: 'PDBe',
    // a 3-10 helix (secondary structure's `threeTenHelix`), as a structural biologist writes it
    threeten: '3-10',
  },
} as const satisfies LabelWords;

/**
 * Adds Struct*'s words to ui's labels (plugin › Commands, Label words): the plugin before its commands are made, the
 * viewer at its start, the Struct* stories' preview (a mock draws without a plugin; a test's plugin registers them
 * itself). Again is a no-op.
 */
export function addStructLabelWords(): void {
  addLabelWords(StructLabelWords);
}
