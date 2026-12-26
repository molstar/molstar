/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import {
  angle,
  background,
  distance,
  focus,
  label,
  MolScriptBuilder as MS,
  type Part,
  show,
  structure,
} from '@molstar/parts-extension';

/** The atoms that hold the zinc in chain B, in the paper's numbers. */
const holds = [
  { chain: 'B', residue: 176, atom: 'SG' },
  { chain: 'B', residue: 179, atom: 'ND1' },
  { chain: 'B', residue: 238, atom: 'SG' },
  { chain: 'B', residue: 242, atom: 'SG' },
];
const zinc = { chain: 'B', name: 'ZN' };
const residues = holds.map(({ chain, residue }) => ({ chain, residue }));
/** The camera alone, for the lesson draws what is there itself; from this side none of the four hides another. */
const look = focus([zinc, ...residues], { radius: 0, from: [0, 0.95, -0.3] });

const protein = (opacity: number, size_factor: number) => [
  show('cartoon', 'nucleic', { color: '#c9b79c', opacity }),
  show('cartoon', 'protein', { color: '#8fa9bd', opacity }),
  show('spacefill', { name: 'ZN' }, { color: '#7b5ea7', size_factor }),
];
const site = [
  protein(0.35, 0.25),
  show('sticks', residues, { carbons: '#8fa9bd' }),
  label({ each: 'residue' }, residues, { size: 0.7 }),
];

// The letters one p53 reads: the nucleotides whose base is within 4 Å of it. A base is a ring, the backbone has none
// that is aromatic; no text has a word for rings, so this place is in MolQL.
const { generator, filter, modifier } = MS.struct;
const dna = generator.atomGroups({
  'entity-test': MS.core.rel.eq([MS.ammp('entitySubtype'), 'polydeoxyribonucleotide']),
});
const p53 = generator.atomGroups({ 'chain-test': MS.core.rel.eq([MS.ammp('auth_asym_id'), 'B']) });
const bases = generator.queryInSelection({ 0: dna, query: generator.rings({ 'only-aromatic': true }) });
const read = modifier.wholeResidues([filter.within({ 0: bases, target: p53, 'max-radius': 4 })]);

/** What of the protein reads them, the other way round: its residues with an atom as near to one of those bases. */
const reads = modifier.wholeResidues([filter.within({ 0: p53, target: bases, 'max-radius': 4 })]);

/** The lesson's pictures, a step each. */
const Steps = {
  dna: [protein(1, 1), focus('all', { from: [0, 0, 1] })],
  letters: [
    protein(0.35, 0.25),
    show('sticks', read, { carbons: '#b3541e' }),
    show('sticks', reads, { carbons: '#8fa9bd' }),
    label({ each: 'residue' }, reads, { size: 1 }),
    // (from here the two residues lie free between the bases)
    focus([read, reads], { radius: 0, from: [-1, 1, 0.4] }),
  ],
  zinc: [site, holds.map((atom) => distance(zinc, atom, { color: '#7b5ea7' })), look],
  shape: [site, angle(holds[0], zinc, holds[3], { color: '#b3541e' }), look],
};
export type Step = keyof typeof Steps;

export const lesson = (step: Step): Part[] => [structure('1tup', Steps[step]), background('#faf8f4')];
