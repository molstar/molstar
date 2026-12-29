/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Paul Pillot <paul.pillot@tandemai.com>
 */

import { MolScriptBuilder as B } from '../../language/builder.js';
import type { Expression } from '../../language/expression.js';

// ChimeraX's built-in classifications, by its documentation ("Command-Line Target Specification"), in MolQL.

const atoms = B.struct.generator.atomGroups;
const { and, or, not } = B.core.logic;
const eq = (a: unknown, b: unknown) => B.core.rel.eq([a as never, b as never]);
const has = (values: readonly unknown[], of: unknown) =>
  B.core.set.has([B.core.type.set(values as never), of as never]);
const merge = (...of: Expression[]) => B.struct.combinator.merge(of);
const without = (a: Expression, by: Expression) => B.struct.modifier.exceptBy({ 0: a, by });

const entityType = B.ammp('entityType');
const isPolymer = eq(entityType, 'polymer');
const subtype = B.ammp('entitySubtype');
const Protein = has(['polypeptide(L)', 'polypeptide(D)', 'cyclic-pseudo-peptide'], subtype);
const Nucleic = has(
  [
    'polydeoxyribonucleotide',
    'polyribonucleotide',
    'polydeoxyribonucleotide/polyribonucleotide hybrid',
    'peptide nucleic acid',
  ],
  subtype,
);
const protein = () => atoms({ 'entity-test': Protein });
const nucleic = () => atoms({ 'entity-test': Nucleic });

// --- parts of a chain ------------------------------------------------------------------------------------------------

const named = (names: string) =>
  has(
    names.split(' ').map((n) => B.atomName(n)),
    B.ammp('label_atom_id'),
  );
const Sugar = "C1' C2' O2' C3' O3' C4' O4' C5' O5'";
const Main = { protein: 'N CA C O OXT', nucleic: `P OP1 OP2 OP3 ${Sugar}` };
const isH = eq(B.acp('atomicNumber'), 1);

/** The atoms, and the hydrogens bonded to one of them. */
const withHydrogens = (heavy: Expression) =>
  merge(
    heavy,
    B.struct.filter.isConnectedTo({
      0: atoms({ 'entity-test': isPolymer, 'atom-test': isH }),
      target: heavy,
      disjunct: true,
    }),
  );
const part = (p: string, n: string) =>
  merge(
    atoms({ 'entity-test': Protein, 'atom-test': named(p) }),
    atoms({ 'entity-test': Nucleic, 'atom-test': named(n) }),
  );
const mainchain = () => withHydrogens(part(Main.protein, Main.nucleic));
const sideonly = () => without(merge(protein(), nucleic()), mainchain());
const ribose = () => withHydrogens(atoms({ 'entity-test': Nucleic, 'atom-test': named(Sugar) }));

// --- solvent, ions, ligand and main share out the atoms --------------------------------------------------------------

const solvent = () => atoms({ 'entity-test': eq(entityType, 'water') });
/** One residue each. */
const residues = (tests: object) => atoms({ ...tests, 'group-by': B.ammp('residueKey') });
const ions = () =>
  B.struct.filter.pick({
    0: residues({
      'entity-test': not([has(['polymer', 'water'], entityType)]),
      'atom-test': not([has(['HE', 'NE', 'AR', 'KR', 'XE', 'RN'].map(B.es), B.acp('elementSymbol'))]),
    }),
    test: eq(B.struct.atomSet.atomCount(), 1),
  });
/** Chains of fewer than ten residues. */
const short = () =>
  B.struct.filter.pick({
    0: atoms({ 'entity-test': isPolymer, 'group-by': B.ammp('chainKey') }),
    test: B.core.rel.lt([B.struct.atomSet.countQuery([residues({})]), 10]),
  });
const main = () => without(atoms({ 'entity-test': isPolymer }), short());
const ligand = () => without(atoms({ 'entity-test': not([eq(entityType, 'water')]) }), merge(ions(), main()));

// --- secondary structure ---------------------------------------------------------------------------------------------

/** Has one of the secondary structures (`flags.hasAny` of none asks for any of them). */
export const hasSS = (...flags: string[]): Expression =>
  B.core.flags.hasAny([B.ammp('secondaryStructureFlags'), B.struct.type.secondaryStructureFlags(flags)]);

/** What each word selects. */
export const Classes: Readonly<Record<string, () => Expression>> = {
  all: () => B.struct.generator.all(),
  protein,
  peptide: protein,
  nucleic,
  'nucleic-acid': nucleic,
  backbone: mainchain,
  mainchain,
  'min-backbone': () => part('N CA C', "O5' C5' C4' C3' O3' P"),
  sideonly,
  sidechain: () => merge(sideonly(), withHydrogensOfCA(), ribose()),
  ribose,
  solvent,
  ions,
  ligand,
  main,
  helix: () => atoms({ 'residue-test': hasSS('helix') }),
  strand: () => atoms({ 'residue-test': hasSS('beta') }),
  coil: () => atoms({ 'entity-test': Protein, 'residue-test': not([hasSS('helix', 'beta')]) }),
};
const withHydrogensOfCA = () => withHydrogens(atoms({ 'entity-test': Protein, 'atom-test': named('CA') }));

/** The element symbols, as they are spelled. */
const Elements = new Set(
  (
    'H D He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr ' +
    'Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt ' +
    'Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr'
  ).split(' '),
);
export const isElement = (word: string) => Elements.has(word);
export const element = (symbol: string): Expression => atoms({ 'atom-test': eq(B.acp('elementSymbol'), B.es(symbol)) });

/** Words ChimeraX has that are not read here: what to write in their place. */
export const NotRead: Readonly<Record<string, string>> = {
  pbonds: 'Bonds are not selected: write the atoms',
  hbonds: 'Bonds are not selected: write the atoms',
  pbondatoms: 'Write the atoms',
  hbondatoms: 'Write the atoms',
  'last-opened': 'Write the number of the model: #2',
  'template-mismatch': 'Write the residues: :45,60',
  selatoms: 'Write sel',
  selmaps: 'A map is not selected with atoms',
  ...Object.fromEntries(
    'amide amine aromatic-ring carbonyl carboxylate disulfide hydroxyl phosphate phosphoryl sulfate thiol guanidinium ester ether ketone aldehyde methyl nitro nitrile'
      .split(' ')
      .map((group) => [group, 'Functional groups are not assigned here: write atom names, :asp@cg,od1,od2']),
  ),
};

/** Words of other languages. */
export const Instead: Readonly<Record<string, string>> = {
  and: '&',
  or: '|',
  not: '~',
  chain: '/A',
  resi: ':45',
  resid: ':45',
  resn: ':HIS',
  resname: ':HIS',
  name: '@CA',
  elem: 'Fe',
  element: 'Fe',
  water: 'solvent',
  hoh: ':HOH',
  polymer: 'protein | nucleic',
  organic: 'ligand',
  sheet: 'strand',
  loop: 'coil',
  within: 'ligand :<5',
  byres: 'ligand :<5',
  hydrogens: 'H',
  everything: 'all',
  dna: 'nucleic',
  rna: 'nucleic',
};

/** ChimeraX's own words that are read; the elements are apart: `hem` is not a slip of `he`. */
export const Words: ReadonlySet<string> = new Set([...Object.keys(Classes), 'sel', 'sel-residues', 'start', 'end']);
/** None of them can be added. */
export const OwnWords: ReadonlySet<string> = new Set([...Words, ...[...Elements].map((e) => e.toLowerCase())]);

export { and, eq, has, not, or };
