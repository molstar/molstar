/**
 * Copyright (c) 2017-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Panagiotis Tourlas <panagiot_tourlov@hotmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 *
 * Adapted from MolQL project
 */

import { MolScriptBuilder } from '../../language/builder.js';
const B = MolScriptBuilder;
import type { PropertyEntries } from '../types.js';

/** A residue's secondary structure by VMD's letters. `C` is what has none of them: `coilExpr` (keywords). */
export const sstrucDict: { [key: string]: string } = {
  T: 'turn', // Turn
  // Extended conformation: any strand. Files, AlphaFold's among them, do not say which strands are in a sheet.
  E: 'beta',
  B: 'strand', // Isolated bridge
  H: 'alpha', // Alpha helix
  G: '3-10', // 3-10 helix
  I: 'pi', // Pi helix
};

export const properties: PropertyEntries = {
  name: {
    '@desc': 'str    atom name',
    '@examples': ['name CA'],
    level: 'atom-test',
    property: B.ammp('label_atom_id'),
  },
  type: {
    '@desc': 'str    atom type',
    '@examples': ['type C3'],
    isUnsupported: true,
    level: 'atom-test',
  },
  index: {
    '@desc': 'num    the atom number, starting at 0',
    '@examples': ['index 10'],
    isNumeric: true,
    level: 'atom-test',
    property: B.acp('sourceIndex'),
  },
  serial: {
    '@desc': 'num    the atom number, starting at 1',
    '@examples': ['serial 11'],
    isNumeric: true,
    level: 'atom-test',
    property: B.ammp('id'),
  },
  atomicnumber: {
    '@desc': 'num    atomic number (0 if undefined)',
    '@examples': ['atomicnumber 13'],
    isNumeric: true,
    level: 'atom-test',
    property: B.acp('atomicNumber'),
  },
  element: {
    '@desc': 'str  atomic element symbol string ("X" if undefined)',
    '@examples': ['element N'],
    level: 'atom-test',
    property: B.acp('elementSymbol'),
  },
  altloc: {
    '@desc': 'str  alternate location/conformation identifier',
    '@examples': ['altloc C'],
    level: 'atom-test',
    property: B.ammp('label_alt_id'),
  },
  chain: {
    '@desc': 'str  the one-character chain identifier',
    '@examples': ['chain A'],
    level: 'residue-test',
    property: B.ammp('auth_asym_id'),
  },
  residue: {
    '@desc': "num  VMD's own count of the residues, from 0 (not read: resid is the residue number)",
    '@examples': ['residue < 11', 'residue 11'],
    isUnsupported: true,
    isNumeric: true,
    level: 'residue-test',
  },
  fragment: {
    '@desc': 'num  a set of connected residues',
    '@examples': ['fragment 42'],
    isUnsupported: true,
    isNumeric: true,
    level: 'residue-test',
  },
  pfrag: {
    '@desc': 'num  a set of connected protein residues',
    '@examples': ['pfrag 42'],
    isUnsupported: true,
    isNumeric: true,
    level: 'residue-test',
  },
  nfrag: {
    '@desc': 'num  a set of connected nucleic residues',
    '@examples': ['nfrag 42'],
    isUnsupported: true,
    isNumeric: true,
    level: 'residue-test',
  },
  sequence: {
    '@desc': 'str  a sequence given by one letter names',
    '@examples': ['sequence PGATTACA'],
    isUnsupported: true,
    level: 'residue-test',
  },
  numbonds: {
    '@desc': 'num  number of bonds',
    '@examples': ['numbonds = 2', 'numbonds >= 3'],
    isNumeric: true,
    level: 'atom-test',
    property: B.acp('bondCount'),
  },
  resname: {
    '@desc': 'str  residue name',
    '@examples': ['resname ALA'],
    level: 'residue-test',
    property: B.ammp('auth_comp_id'),
  },
  resid: {
    '@desc': 'num  residue id',
    '@examples': ['resid 42'],
    isNumeric: true,
    level: 'residue-test',
    property: B.ammp('auth_seq_id'),
  },
  insertion: {
    '@desc': 'str  insertion code of a residue number',
    '@examples': ['resid 52 and insertion A'],
    level: 'residue-test',
    property: B.ammp('pdbx_PDB_ins_code'),
  },
  segname: {
    '@desc': 'str  segment name',
    '@examples': ['segname B'],
    level: 'residue-test',
    property: B.ammp('label_asym_id'),
  },
  x: {
    '@desc': 'float  x coordinate',
    '@examples': ['x 42'],
    isNumeric: true,
    level: 'atom-test',
    property: B.acp('x'),
  },
  y: {
    '@desc': 'float  y coordinate',
    '@examples': ['y > 1.7'],
    isNumeric: true,
    level: 'atom-test',
    property: B.acp('y'),
  },
  z: {
    '@desc': 'float  z coordinate',
    '@examples': ['z < 11', 'z > -21'],
    isNumeric: true,
    level: 'atom-test',
    property: B.acp('z'),
  },
  radius: {
    '@desc': 'float  atomic radius',
    '@examples': ['radius > 1.3'],
    isNumeric: true,
    level: 'atom-test',
    property: B.acp('vdw'),
  },
  mass: {
    '@desc': 'float  atomic mass',
    '@examples': ['mass > 2'],
    isNumeric: true,
    level: 'atom-test',
    property: B.acp('mass'),
  },
  charge: {
    '@desc': 'float  atomic charge',
    '@examples': ['charge > 0', 'charge 1'],
    isNumeric: true,
    level: 'atom-test',
    property: B.ammp('pdbx_formal_charge'),
  },
  beta: {
    '@desc': 'float  temperature factor',
    '@examples': ['beta < 20', 'beta > 35'],
    isNumeric: true,
    level: 'atom-test',
    property: B.ammp('B_iso_or_equiv'),
  },
  occupancy: {
    '@desc': 'float  occupancy',
    '@examples': ['occupancy 1', 'occupancy < 1'],
    isNumeric: true,
    level: 'atom-test',
    property: B.ammp('occupancy'),
  },
  user: {
    '@desc': 'float  time-varying user-specified value',
    '@examples': ['user < 0.1'],
    isUnsupported: true,
    isNumeric: true,
    level: 'atom-test',
  },
  rasmol: {
    '@desc': 'str  translates Rasmol selection string to VMD',
    '@examples': ["rasmol 'all'"],
    isUnsupported: true,
    level: 'atom-test',
  },
  structure: {
    '@desc': 'str  single letter name for the secondary structure',
    '@examples': ['structure H', 'structure H E'],
    level: 'atom-test',
    property: B.ammp('secondaryStructureFlags'),
  },
  phi: {
    '@desc': 'float  phi backbone conformational angles',
    '@examples': ['phi < 160'],
    isUnsupported: true,
    isNumeric: true,
    level: 'residue-test',
  },
  psi: {
    '@desc': 'float  psi backbone conformational angles',
    '@examples': ['psi < 160'],
    isUnsupported: true,
    isNumeric: true,
    level: 'residue-test',
  },
  ufx: {
    '@desc': 'num  force to apply in the x coordinate',
    '@examples': ['ufx 1'],
    isUnsupported: true,
    isNumeric: true,
    level: 'atom-test',
  },
  ufy: {
    '@desc': 'num  force to apply in the y coordinate',
    '@examples': ['ufy 1'],
    isUnsupported: true,
    isNumeric: true,
    level: 'atom-test',
  },
  ufz: {
    '@desc': 'num  force to apply in the z coordinate',
    '@examples': ['ufz 1'],
    isUnsupported: true,
    isNumeric: true,
    level: 'atom-test',
  },
};
