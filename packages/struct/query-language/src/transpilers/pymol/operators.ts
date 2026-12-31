/**
 * Copyright (c) 2017-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Panagiotis Tourlas <panagiot_tourlov@hotmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 *
 * Adapted from MolQL project
 */

import * as P from '@molstar/core/util/monadic-parser';
import * as h from '../helper.js';
import { MolScriptBuilder } from '../../language/builder.js';
const B = MolScriptBuilder;
import type { OperatorList } from '../types.js';
import type { Expression } from '../../language/expression.js';

/**
 * PyMOL's operators. `binding`: its priorities (`layer3/Selector.cpp`), 8 the tightest: `chain A and resi 1 around 5` is
 * around both, `byres` takes all that follows it but an operator that binds less.
 */
export const operators: OperatorList = [
  {
    '@desc': 'Selects atoms that are not included in s1.',
    '@examples': ['NOT resn ALA', 'not (resi 42 or chain A)', '!resi 42 or chain A'],
    name: 'not',
    binding: 7,
    type: h.prefix,
    rule: P.MonadicParser.alt(
      P.MonadicParser.regexp(/NOT\b/i).skip(P.MonadicParser.optWhitespace),
      P.MonadicParser.string('!').skip(P.MonadicParser.optWhitespace),
    ),
    map: (op, selection) => h.invertExpr(selection),
  },
  {
    '@desc': 'Selects atoms included in both s1 and s2.',
    '@examples': ['chain A AND name CA'],
    name: 'and',
    binding: 6,
    type: h.binaryLeft,
    rule: h.infixOp(/AND\b|&/i),
    map: (op, selection, by) => B.struct.modifier.intersectBy({ 0: selection, by }),
    mapAll: h.everySelection,
  },
  {
    '@desc': 'Selects atoms included in either s1 or s2.',
    '@examples': ['chain A OR chain B'],
    name: 'or',
    binding: 4,
    type: h.binaryLeft,
    rule: h.infixOp(/OR\b|\|/i),
    map: (op: string, s1: Expression, s2: Expression) => B.struct.combinator.merge([s1, s2]),
    mapAll: h.anySelection,
  },
  {
    '@desc': 'Selects atoms in s1 whose identifiers name, resi, resn, chain and segi all match atoms in s2.',
    '@examples': ['chain A IN chain B'],
    name: 'in',
    binding: 4,
    type: h.binaryLeft,
    rule: h.infixOp(/IN\b/i),
    map: (op: string, selection: Expression, source: Expression) => {
      return B.struct.filter.withSameAtomProperties({
        0: selection,
        source,
        property: B.core.type.compositeKey([
          B.ammp('label_atom_id'),
          B.ammp('auth_seq_id'),
          B.ammp('pdbx_PDB_ins_code'),
          B.ammp('label_comp_id'),
          B.ammp('auth_asym_id'),
          B.ammp('label_asym_id'),
        ]),
      });
    },
  },
  {
    '@desc': 'Selects atoms in s1 whose identifiers name and resi match atoms in s2.',
    '@examples': ['chain A LIKE chain B'],
    name: 'like',
    binding: 4,
    type: h.binaryLeft,
    rule: h.infixOp(/LIKE\b|l\./i),
    map: (op: string, selection: Expression, source: Expression) => {
      return B.struct.filter.withSameAtomProperties({
        0: selection,
        source,
        // `resi` is the authors' number: the file's own is 0 for every water and ligand
        property: B.core.type.compositeKey([
          B.ammp('label_atom_id'),
          B.ammp('auth_seq_id'),
          B.ammp('pdbx_PDB_ins_code'),
        ]),
      });
    },
  },
  {
    '@desc':
      'Selects all atoms whose van der Waals radii are separated from the van der Waals radii of s1 by a minimum of X Angstroms.',
    '@examples': ['solvent GAP 2'],
    name: 'gap',
    binding: 8,
    type: h.postfix,
    rule: h.postfixOp(/GAP\s+([-+]?(?:[0-9]+(?:\.[0-9]+)?|\.[0-9]+))/i, 1).map((x: any) => parseFloat(x)),
    map: (distance: number, target: Expression) => {
      return B.struct.filter.within({
        '0': B.struct.generator.all(),
        target,
        'atom-radius': B.acp('vdw'),
        'max-radius': distance,
        invert: true,
      });
    },
  },
  {
    '@desc': 'Selects atoms with centers within X Angstroms of the center of any atom in s1.',
    '@examples': ['resname LIG AROUND 1'],
    name: 'around',
    binding: 3,
    abbr: ['a.'],
    type: h.postfix,
    rule: h.postfixOp(/(AROUND|a\.)\s+([-+]?(?:[0-9]+(?:\.[0-9]+)?|\.[0-9]+))/i, 2).map((x: any) => parseFloat(x)),
    map: (radius: number, target: Expression) => {
      return B.struct.modifier.exceptBy({
        '0': B.struct.filter.within({
          '0': B.struct.generator.all(),
          target,
          'max-radius': radius,
        }),
        by: target,
      });
    },
  },
  {
    '@desc': 'Expands s1 by all atoms within X Angstroms of the center of any atom in s1.',
    '@examples': ['chain A EXPAND 3'],
    name: 'expand',
    binding: 3,
    abbr: ['x.'],
    type: h.postfix,
    rule: h.postfixOp(/(EXPAND|x\.)\s+([-+]?(?:[0-9]+(?:\.[0-9]+)?|\.[0-9]+))/i, 2).map((x: any) => parseFloat(x)),
    map: (radius: number, selection: Expression) => {
      return B.struct.modifier.includeSurroundings({ 0: selection, radius });
    },
  },
  {
    '@desc': 'Selects atoms in s1 that are within X Angstroms of any atom in s2.',
    '@examples': ['chain A WITHIN 3 OF chain B'],
    name: 'within',
    binding: 3,
    abbr: ['w.'],
    type: h.binaryLeft,
    rule: h.ofOp('WITHIN', 'w.'),
    map: (radius: number, selection: Expression, target: Expression) => {
      // each atom by itself: a word (`water`) is one group, kept whole by any atom of it that is near
      return B.struct.filter.within({
        0: h.asAtoms(selection),
        target,
        'max-radius': radius,
      });
    },
  },
  {
    '@desc': 'Same as within, but excludes s2 from the selection (and thus is identical to s1 and s2 around X).',
    '@examples': ['chain A NEAR_TO 3 OF chain B'],
    name: 'near_to',
    binding: 3,
    abbr: ['nto.'],
    type: h.binaryLeft,
    rule: h.ofOp('NEAR_TO', 'nto.'),
    map: (radius: number, selection: Expression, target: Expression) => {
      return B.struct.modifier.exceptBy({
        '0': B.struct.filter.within({
          '0': h.asAtoms(selection),
          target,
          'max-radius': radius,
        }),
        by: target,
      });
    },
  },
  {
    '@desc': 'Selects atoms in s1 that are at least X Anstroms away from s2.',
    '@examples': ['solvent BEYOND 2 OF chain A'],
    name: 'beyond',
    binding: 3,
    abbr: ['be.'],
    type: h.binaryLeft,
    rule: h.ofOp('BEYOND', 'be.'),
    map: (radius: number, selection: Expression, target: Expression) => {
      return B.struct.modifier.exceptBy({
        '0': B.struct.filter.within({
          '0': h.asAtoms(selection),
          target,
          'max-radius': radius,
          invert: true,
        }),
        by: target,
      });
    },
  },
  {
    '@desc': 'Expands selection to complete residues.',
    '@examples': ['BYRESIDUE name N'],
    name: 'byresidue',
    binding: 2,
    abbr: ['byresi', 'byres', 'br.'],
    type: h.prefix,
    rule: h.prefixOp(/BYRESIDUE\b|byresi\b|byres\b|br\./i),
    map: (op: string, selection: Expression) => {
      return h.asAtoms(
        B.struct.modifier.expandProperty({
          '0': B.struct.modifier.union({ 0: selection }),
          property: B.ammp('residueKey'),
        }),
      );
    },
  },
  {
    '@desc': 'Completely selects all alpha carbons in all residues covered by a selection.',
    '@examples': ['BYCALPHA chain A'],
    name: 'bycalpha',
    binding: 3,
    abbr: ['bca.'],
    type: h.prefix,
    rule: h.prefixOp(/BYCALPHA\b|bca\./i),
    map: (op: string, selection: Expression) => {
      return B.struct.generator.queryInSelection({
        '0': B.struct.modifier.expandProperty({
          '0': B.struct.modifier.union({ 0: selection }),
          property: B.ammp('residueKey'),
        }),
        query: B.struct.generator.atomGroups({
          'atom-test': B.core.rel.eq([B.atomName('CA'), B.ammp('label_atom_id')]),
        }),
      });
    },
  },
  {
    '@desc': 'Expands selection to complete molecules.',
    '@examples': ['BYMOLECULE resi 20-30'],
    name: 'bymolecule',
    binding: 2,
    isUnsupported: true, // structure-query.atom-property.topology.connected-component-key' is not implemented
    abbr: ['bymol', 'bm.'],
    type: h.prefix,
    rule: h.prefixOp(/BYMOLECULE\b|bymol\b|bm\./i),
    map: (op: string, selection: Expression) => {
      return h.asAtoms(
        B.struct.modifier.expandProperty({
          '0': B.struct.modifier.union({ 0: selection }),
          property: B.atp('connectedComponentKey'),
        }),
      );
    },
  },
  {
    '@desc': 'Expands selection to complete fragments.',
    '@examples': ['BYFRAGMENT resi 10'],
    name: 'byfragment',
    binding: 2,
    abbr: ['byfrag', 'bf.'],
    isUnsupported: true,
    type: h.prefix,
    rule: h.prefixOp(/BYFRAGMENT\b|byfrag\b|bf\./i),
    map: (op: string, selection: Expression) => [op, selection],
  },
  {
    '@desc': 'Expands selection to complete segments.',
    '@examples': ['BYSEGMENT resn CYS'],
    name: 'bysegment',
    binding: 2,
    abbr: ['bysegi', 'byseg', 'bs.'],
    type: h.prefix,
    rule: h.prefixOp(/BYSEGMENT\b|bysegi\b|byseg\b|bs\./i),
    map: (op: string, selection: Expression) => {
      return h.asAtoms(
        B.struct.modifier.expandProperty({
          '0': B.struct.modifier.union({ 0: selection }),
          property: B.ammp('chainKey'),
        }),
      );
    },
  },
  {
    '@desc': 'Expands selection to complete chains, as `chain` names them: their ligands and waters too.',
    '@examples': ['BYCHAIN resi 45'],
    name: 'bychain',
    binding: 2,
    abbr: ['bc.'],
    type: h.prefix,
    rule: h.prefixOp(/BYCHAIN\b|bc\./i),
    map: (op: string, selection: Expression) => {
      return h.asAtoms(
        B.struct.modifier.expandProperty({
          '0': B.struct.modifier.union({ 0: selection }),
          property: B.ammp('auth_asym_id'),
        }),
      );
    },
  },
  {
    '@desc': 'Expands selection to complete objects.',
    '@examples': ['BYOBJECT chain A'],
    name: 'byobject',
    binding: 2,
    abbr: ['byobj', 'bo.'],
    isUnsupported: true,
    type: h.prefix,
    rule: h.prefixOp(/BYOBJECT\b|byobj\b|bo\./i),
    map: (op: string, selection: Expression) => [op, selection],
  },
  {
    '@desc': 'Expands selection to unit cell.',
    '@examples': ['BYCELL chain A'],
    name: 'bycell',
    binding: 2,
    isUnsupported: true,
    type: h.prefix,
    rule: h.prefixOp(/BYCELL\b/i),
    map: (op: string, selection: Expression) => [op, selection],
  },
  {
    '@desc': 'All rings of size ≤ 7 which have at least one atom in s1.',
    '@examples': ['BYRING resn HEM'],
    name: 'byring',
    binding: 2,
    // isUnsupported: true, // structure-query.atom-set.atom-count' is not implemented.
    type: h.prefix,
    rule: h.prefixOp(/BYRING\b/i),
    map: (op: string, selection: Expression) => {
      return h.asAtoms(
        B.struct.modifier.intersectBy({
          '0': B.struct.filter.pick({
            '0': B.struct.generator.rings(),
            test: B.core.logic.and([
              B.core.rel.lte([B.struct.atomSet.atomCount(), 7]),
              B.core.rel.gr([B.struct.atomSet.countQuery([selection]), 1]),
            ]),
          }),
          by: selection,
        }),
      );
    },
  },
  {
    '@desc': 'Selects atoms directly bonded to s1, excludes s1.',
    '@examples': ['NEIGHBOR resn CYS'],
    name: 'neighbor',
    binding: 2,
    type: h.prefix,
    abbr: ['nbr.'],
    rule: h.prefixOp(/NEIGHBOR\b|nbr\./i),
    map: (op: string, selection: Expression) => {
      return B.struct.modifier.exceptBy({
        '0': h.asAtoms(
          B.struct.modifier.includeConnected({
            '0': B.struct.modifier.union({ 0: selection }),
            'bond-test': true,
          }),
        ),
        by: selection,
      });
    },
  },
  {
    '@desc': 'Selects atoms directly bonded to s1, may include s1.',
    '@examples': ['BOUND_TO name CA'],
    name: 'bound_to',
    binding: 5,
    abbr: ['bto.'],
    type: h.prefix,
    rule: h.prefixOp(/BOUND_TO\b|bto\./i),
    map: (op: string, selection: Expression) => {
      return h.asAtoms(
        B.struct.modifier.includeConnected({
          '0': B.struct.modifier.union({ 0: selection }),
        }),
      );
    },
  },
  {
    '@desc': 'Extends s1 by X bonds connected to atoms in s1.',
    '@examples': ['resname LIG EXTEND 3'],
    name: 'extend',
    binding: 3,
    abbr: ['xt.'],
    type: h.postfix,
    rule: h.postfixOp(/(EXTEND|xt\.)\s+([0-9]+)/i, 2).map((x: any) => parseInt(x)),
    map: (count: number, selection: Expression) => {
      return h.asAtoms(
        B.struct.modifier.includeConnected({
          '0': B.struct.modifier.union({ 0: selection }),
          'bond-test': true,
          'layer-count': count,
        }),
      );
    },
  },
  {
    '@desc': 'The first atom of a selection.',
    '@examples': ['FIRST chain A'],
    name: 'first',
    binding: 3,
    isUnsupported: true,
    type: h.prefix,
    rule: h.prefixOp(/FIRST\b/i),
    map: (op: string, selection: Expression) => [op, selection],
  },
  {
    '@desc': 'The last atom of a selection.',
    '@examples': ['LAST chain A'],
    name: 'last',
    binding: 3,
    isUnsupported: true,
    type: h.prefix,
    rule: h.prefixOp(/LAST\b/i),
    map: (op: string, selection: Expression) => [op, selection],
  },
];
