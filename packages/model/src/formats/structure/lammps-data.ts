/**
 * Copyright (c) 2024-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Ludovic Autin <ludovic.autin@gmail.com>
 * @author Himanshu Raj <himanshuraj6771@gmail.com>
 */

import { Column, Table } from '@molstar/core/data/db';
import { Model } from '@molstar/model/model/structure/model';
import { type LammpsDataFile, lammpsUnitStyles, type UnitStyle } from '@molstar/io/reader/lammps/schema';
import { type Trajectory, ArrayTrajectory } from '@molstar/model/model/structure';
import { BondType, MoleculeType } from '@molstar/model/model/structure/model/types';
import { type RuntimeContext, Task } from '@molstar/core/task';
import type { ModelFormat } from '../format.js';
import { createModels } from './basic/parser.js';
import { BasicSchema, createBasic } from './basic/schema.js';
import { ComponentBuilder } from './common/component.js';
import { EntityBuilder } from './common/entity.js';
import { IndexPairBonds } from './property/bonds/index-pair.js';
import { AtomPartialCharge } from './property/partial-charge.js';
import { ModelSymmetry } from './property/symmetry.js';
import { bondAtomRows } from './common/atom-rows.js';
import { lammpsPeriodicBox } from './common/lammps-box.js';
import { getCanonicalOrder } from './lammps-trajectory.js';
import { getElementSymbolFromMass } from './common/element-mass.js';
import { AtomicNumbers } from '@molstar/model/model/structure/model/properties/atomic';

/**
 * Whether the masses can tell elements: not in reduced (`lj`) units or units of bulk matter, nor when all are exactly 1,
 * a bead model's (also opened with the default units: the file does not name its own).
 */
function hasAtomicMasses(masses: NonNullable<LammpsDataFile['masses']>, unitsStyle: UnitStyle) {
  const unit = lammpsUnitStyles[unitsStyle].mass;
  if (unit !== 'grams/mole' && unit !== 'atomic mass units') return false;
  for (let m = 0; m < masses.count; m++) {
    if (masses.mass.value(m) !== 1) return true;
  }
  return false;
}

/**
 * The file's atoms in id order, as the frames of a dump are (`getCanonicalOrder`): LAMMPS writes a data file's atoms as
 * its processors have them, in any order.
 */
function getAtoms({ atoms }: LammpsDataFile): LammpsDataFile['atoms'] {
  const order = getCanonicalOrder(atoms);
  if (!order) return atoms;
  const rows = new Int32Array(order.length);
  for (let j = 0; j < order.length; j++) rows[order[j]] = j;
  const ordered = (c: Column<number>) => Column.view(c, rows);
  return {
    count: atoms.count,
    atomId: ordered(atoms.atomId),
    moleculeId: ordered(atoms.moleculeId),
    atomType: ordered(atoms.atomType),
    charge: ordered(atoms.charge),
    x: ordered(atoms.x),
    y: ordered(atoms.y),
    z: ordered(atoms.z),
  };
}

async function getModels(mol: LammpsDataFile, ctx: RuntimeContext, unitsStyle: UnitStyle = 'real') {
  const { bonds, masses } = mol;
  const atoms = getAtoms(mol);
  const models: Model[] = [];
  const count = atoms.count;
  const scale = lammpsUnitStyles[unitsStyle].scale;
  const type_symbols = new Array<string>(count);
  const atom_types = new Array<string>(count);
  const cx = new Float32Array(count);
  const cy = new Float32Array(count);
  const cz = new Float32Array(count);

  const typeToElement: (string | undefined)[] = [];
  if (masses && masses.count > 0) {
    const isAtomic = hasAtomicMasses(masses, unitsStyle);
    for (let m = 0; m < masses.count; m++) {
      const aType = masses.atomType.value(m);
      const mass = masses.mass.value(m);
      const parsed = masses.symbol?.value(m)?.trim();
      const elem =
        parsed && AtomicNumbers[parsed.toUpperCase()] !== undefined
          ? parsed.toUpperCase()
          : isAtomic
            ? getElementSymbolFromMass(mass)
            : undefined;
      if (elem) {
        typeToElement[aType] = elem;
      }
    }
  }

  for (let j = 0; j < count; j++) {
    const atomType = atoms.atomType.value(j);
    const elem = typeToElement[atomType];
    atom_types[j] = atomType.toString();
    type_symbols[j] = elem || atomType.toString();
    cx[j] = atoms.x.value(j) * scale;
    cy[j] = atoms.y.value(j) * scale;
    cz[j] = atoms.z.value(j) * scale;
  }

  const MOL = Column.ofConst('MOL', count, Column.Schema.str);
  const asym_id = Column.ofLambda({
    value: (row: number) => atoms.moleculeId.value(row).toString(),
    rowCount: count,
    schema: Column.Schema.str,
  });
  const seq_id = Column.ofConst(1, count, Column.Schema.int);

  const type_symbol = Column.ofStringArray(type_symbols);
  const atom_type = Column.ofStringArray(atom_types);

  const atom_site = Table.ofPartialColumns(
    BasicSchema.atom_site,
    {
      auth_asym_id: asym_id,
      auth_atom_id: atom_type,
      auth_comp_id: MOL,
      auth_seq_id: seq_id,
      Cartn_x: Column.ofFloatArray(cx),
      Cartn_y: Column.ofFloatArray(cy),
      Cartn_z: Column.ofFloatArray(cz),
      id: atoms.atomId,

      label_asym_id: asym_id,
      label_atom_id: atom_type,
      label_comp_id: MOL,
      label_seq_id: seq_id,
      label_entity_id: Column.ofConst('1', count, Column.Schema.str),

      occupancy: Column.ofConst(1, count, Column.Schema.float),
      type_symbol,

      pdbx_PDB_model_num: Column.ofConst(0, count, Column.Schema.int),
    },
    count,
  );

  const entityBuilder = new EntityBuilder();
  entityBuilder.setNames([['MOL', 'Unknown Entity']]);
  entityBuilder.getEntityId('MOL', MoleculeType.Unknown, 'A');

  const componentBuilder = new ComponentBuilder(seq_id, type_symbol);
  componentBuilder.setNames([['MOL', 'Unknown Molecule']]);
  componentBuilder.add('MOL', 0);

  const basic = createBasic({
    entity: entityBuilder.getEntityTable(),
    chem_comp: componentBuilder.getChemCompTable(),
    atom_site,
  });
  const _models = await createModels(basic, LammpsDataFormat.create(mol), ctx);
  if (_models.frameCount > 0) {
    const first = _models.representative;
    if (bonds.count !== 0) {
      const { indexA, indexB, bonds: kept } = bondAtomRows(atoms.atomId, bonds.atomIdA, bonds.atomIdB);
      const key = kept ? Column.view(bonds.bondId, kept) : bonds.bondId;
      const order = Column.ofConst(1, indexA.rowCount, Column.Schema.int);
      const flag = Column.ofConst(BondType.Flag.Covalent, indexA.rowCount, Column.Schema.int);
      const pairBonds = IndexPairBonds.fromData(
        { pairs: { key, indexA, indexB, order, flag }, count: atoms.count },
        { maxDistance: Infinity },
      );
      IndexPairBonds.Provider.set(first, pairBonds);
    }

    AtomPartialCharge.Provider.set(first, {
      data: Model.orderByAtoms(first, atoms.charge),
      type: 'NO_CHARGES',
    });

    if (mol.box) {
      // a data file's box: periodic, with its corner and tilt (model.md §4 "Periodic frames")
      const periodic = lammpsPeriodicBox(mol.box, scale);
      if (periodic) {
        ModelSymmetry.Provider.set(first, ModelSymmetry.fromCell(periodic.cell.size, periodic.cell.anglesInRadians));
        Model.PeriodicBox.set(first, periodic.box);
      }
    }

    models.push(first);
  }
  return new ArrayTrajectory(models);
}

//

export { LammpsDataFormat };

type LammpsDataFormat = ModelFormat<LammpsDataFile>;

namespace LammpsDataFormat {
  export function is(x?: ModelFormat): x is LammpsDataFormat {
    return x?.kind === 'data';
  }

  export function create(mol: LammpsDataFile): LammpsDataFormat {
    return { kind: 'data', name: 'data', data: mol };
  }
}

export function trajectoryFromLammpsData(mol: LammpsDataFile, unitsStyle?: UnitStyle): Task<Trajectory> {
  if (unitsStyle === void 0) unitsStyle = 'real';
  return Task.create('Parse Lammps Data', (ctx) => getModels(mol, ctx, unitsStyle));
}
