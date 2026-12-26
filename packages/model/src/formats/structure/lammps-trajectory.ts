/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Ludovic Autin <ludovic.autin@gmail.com>
 */

import { Coordinates, type Frame, Time } from '@molstar/model/model/structure/coordinates';
import {
  type LammpsBox,
  type LammpsFrame,
  type LammpsTrajectoryFile,
  lammpsUnitStyles,
  type UnitStyle,
} from '@molstar/io/reader/lammps/schema';
import { Model } from '@molstar/model/model/structure/model';
import { type RuntimeContext, Task } from '@molstar/core/task';
import { Column, Table } from '@molstar/core/data/db';
import { SortedArray } from '@molstar/core/data/int';
import { arrayEqual } from '@molstar/core/util/array';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ArrayTrajectory, type Trajectory } from '@molstar/model/model/structure/trajectory';
import { BasicSchema, createBasic } from './basic/schema.js';
import { ComponentBuilder } from './common/component.js';
import { EntityBuilder } from './common/entity.js';
import { createModels } from './basic/parser.js';
import { AtomicNumbers } from '@molstar/model/model/structure/model/properties/atomic';
import { MoleculeType } from '@molstar/model/model/structure/model/types';
import type { ModelFormat } from '../format.js';
import { ModelSymmetry } from './property/symmetry.js';
import { lammpsPeriodicBox } from './common/lammps-box.js';

/**
 * A LAMMPS dump may list atoms in a different order in every frame: LAMMPS splits
 * the simulation box across processors (spatial domain decomposition) and writes
 * each processor's atoms as they arrive, so the per-frame order follows how atoms
 * are distributed and migrate between domains rather than their id. That order also
 * generally does not match a separately-loaded topology (e.g. a sorted `.data`
 * file). Each atom row carries its `id`, so we scatter every frame into canonical
 * id order (the row with the k-th smallest id lands at slot k; `id - 1` in a dump of
 * all atoms, whose ids are 1..count) to keep all frames consistent with each other and
 * with the topology. Without this, coordinates land on the wrong atoms.
 * (Dumps written with `dump_modify sort id` are already ordered and need no
 * permutation.)
 *
 * Returns the source-row -> canonical-index permutation, or `undefined` when no
 * reordering is needed (rows already in id order) or the ids do not tell the atoms
 * apart (a duplicate, no `id` column) - in both cases callers keep file order.
 * `atomId.value` parses a token, so it is read exactly once per row.
 */
export function getCanonicalOrder(frame: Pick<LammpsFrame, 'count' | 'atomId'>): Int32Array | undefined {
  return getFrameAtoms(frame).order;
}

/** Which atoms a frame has, and where its rows go (`getCanonicalOrder`). */
interface FrameAtoms {
  readonly count: number;
  readonly order?: Int32Array;
  /** The ids, ascending; none when they do not tell the atoms apart */
  readonly ids?: ArrayLike<number>;
}

function getFrameAtoms({ count, atomId }: Pick<LammpsFrame, 'count' | 'atomId'>): FrameAtoms {
  // doubles: LAMMPS built with `-DLAMMPS_BIGBIG` has 64-bit ids
  const ids = new Float64Array(count);
  let isOrdered = true;
  let min = Infinity;
  let max = -Infinity;
  for (let j = 0; j < count; j++) {
    const id = atomId.value(j);
    if (j > 0 && id <= ids[j - 1]) isOrdered = false;
    if (id < min) min = id;
    if (id > max) max = id;
    ids[j] = id;
  }
  if (isOrdered) return { count, ids };

  const order = new Int32Array(count);
  if (max - min + 1 === count) {
    // consecutive ids (all atoms, or a range of them): the slot is the distance from the first
    const seen = new Uint8Array(count);
    for (let j = 0; j < count; j++) {
      const dst = ids[j] - min;
      if (seen[dst]) return { count };
      seen[dst] = 1;
      order[j] = dst;
    }
    return { count, order, ids: ids.sort() };
  }

  // ids with gaps (a group of atoms): the slot is the rank
  const sorted = ids.slice().sort();
  for (let j = 1; j < count; j++) {
    if (sorted[j] === sorted[j - 1]) return { count };
  }
  const ranks = SortedArray.ofSortedArray(sorted);
  for (let j = 0; j < count; j++) order[j] = SortedArray.indexOf(ranks, ids[j]);
  return { count, order, ids: sorted };
}

/** The frames have the same atoms; by their number alone where the ids do not tell. */
function haveSameAtoms(a: FrameAtoms, b: FrameAtoms) {
  return a.count === b.count && (!a.ids || !b.ids || arrayEqual(a.ids, b.ids));
}

/**
 * A frame's coordinates in Å in atom id order (`getCanonicalOrder`): scaled ones (`xs`) through the box and its tilt;
 * with image flags (`ix iy iz`) on wrapped coordinates also the unwrapped ones, `x + ix a + iy b + iz c`: the atoms as
 * they moved, exact (model.md §4 "Periodic frames").
 */
export function lammpsFrameCoordinates(
  frame: LammpsFrame,
  box: LammpsBox | undefined,
  scale: number,
  { order }: { readonly order?: Int32Array } = getFrameAtoms(frame),
) {
  const count = frame.count;
  const x = new Float32Array(count);
  const y = new Float32Array(count);
  const z = new Float32Array(count);
  const isScaled = frame.atomMode.includes('s');
  const [lx, ly, lz] = box?.length ?? [1, 1, 1];
  const [xy, xz, yz] = box?.tilt ?? [0, 0, 0];
  const [ox, oy, oz] = box?.lower ?? [0, 0, 0];
  for (let j = 0; j < count; j++) {
    const dst = order ? order[j] : j;
    const fx = frame.x.value(j),
      fy = frame.y.value(j),
      fz = frame.z.value(j);
    if (isScaled && box) {
      // fractional coordinates of the box: corner + xs a + ys b + zs c (a triclinic box's tilt in b and c)
      x[dst] = (ox + fx * lx + fy * xy + fz * xz) * scale;
      y[dst] = (oy + fy * ly + fz * yz) * scale;
      z[dst] = (oz + fz * lz) * scale;
    } else {
      x[dst] = fx * scale;
      y[dst] = fy * scale;
      z[dst] = fz * scale;
    }
  }
  // image flags mean something only on wrapped coordinates (`x`, `xs`; `xu` is unwrapped already) and with a box
  const image = frame.image;
  if (!image || !box || frame.atomMode.includes('u')) return { x, y, z };
  const ux = new Float32Array(count);
  const uy = new Float32Array(count);
  const uz = new Float32Array(count);
  for (let j = 0; j < count; j++) {
    const dst = order ? order[j] : j;
    const na = image.ix.value(j),
      nb = image.iy.value(j),
      nc = image.iz.value(j);
    ux[dst] = x[dst] + (na * lx + nb * xy + nc * xz) * scale;
    uy[dst] = y[dst] + (nb * ly + nc * yz) * scale;
    uz[dst] = z[dst] + nc * lz * scale;
  }
  return { x, y, z, unwrapped: { x: ux, y: uy, z: uz } };
}

/** The units the dump states, else those asked for: a dump seldom states them. */
function getUnits(file: LammpsTrajectoryFile, unitsStyle: UnitStyle) {
  return lammpsUnitStyles[file.units ?? unitsStyle];
}

type Units = ReturnType<typeof getUnits>;

/** A column of the frame in atom id order, times `scale`. */
function getOrdered(column: Column<number>, { count, order }: FrameAtoms, scale: number) {
  const ret = new Float32Array(count);
  for (let j = 0; j < count; j++) ret[order ? order[j] : j] = column.value(j) * scale;
  return ret;
}

function getFrame(file: LammpsTrajectoryFile, index: number, atoms: FrameAtoms, units: Units): Frame {
  const { scale, velocityScale, forceScale } = units;
  const { velocities: v, forces: f } = file.frames[index];
  const box = file.bounds[index];
  const { x, y, z, unwrapped } = lammpsFrameCoordinates(file.frames[index], box, scale, atoms);
  // the frame's simulation box (model.md §4 "Periodic frames"): with its corner, which LAMMPS need not put at 0
  const periodic = box ? lammpsPeriodicBox(box, scale) : undefined;
  return {
    elementCount: atoms.count,
    x,
    y,
    z,
    ...(periodic ? { cell: periodic.cell, box: periodic.box } : {}),
    ...(periodic && unwrapped ? { unwrapped: { ...unwrapped, xyzOrdering: { isIdentity: true } } } : {}),
    ...(v
      ? {
          velocities: {
            vx: getOrdered(v.vx, atoms, velocityScale),
            vy: getOrdered(v.vy, atoms, velocityScale),
            vz: getOrdered(v.vz, atoms, velocityScale),
          },
        }
      : {}),
    ...(f
      ? {
          forces: {
            fx: getOrdered(f.fx, atoms, forceScale),
            fy: getOrdered(f.fy, atoms, forceScale),
            fz: getOrdered(f.fz, atoms, forceScale),
          },
        }
      : {}),
    xyzOrdering: { isIdentity: true },
    time: Time(file.times[index], 'step'),
    step: file.times[index],
  };
}

function getCoordinates(file: LammpsTrajectoryFile, frames: Frame[]) {
  return Coordinates.create(frames, Time(file.deltaTime, 'step'), Time(file.timeOffset, 'step'));
}

/**
 * The dump's frames as coordinates of a topology: an error when they do not all have the same atoms. `unitsStyle` holds
 * where the dump does not state its units.
 */
export function coordinatesFromLammpsTrajectory(
  file: LammpsTrajectoryFile,
  unitsStyle: UnitStyle = 'real',
): Task<Coordinates> {
  return Task.create('Parse Lammps Trajectory', async (ctx) => {
    await ctx.update('Converting to coordinates');
    const units = getUnits(file, unitsStyle);
    const frames: Frame[] = [];
    let first: FrameAtoms | undefined;
    for (let i = 0, il = file.frames.length; i < il; ++i) {
      const atoms = getFrameAtoms(file.frames[i]);
      first ??= atoms;
      if (!haveSameAtoms(first, atoms)) {
        throw new Error(
          `Frame ${i + 1} (step ${file.times[i]}) of the LAMMPS dump has other atoms than its first frame: they cannot all be the coordinates of one topology. Opened on its own, the dump shows each frame's atoms.`,
        );
      }
      frames.push(getFrame(file, i, atoms, units));
    }
    return getCoordinates(file, frames);
  });
}

/** The model of a frame's atoms, on its coordinates: what the frames with the same atoms share. */
async function getFrameModel(
  mol: LammpsTrajectoryFile,
  index: number,
  { order }: FrameAtoms,
  // the frame's own coordinates (scaled ones through the tilt): bonds and ranges are found on them
  topology: Frame,
  format: LammpsTrajectoryFormat,
  scale: number,
  ctx: RuntimeContext,
) {
  const atoms = mol.frames[index];
  const count = atoms.count;
  const box = mol.bounds[index];
  const type_symbols = new Array<string>(count);
  const atom_types = new Array<string>(count);
  const asym_ids = new Array<string>(count);
  const id = new Int32Array(count);
  // in canonical id order, as the frames' coordinates
  for (let j = 0; j < count; j++) {
    const dst = order ? order[j] : j;
    const atomType = atoms.atomType.value(j).toString();
    // the element the dump states (`element`, any text in LAMMPS), else the type's number: none is guessed
    const element = atoms.element?.value(j).toUpperCase();
    type_symbols[dst] = element && AtomicNumbers[element] !== undefined ? element : atomType;
    atom_types[dst] = atomType;
    asym_ids[dst] = atoms.moleculeId.value(j).toString();
    id[dst] = atoms.atomId.value(j);
  }

  const MOL = Column.ofConst('MOL', count, Column.Schema.str);
  const asym_id = Column.ofStringArray(asym_ids);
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
      Cartn_x: Column.ofFloatArray(topology.x),
      Cartn_y: Column.ofFloatArray(topology.y),
      Cartn_z: Column.ofFloatArray(topology.z),
      id: Column.ofIntArray(id),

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
  const _models = await createModels(basic, format, ctx);
  const first = _models.representative;

  if (box) {
    const periodic = lammpsPeriodicBox(box, scale);
    const [lx, ly, lz] = box.length;
    const cell = periodic?.cell;
    ModelSymmetry.Provider.set(
      first,
      cell
        ? ModelSymmetry.fromCell(cell.size, cell.anglesInRadians)
        : ModelSymmetry.fromCell(
            Vec3.create(lx * scale, ly * scale, lz * scale),
            Vec3.create(Math.PI / 2, Math.PI / 2, Math.PI / 2),
          ),
    );
  }

  return first;
}

/**
 * A dump of a group whose members change (waters near a protein, atoms added or lost) has other atoms from frame to
 * frame: consecutive frames with the same atoms share a topology, any other frame starts one of its own.
 */
async function getTrajectory(mol: LammpsTrajectoryFile, ctx: RuntimeContext, unitsStyle: UnitStyle) {
  const units = getUnits(mol, unitsStyle);
  const format = LammpsTrajectoryFormat.create(mol);
  const size = mol.frames.length;
  const models: Model[] = [];

  let atoms = getFrameAtoms(mol.frames[0]);
  for (let start = 0; start < size; ) {
    const shared = atoms;
    // a group can be empty at a step, but there is no model without atoms
    if (shared.count === 0) {
      throw new Error(`Frame ${start + 1} (step ${mol.times[start]}) of the LAMMPS dump has no atoms.`);
    }
    const frames: Frame[] = [];
    for (let i = start; i < size; i++) {
      if (i > start) atoms = getFrameAtoms(mol.frames[i]);
      if (!haveSameAtoms(shared, atoms)) break;
      frames.push(getFrame(mol, i, atoms, units));
    }
    const model = await getFrameModel(mol, start, shared, frames[0], format, units.scale, ctx);
    const trajectory = Model.trajectoryFromModelAndCoordinates(model, getCoordinates(mol, frames));
    if (frames.length === size) return trajectory;

    for (let k = 0; k < frames.length; k++) {
      const index = start + k;
      const frame: Model = { ...(trajectory.getFrameAtIndex(k) as Model), modelNum: index };
      Model.TrajectoryInfo.set(frame, { index, size });
      models.push(frame);
    }
    start += frames.length;
    if (ctx.shouldUpdate) await ctx.update({ message: 'Creating models...', current: start, max: size });
  }
  return new ArrayTrajectory(models);
}

export { LammpsTrajectoryFormat };

type LammpsTrajectoryFormat = ModelFormat<LammpsTrajectoryFile>;

namespace LammpsTrajectoryFormat {
  export function is(x?: ModelFormat): x is LammpsTrajectoryFormat {
    return x?.kind === 'lammpstrj';
  }

  export function create(mol: LammpsTrajectoryFile): LammpsTrajectoryFormat {
    return { kind: 'lammpstrj', name: 'lammpstrj', data: mol };
  }
}

export function trajectoryFromLammpsTrajectory(mol: LammpsTrajectoryFile, unitsStyle?: UnitStyle): Task<Trajectory> {
  if (unitsStyle === void 0) unitsStyle = 'real';
  return Task.create('Parse Lammps Traj Data', (ctx) => getTrajectory(mol, ctx, unitsStyle));
}
