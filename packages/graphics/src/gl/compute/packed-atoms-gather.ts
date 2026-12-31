/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import {
  type ComputeContext,
  KernelCode,
  type KernelRequest,
  type StorageBuffer,
  StorageBufferSpec,
} from '../compute.js';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { DefineSpec, UniformSpec } from '../renderable/schema.js';
import { PackedAtomBytes, type PackedAtoms, type PackedAtomStore } from './packed-atoms.js';
// the kernel's WGSL, registered there: bundled only with what gathers packed atoms
import '../extend/packed-atoms.wgsl-programs.js';

export const GatherAtomsKernel = KernelCode('atoms-gather', [64]);

/** The atoms of a field's units from packed ones (`PackedAtomsUnit`) */
export const GatherAtomPositionsSchema = {
  /** also their groups, their indices in their units (`GatherAtomsSchema`) */
  dGroups: DefineSpec('boolean'),
  /** also the centers of their quads (`GatherAtomQuadsSchema`) */
  dQuads: DefineSpec('boolean'),
  uAtomCount: UniformSpec('i'),
  uUnitCount: UniformSpec('i'),
  /** as `PackedAtoms.data` */
  packed: StorageBufferSpec('vec2<u32>', 'read'),
  /** per unit its first atom, first packed atom, first radius and radii; its origin and scale; its z, its quads' scale */
  units: StorageBufferSpec('vec4<u32>', 'read'),
  /** the units' radii by type */
  radii: StorageBufferSpec('f32', 'read'),
  atoms: StorageBufferSpec('vec4<f32>', 'read-write'),
};
export const GatherAtomsSchema = { ...GatherAtomPositionsSchema, groups: StorageBufferSpec('f32', 'read-write') };
export const GatherAtomQuadsSchema = { ...GatherAtomsSchema, quads: StorageBufferSpec('vec2<f32>', 'read-write') };

export const GatherAtomPositionsKernels: readonly KernelRequest[] = [
  { code: GatherAtomsKernel, schema: GatherAtomPositionsSchema, defines: { dGroups: false, dQuads: false } },
];
export const GatherAtomsKernels: readonly KernelRequest[] = [
  { code: GatherAtomsKernel, schema: GatherAtomsSchema, defines: { dGroups: true, dQuads: false } },
];
export const GatherAtomQuadsKernels: readonly KernelRequest[] = [
  { code: GatherAtomsKernel, schema: GatherAtomQuadsSchema, defines: { dGroups: true, dQuads: true } },
];

/** A unit of a field of packed atoms (several stacked along z): placed on the GPU, its groups its atoms' indices */
export interface PackedAtomsUnit {
  readonly atoms: PackedAtoms;
  /** the corner of its grid's box, its positions from there */
  readonly min: Vec3;
  /** its slab's z (Å) in the stacked grid */
  readonly z: number;
  /** the cells an Å of its quads' centers, where those are asked for */
  readonly quadScale?: readonly [x: number, y: number];
}

const UnitWords = 12;

/**
 * What `GatherAtomsKernel` reads for `units`, written before the commands of the field: their atoms from `store`, else
 * (none, or no room there) uploaded for this field into a `buffer`
 */
export function writePackedAtoms(
  compute: ComputeContext,
  units: readonly PackedAtomsUnit[],
  store: PackedAtomStore | undefined,
  buffer: (byteLength: number, label: string) => StorageBuffer,
) {
  let packed = store?.get(
    compute,
    units.map((u) => u.atoms),
  );
  if (!packed) {
    const starts: number[] = [];
    let count = 0;
    for (const { atoms } of units) {
      starts.push(count);
      count += atoms.count;
    }
    const b = buffer(count * PackedAtomBytes, 'gathered atoms');
    units.forEach(({ atoms }, k) => {
      if (atoms.count > 0) b.write(atoms.data.subarray(0, atoms.count * 4), starts[k] * PackedAtomBytes);
    });
    packed = { buffer: b, starts };
  }
  const words = new Uint32Array(units.length * UnitWords);
  const floats = new Float32Array(words.buffer);
  const radii: number[] = [];
  let first = 0;
  units.forEach(({ atoms, min, z, quadScale = NoQuads }, k) => {
    const o = k * UnitWords;
    words[o] = first;
    words[o + 1] = packed.starts[k];
    words[o + 2] = radii.length;
    words[o + 3] = atoms.radii.length;
    // from the box's corner here: in float64, as the positions are near it
    for (let a = 0; a < 3; ++a) floats[o + 4 + a] = atoms.origin[a] - min[a];
    floats[o + 7] = atoms.scale;
    floats[o + 8] = z;
    floats[o + 9] = quadScale[0];
    floats[o + 10] = quadScale[1];
    for (const r of atoms.radii) radii.push(r);
    first += atoms.count;
  });
  const unitBuffer = buffer(words.byteLength, 'gathered units');
  unitBuffer.write(words);
  const radiusBuffer = buffer(radii.length * 4, 'gathered radii');
  if (radii.length > 0) radiusBuffer.write(new Float32Array(radii));
  return {
    uUnitCount: ValueCell.create(units.length),
    packed: ValueCell.create(packed.buffer),
    units: ValueCell.create(unitBuffer),
    radii: ValueCell.create(radiusBuffer),
  };
}
const NoQuads = [0, 0] as const;
