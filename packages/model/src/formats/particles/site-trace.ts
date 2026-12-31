/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { DefaultAssetManager } from '@molstar/core/util/assets';
import { hash3 } from '@molstar/core/data/util';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { RuntimeContext } from '@molstar/core/task/execution/runtime-context';
import { type ParticleSiteResidues, ParticleSites, ParticleSiteTrace } from '../../model/particles/particle-list.js';
import { type Structure, Unit } from '../../model/structure.js';
import { MoleculeType, SecondaryStructureType } from '../../model/structure/model/types.js';
import { getElementMoleculeType } from '../../model/structure/util.js';
import { getClosedPolymerTraceFrames } from '../../props/computed/polymer-trace/frames.js';
import { SecondaryStructureProvider } from '../../props/computed/secondary-structure.js';

const { Kind } = ParticleSiteTrace;
const { Flag } = SecondaryStructureType;

/**
 * The kind of a point drawn as `shape` (the frames' kind), of a residue of secondary structure `type`: what the
 * secondary structure theme colors it by. A nucleic residue's is its acid, also where a file calls it a protein's helix
 * or strand (the theme's color then: a kind is drawn as one shape), and a peptide nucleic acid's RNA (the theme has no
 * color for it)
 */
function getKind(shape: number, type: SecondaryStructureType, isDna: boolean): number {
  const is = SecondaryStructureType.is;
  if (shape === Kind.Nucleic) return isDna ? Kind.Dna : Kind.Nucleic;
  if (shape === Kind.Helix) {
    return is(type, Flag.Helix3Ten) ? Kind.Helix3Ten : is(type, Flag.HelixPi) ? Kind.HelixPi : Kind.Helix;
  }
  if (shape === Kind.Coil) return is(type, Flag.Bend) ? Kind.Bend : is(type, Flag.Turn) ? Kind.Turn : Kind.Coil;
  return shape;
}

/**
 * The trace of `structure`'s polymers for its sites (`ParticleSites.trace`): its units' frames one after the other
 * (`units` of them, all by default), in the structure's frame (its sites' where they are its atoms as they are).
 * Helices as ribbons (a trace is one shape), a part of a chain closed at its ends. The secondary structure attached: the
 * file's, else computed
 */
export async function createStructureSiteTrace(
  runtime: RuntimeContext,
  structure: Structure,
  units: ReadonlyArray<Unit> = structure.units,
): Promise<ParticleSiteTrace> {
  await SecondaryStructureProvider.attach({ runtime, assetManager: new DefaultAssetManager() }, structure);
  const secondaryStructure = SecondaryStructureProvider.get(structure).value;
  const all = units.map((unit) => getClosedPolymerTraceFrames(unit, structure));
  let count = 0;
  for (const f of all) count += f.count;
  // a point's residue: its polymer element's (the frames in their order); none of a coarse unit's, nor where unknown
  const names = [''];
  const indexOf = new Map([
    ['', 0],
    ['UNK', 0],
  ]);
  const residues: ParticleSiteResidues = { names, indices: new Uint16Array(count) };
  const trace: ParticleSiteTrace = {
    count,
    positions: new Float32Array(count * 3),
    directions: new Float32Array(count * 3),
    kinds: new Uint8Array(count),
    caps: new Uint8Array(count),
    before: new Uint8Array(count),
    after: new Uint8Array(count),
    residues,
  };
  let o = 0;
  for (let u = 0; u < all.length; ++u) {
    const f = all[u];
    const unit = units[u];
    if (Unit.isAtomic(unit)) {
      const { label_comp_id } = unit.model.atomicHierarchy.atoms;
      for (let i = 0; i < f.count; ++i) {
        const name = label_comp_id.value(unit.polymerElements[i]);
        let index = indexOf.get(name);
        if (index === undefined) {
          index = names.push(name) - 1;
          indexOf.set(name, index);
        }
        residues.indices[o + i] = index;
      }
    }
    trace.positions.set(f.positions.subarray(0, f.count * 3), o * 3);
    trace.directions.set(f.directions.subarray(0, f.count * 3), o * 3);
    trace.kinds.set(f.kinds.subarray(0, f.count), o);
    if (Unit.isAtomic(unit)) {
      const s = secondaryStructure?.get(unit.invariantId);
      for (let i = 0; i < f.count; ++i) {
        const element = unit.polymerElements[i];
        const type = s ? s.type[s.getIndex(unit.residueIndex[element])] : SecondaryStructureType.create(Flag.None);
        const isDna = f.kinds[i] === Kind.Nucleic && getElementMoleculeType(unit, element) === MoleculeType.DNA;
        trace.kinds[o + i] = getKind(f.kinds[i], type, isDna);
      }
    }
    trace.caps.set(f.caps.subarray(0, f.count), o);
    trace.before.set(f.before.subarray(0, f.count), o);
    trace.after.set(f.after.subarray(0, f.count), o);
    o += f.count;
  }
  return trace;
}

/**
 * `sites` with the trace of `units` of `structure` (`createStructureSiteTrace`) and by it their kinds: a site its
 * residue's point's. A site is of the residue of the atom at its place (the sites atoms of `structure` as they are, in
 * any order); of none where there is none or its residue has no point (a ligand, water). As they are without polymers. Not of
 * quantized sites: their places are not the atoms'
 */
export async function withStructureSiteTrace(
  runtime: RuntimeContext,
  sites: ParticleSites,
  structure: Structure,
  units: ReadonlyArray<Unit> = structure.units,
): Promise<ParticleSites> {
  if (sites.quantized) throw new Error('Sites as they are, not quantized, are needed to find their atoms.');
  const trace = await createStructureSiteTrace(runtime, structure, units);
  if (trace.count === 0) return sites;
  // the sites by place: the first of a hash, then the next of it
  const n = sites.count;
  const p = Vec3();
  const first = new Map<number, number>();
  const next = new Int32Array(n).fill(-1);
  const bits = new Float32Array(3);
  const words = new Int32Array(bits.buffer);
  const hashOf = (x: number, y: number, z: number) => {
    // no negative zero
    bits[0] = x + 0;
    bits[1] = y + 0;
    bits[2] = z + 0;
    return hash3(words[0], words[1], words[2]);
  };
  for (let i = 0; i < n; ++i) {
    ParticleSites.getPosition(sites, i, p);
    const h = hashOf(p[0], p[1], p[2]);
    next[i] = first.get(h) ?? -1;
    first.set(h, i);
  }
  const kinds = new Uint8Array(n);
  let o = 0;
  for (const unit of units) {
    const { polymerElements, elements, conformation } = unit;
    if (Unit.isAtomic(unit)) {
      const { residueIndex } = unit;
      const kindOf = new Map<number, number>();
      for (let i = 0; i < polymerElements.length; ++i) {
        kindOf.set(residueIndex[polymerElements[i]], trace.kinds[o + i] + 1);
      }
      for (let i = 0; i < elements.length; ++i) {
        const kind = kindOf.get(residueIndex[elements[i]]);
        if (kind === undefined) continue;
        const x = Math.fround(conformation.x(elements[i]));
        const y = Math.fround(conformation.y(elements[i]));
        const z = Math.fround(conformation.z(elements[i]));
        for (let s = first.get(hashOf(x, y, z)) ?? -1; s >= 0; s = next[s]) {
          ParticleSites.getPosition(sites, s, p);
          if (p[0] === x && p[1] === y && p[2] === z) kinds[s] = kind;
        }
      }
    }
    o += polymerElements.length;
  }
  return ParticleSites.withTrace({ ...sites, kinds }, trace);
}
