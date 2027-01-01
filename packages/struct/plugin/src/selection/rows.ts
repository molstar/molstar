/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What was loaded as plain rows (plugin › Targets › Rows): the residues and the atoms of a place, for a page's own table,
// plot or count, which knows nothing of the engine. A row's `at` is a place: it goes back in wherever one is taken.

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { type Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { getNucleicOneLetterCode, getProteinOneLetterCode } from '@molstar/model/model/sequence/constants';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { StructureProperties as P } from '@molstar/model/model/structure/structure/properties';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import { toLoci } from '../loci.js';
import type { StructPlugin, StructPluginInternals } from '../plugin.js';
import type { Place } from './place.js';
import { nameOf } from './place.js';
import { placeOfStructure } from '../load/document-nodes.js';
import type { Where } from './types.js';
import type { StructTargetReader } from './reader.js';
import { isCopy } from './words.js';

export interface ResidueRow {
  /** In the author's numbers: a place, as `focus` or `color` take it. */
  readonly at: Place;
  /** `ARG`, `DA`, `REA`, `HOH`. */
  readonly name: string;
  /** Its letter in a sequence (`R`, `A`), `X` where it has none; of a polymer alone. */
  readonly code?: string;
  readonly kind: 'polymer' | 'ligand' | 'carbohydrate' | 'water';
  /** How many of its atoms are in the place asked for. */
  readonly atoms: number;
}

export interface AtomRow {
  readonly at: Place;
  /** `C`, `FE`. */
  readonly element: string;
  /** Where it lies in the picture, Å. */
  readonly position: readonly [x: number, y: number, z: number];
  /** Its B-factor; of a prediction, its confidence (pLDDT). */
  readonly b: number;
  readonly occupancy: number;
}

const Kinds: Readonly<Record<string, ResidueRow['kind']>> = {
  polymer: 'polymer',
  branched: 'carbohydrate',
  water: 'water',
};

type AtomLocation = StructureElement.Location<Unit.Atomic>;

/** Each atom of `where` in every structure that is shown, in the files' order; `structure`: what a place calls it. */
function* atomsAt(
  plugin: StructPlugin,
  where: Where,
): Iterable<{ l: AtomLocation; structure: string | undefined; place: Mat4 }> {
  const structures = plugin.models.scene.roots.value.flatMap((n) => (n.kind === 'structure' ? [n.id] : []));
  if (!structures.length) return;
  const targets = plugin.targets as StructTargetReader;
  const read = targets.readInput(where);
  const resolved = targets.resolve(read.structures ? read : { ...read, structures });
  const { engine } = (plugin as StructPluginInternals).host;
  for (const [ref, loci] of toLoci(plugin, resolved)) {
    const structure = nameOf(engine, loci.structure, ref);
    const l = StructureElement.Location.create(loci.structure) as AtomLocation;
    const place = placeOfStructure(plugin, ref);
    for (const { unit, indices } of loci.elements) {
      if (!Unit.isAtomic(unit)) continue;
      l.unit = unit;
      for (let i = 0, n = OrderedSet.size(indices); i < n; i++) {
        l.element = unit.elements[OrderedSet.getAt(indices, i)];
        yield { l, structure, place };
      }
    }
  }
}

function residuePlace(l: AtomLocation, structure: string | undefined): Place {
  const insertion = P.residue.pdbx_PDB_ins_code(l);
  return {
    chain: P.chain.auth_asym_id(l),
    residue: P.residue.auth_seq_id(l),
    ...(insertion ? { insertion } : {}),
    name: P.atom.label_comp_id(l),
    ...(isCopy(l.structure, l.unit) ? { copy: l.unit.conformation.operator.instanceId } : {}),
    ...(structure ? { structure } : {}),
  };
}

function letterOf(l: AtomLocation): string {
  const name = P.atom.label_comp_id(l);
  const isProtein = /peptide/i.test(P.entity.subtype(l));
  return isProtein ? getProteinOneLetterCode(name) : getNucleicOneLetterCode(name);
}

/** The residues of a place, all of them by default: each once, in the files' order. */
export function residueRows(plugin: StructPlugin, where: Where = 'all'): ResidueRow[] {
  const rows: { -readonly [K in keyof ResidueRow]: ResidueRow[K] }[] = [];
  // (a residue's atoms follow each other in its unit)
  let last: { readonly unit: Unit; readonly residue: number } | undefined;
  for (const { l, structure } of atomsAt(plugin, where)) {
    const residue = l.unit.residueIndex[l.element];
    if (last?.unit === l.unit && last.residue === residue) {
      rows[rows.length - 1].atoms++;
      continue;
    }
    last = { unit: l.unit, residue };
    const kind = Kinds[P.entity.type(l)] ?? 'ligand';
    rows.push({
      at: residuePlace(l, structure),
      name: P.atom.label_comp_id(l),
      ...(kind === 'polymer' ? { code: letterOf(l) } : {}),
      kind,
      atoms: 1,
    });
  }
  return rows;
}

/** The atoms of a place, all of them by default, where each lies in the picture. */
export function atomRows(plugin: StructPlugin, where: Where = 'all'): AtomRow[] {
  const rows: AtomRow[] = [];
  const v = Vec3();
  for (const { l, structure, place } of atomsAt(plugin, where)) {
    const alt = P.atom.label_alt_id(l);
    l.unit.conformation.position(l.element, v);
    // (the page's or a person's move is a cell of its own, over the atoms)
    Vec3.transformMat4(v, v, place);
    rows.push({
      at: { ...residuePlace(l, structure), atom: P.atom.auth_atom_id(l), ...(alt ? { alt } : {}) },
      element: P.atom.type_symbol(l),
      position: [v[0], v[1], v[2]],
      b: P.atom.B_iso_or_equiv(l),
      occupancy: P.atom.occupancy(l),
    });
  }
  return rows;
}
