/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A structure's selected atoms (plugin › Selection): `Sel`, by unit, copy on write, its loci and counts made when read;
// the span Shift+click extends along, and whether a new structure version keeps the same units. The live selection's
// (`model.ts`) part per structure.

import { Interval } from '@molstar/core/data/int/interval';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import type { UnitIndex } from '@molstar/model/model/structure/structure/element/util';
import { applyGranularity } from './pick.js';
import { countsOf } from './reader.js';
import type { Counts, Granularity, Ref } from './types.js';
import { isCopy, type Numbering, type ResidueRun, unitRuns } from './words.js';

export type Parts = ReadonlyMap<Ref, StructureElement.Loci>;

/**
 * A structure's selected atoms by unit, copy on write: an operation touches only the units of what it applies (a
 * toggle costs the residue, not the selection), the engine's `Loci` made when read (once a frame for the marks).
 */
export class Sel {
  #loci?: StructureElement.Loci;
  /** Residues and chains per unit, computed when read and kept for the units an edit did not touch. */
  readonly #unitCounts: Map<number, { residues: number; chains: number }>;
  /** Each unit's residue runs (the words', `words.ts`) in one numbering, kept as the counts are. */
  readonly #unitRuns: Map<number, readonly ResidueRun[]>;
  #runsNumbering: Numbering | undefined;
  private constructor(
    readonly structure: Structure,
    readonly units: ReadonlyMap<number, OrderedSet<UnitIndex>>,
    readonly atoms: number,
    unitCounts?: Map<number, { residues: number; chains: number }>,
    unitRuns?: { runs: Map<number, readonly ResidueRun[]>; numbering: Numbering | undefined },
  ) {
    this.#unitCounts = unitCounts ?? new Map();
    this.#unitRuns = unitRuns?.runs ?? new Map();
    this.#runsNumbering = unitRuns?.numbering;
  }

  static of(loci: StructureElement.Loci): Sel {
    const units = new Map<number, OrderedSet<UnitIndex>>();
    let atoms = 0;
    for (const e of loci.elements) {
      if (OrderedSet.size(e.indices) === 0) continue;
      const cur = units.get(e.unit.id);
      const next = cur ? OrderedSet.union(cur, e.indices) : e.indices;
      units.set(e.unit.id, next);
      atoms += OrderedSet.size(next) - (cur ? OrderedSet.size(cur) : 0);
    }
    return new Sel(loci.structure, units, atoms);
  }

  get loci(): StructureElement.Loci {
    if (this.#loci) return this.#loci;
    const s = this.structure;
    const ids = [...this.units.keys()].sort((a, b) => s.unitIndexMap.get(a) - s.unitIndexMap.get(b));
    return (this.#loci = StructureElement.Loci(
      s,
      ids.map((id) => ({ unit: s.unitMap.get(id), indices: this.units.get(id)! })),
    ));
  }

  /** Atoms, residues and chains: each unit counted once and kept (a toggle counts only the units it touched). */
  get counts(): Counts {
    let residues = 0;
    let chains = 0;
    for (const [id, indices] of this.units) {
      let c = this.#unitCounts.get(id);
      if (!c) {
        const unit = this.structure.unitMap.get(id);
        const counted = countsOf(StructureElement.Loci(this.structure, [{ unit, indices }]));
        c = { residues: counted.residues, chains: counted.chains };
        this.#unitCounts.set(id, c);
      }
      residues += c.residues;
      chains += c.chains;
    }
    return { atoms: this.atoms, residues, chains };
  }

  /** The residue runs in the structure's unit order: each unit walked once and kept (a toggle walks its units). */
  runs(numbering: Numbering): readonly ResidueRun[] {
    if (this.#runsNumbering !== numbering) {
      this.#unitRuns.clear();
      this.#runsNumbering = numbering;
    }
    const out: ResidueRun[] = [];
    for (const { unit, indices } of this.loci.elements) {
      let r = this.#unitRuns.get(unit.id);
      if (!r) {
        r = unitRuns(unit, indices, numbering, isCopy(this.structure, unit));
        this.#unitRuns.set(unit.id, r);
      }
      for (const x of r) out.push(x);
    }
    return out;
  }

  get isEmpty() {
    return this.atoms === 0;
  }

  /** Every element group of `loci` within this selection. */
  contains(loci: StructureElement.Loci): boolean {
    for (const e of loci.elements) {
      if (OrderedSet.size(e.indices) === 0) continue;
      const cur = this.units.get(e.unit.id);
      if (!cur || !OrderedSet.isSubset(cur, e.indices)) return false;
    }
    return true;
  }

  /**
   * Every part of `loci` within this selection on at least one copy (a unit of its invariant id): a target naming a
   * chain's copies at once (a band row standing for them) is selected where any copy has it (the toggle's test). A
   * target of one unit a copy: `contains`.
   */
  containsOnACopy(loci: StructureElement.Loci): boolean {
    // by invariant id: whether a copy holds its part (a later copy may, after one did not)
    const held = new Map<number, boolean>();
    for (const e of loci.elements) {
      if (OrderedSet.size(e.indices) === 0) continue;
      const id = e.unit.invariantId;
      if (held.get(id)) continue;
      const cur = this.units.get(e.unit.id);
      held.set(id, !!cur && OrderedSet.isSubset(cur, e.indices));
    }
    for (const h of held.values()) if (!h) return false;
    return true;
  }

  /** Exactly the atoms of `loci`. */
  equals(loci: StructureElement.Loci): boolean {
    return loci.structure === this.structure && StructureElement.Loci.size(loci) === this.atoms && this.contains(loci);
  }

  union(loci: StructureElement.Loci): Sel {
    return this.#edit(loci, (cur, x) => (cur ? OrderedSet.union(cur, x) : x));
  }

  subtract(loci: StructureElement.Loci): Sel {
    return this.#edit(loci, (cur, x) => (cur ? OrderedSet.subtract(cur, x) : undefined));
  }

  intersect(loci: StructureElement.Loci): Sel {
    const units = new Map<number, OrderedSet<UnitIndex>>();
    let atoms = 0;
    for (const e of loci.elements) {
      const cur = this.units.get(e.unit.id);
      if (!cur) continue;
      const next = OrderedSet.intersect(cur, e.indices);
      const n = OrderedSet.size(next);
      if (n) {
        units.set(e.unit.id, next);
        atoms += n;
      }
    }
    return atoms === this.atoms ? this : new Sel(this.structure, units, atoms);
  }

  /** Only the units `loci` names change (`new Map` copies natively); nothing changed: this one. */
  #edit(
    loci: StructureElement.Loci,
    f: (cur: OrderedSet<UnitIndex> | undefined, x: OrderedSet<UnitIndex>) => OrderedSet<UnitIndex> | undefined,
  ): Sel {
    let units: Map<number, OrderedSet<UnitIndex>> | undefined;
    let counts: Map<number, { residues: number; chains: number }> | undefined;
    let runs: Map<number, readonly ResidueRun[]> | undefined;
    let atoms = this.atoms;
    for (const e of loci.elements) {
      const cur = (units ?? this.units).get(e.unit.id);
      const next = f(cur, e.indices);
      const before = cur ? OrderedSet.size(cur) : 0;
      const after = next ? OrderedSet.size(next) : 0;
      // union only grows and subtraction only shrinks: the same size is the same set
      if (after === before) continue;
      units ??= new Map(this.units);
      counts ??= new Map(this.#unitCounts);
      runs ??= new Map(this.#unitRuns);
      if (after) units.set(e.unit.id, next!);
      else units.delete(e.unit.id);
      counts.delete(e.unit.id);
      runs.delete(e.unit.id);
      atoms += after - before;
    }
    return units
      ? new Sel(this.structure, units, atoms, counts, { runs: runs!, numbering: this.#runsNumbering })
      : this;
  }
}

/** Every unit of `loci` is in `s` with the same model and invariant id (a new version of the same units). */
export function sameUnits(loci: StructureElement.Loci, s: Structure): boolean {
  for (const e of loci.elements) {
    const u = s.unitMap.has(e.unit.id) ? s.unitMap.get(e.unit.id) : undefined;
    if (!u || u.model !== e.unit.model || u.invariantId !== e.unit.invariantId) return false;
  }
  return true;
}

/**
 * From the last pick to `to` along the structure's order, at `g` (Shift+click), unit by unit: in a unit both picks
 * have, every element between them; a unit of `to` the last pick lacks, `to`'s part alone (a plain add). A pick on
 * every copy (a band row standing for a chain's copies) spans on every copy.
 */
export function spanBetween(
  from: StructureElement.Loci,
  to: StructureElement.Loci,
  g: Granularity,
): StructureElement.Loci {
  if (!from.elements.length || !to.elements.length) return to;
  // the last pick's parts by unit (one, or a copy each): read once, not searched per part
  const fromOf = new Map<number, OrderedSet<UnitIndex>>();
  for (const a of from.elements) fromOf.set(a.unit.id, a.indices);
  const elements: StructureElement.Loci['elements'][0][] = [];
  let whole = true;
  let spanned = false;
  for (const b of to.elements) {
    const a = fromOf.get(b.unit.id);
    if (!a || !OrderedSet.size(a) || !OrderedSet.size(b.indices)) {
      elements.push(b);
      continue;
    }
    const lo = Math.min(OrderedSet.min(a), OrderedSet.min(b.indices));
    const hi = Math.max(OrderedSet.max(a), OrderedSet.max(b.indices));
    elements.push({
      unit: b.unit,
      indices: Interval.ofRange(lo as UnitIndex, hi as UnitIndex) as OrderedSet<UnitIndex>,
    });
    spanned = true;
    if (whole && !(g === 'residue' && wholeResidueEnds(b.unit, lo, hi))) whole = false;
  }
  if (!spanned) return to;
  const span = StructureElement.Loci(to.structure, elements);
  // ends already on whole residues (a pick at the residue level, the hover's): the range is the level's as it is, so
  // no expansion is made (a Shift hover's every move would copy the whole range, plugin › Performance)
  if (g === 'element' || whole) return span;
  return applyGranularity(span, g);
}

/** Whether `lo` starts a residue and `hi` ends one in `unit` (its unit indices): an atomic unit's residues. */
function wholeResidueEnds(unit: StructureElement.Loci['elements'][0]['unit'], lo: number, hi: number): boolean {
  if (!Unit.isAtomic(unit)) return false;
  const { elements, residueIndex } = unit;
  const r = (i: number) => residueIndex[elements[i]];
  return (lo === 0 || r(lo - 1) !== r(lo)) && (hi === elements.length - 1 || r(hi + 1) !== r(hi));
}
