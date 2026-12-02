/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A structure's facts for presets (plugin › Presets): counts, entity kinds, gaps, carbohydrates, a confidence score,
// the experiment and the source format, the space group, the size class by the configured thresholds. One pass over the structure's models, cached by the
// scene node's version (`LookFactsCache`).

import { SpacegroupCell } from '@molstar/core/math/geometry';
import { ModelSymmetry } from '@molstar/model/formats/structure/property/symmetry';
import { Model } from '@molstar/model/model/structure/model/model';
import { Structure } from '@molstar/model/model/structure/structure/structure';
import { MmcifFormat } from '@molstar/model/formats/structure/mmcif';
import { Sequence } from '@molstar/model/model/sequence/sequence';
import type { PolymerLengths, StructureFacts, StructureSize } from '../features/look/presets.js';
import type { SizeThresholds } from './look-config.js';
import type { Ref } from './scene-types.js';

const Sizes: readonly StructureSize[] = ['small', 'medium', 'large', 'huge', 'gigantic'];

/** Entities in at least this many copies, of at least this many kinds: a mesoscale model (the engine's notion). */
const MesoscaleEntities = 50;

type Category = { _rowCount?: number; mode?: { value(i: number): string } } | undefined;

/**
 * Whether a model carries a per-residue confidence score (a predicted model's, F-LOAD-1), read from its source data:
 * ModelCIF's local QA metric values (Model Archive, AlphaFold DB's mmCIF), a ModelCIF metric declared local (its values
 * elsewhere), or an AlphaFold DB entry (`AF-…`: the pLDDT in the B-factor column, its PDB files carrying no metric).
 */
export function hasConfidenceScore(structure: Structure): boolean {
  for (const m of structure.models) {
    const db = (m.sourceData as { data?: { db?: Record<string, Category> } }).data?.db;
    if ((db?.ma_qa_metric_local?._rowCount ?? 0) > 0) return true;
    const metric = db?.ma_qa_metric;
    for (let i = 0; i < (metric?._rowCount ?? 0); i++) if (metric?.mode?.value(i) === 'local') return true;
    if (/^AF-/i.test(m.entryId)) return true;
  }
  return false;
}

export function structureFacts(structure: Structure, thresholds: SizeThresholds | 'engine'): StructureFacts {
  const kinds = new Set<string>();
  let entities = 0;
  for (const m of structure.models) {
    const types = m.entities.data.type;
    for (let i = 0; i < m.entities.data._rowCount; i++) kinds.add(types.value(i));
    entities += m.entities.data._rowCount;
  }
  const symmetry = ModelSymmetry.Provider.get(structure.models[0]);
  const cell = symmetry?.spacegroup.cell;
  const size = Structure.getSize(structure, thresholds === 'engine' ? Structure.DefaultSizeThresholds : thresholds);
  return {
    atoms: structure.elementCount,
    residues: structure.atomicResidueCount,
    polymerResidues: structure.polymerResidueCount,
    polymerGaps: structure.polymerGapCount,
    entityKinds: [...kinds],
    hasCarbohydrates: kinds.has('branched'),
    hasConfidence: hasConfidenceScore(structure),
    pdbEntry: structure.models.length === 1 && Model.hasPdbId(structure.models[0]),
    experiment: experimentOf(structure.models[0]),
    sourceFormat: structure.models[0]?.sourceData.kind ?? '',
    polymerUnits: polymerUnits(structure),
    polymerLengths: polymerLengths(structure),
    categories: categoriesOf(structure.models[0]),
    ...(cell && !SpacegroupCell.isZero(cell) ? { spaceGroup: symmetry.spacegroup.name } : {}),
    models: structure.models.length,
    mesoscale: entities >= MesoscaleEntities && structure.units.length >= MesoscaleEntities,
    coarse: structure.isCoarseGrained,
    size: Sizes[size],
  };
}

/** The model's experiment (the engine's reads of its methods), none for no model. */
function experimentOf(m: Model | undefined): StructureFacts['experiment'] {
  if (!m) return { xray: false, nmr: false, densityMap: false };
  return { xray: Model.isFromXray(m), nmr: Model.isFromNmr(m), densityMap: Model.probablyHasDensityMap(m) };
}

/** The longest entity sequence of each polymer kind over the structure's models (entities, not chains: cheap). */
export function polymerLengths(structure: Structure): PolymerLengths {
  let protein = 0;
  let nucleic = 0;
  for (const m of structure.models) {
    for (const e of m.sequence.sequences) {
      const { kind, length } = e.sequence;
      if (kind === Sequence.Kind.Protein) protein = Math.max(protein, length);
      else if (kind === Sequence.Kind.DNA || kind === Sequence.Kind.RNA) nucleic = Math.max(nucleic, length);
    }
  }
  return { protein, nucleic };
}

const NoCategories: readonly string[] = [];

/** The model's mmCIF categories, none for another format. */
export function categoriesOf(m: Model | undefined): readonly string[] {
  return m && MmcifFormat.is(m.sourceData) ? m.sourceData.data.frame.categoryNames : NoCategories;
}

function polymerUnits(structure: Structure): number {
  let n = 0;
  for (const u of structure.units) if (u.polymerElements.length > 0) n++;
  return n;
}

/** Facts per structure, kept for one version of its node. */
export class LookFactsCache {
  readonly #cache = new Map<Ref, { version: number; facts: StructureFacts }>();

  get(ref: Ref, version: number, compute: () => StructureFacts): StructureFacts {
    const hit = this.#cache.get(ref);
    if (hit && hit.version === version) return hit.facts;
    const facts = compute();
    this.#cache.set(ref, { version, facts });
    return facts;
  }

  /** Structures no longer in the scene. */
  retain(refs: ReadonlySet<Ref>) {
    for (const ref of this.#cache.keys()) if (!refs.has(ref)) this.#cache.delete(ref);
  }
}
