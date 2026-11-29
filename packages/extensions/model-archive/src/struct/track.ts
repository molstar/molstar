/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The confidence track (the package's `_spec`, Plugin part; plugin › Sequence › Tracks): each residue's pLDDT under
// the letters, a Seq* `values` layer over a list a polymer entity (the band's description makes the values nodes on the
// entities' sequences), colored by the confidence theme's four bands (Seq*'s `binned` palette over the value; a score
// on a band's edge by the theme's rule, `confidenceValue`). A structure with no pLDDT draws nothing.

import type { Structure } from '@molstar/model/model/structure';
import { type ResidueIndex, Unit } from '@molstar/model/model/structure';
import type { SequenceTrackLayer } from '@molstar/struct-plugin/spec';
import { PlddtBands } from '../quality-assessment/plddt-bands.js';
import { QualityAssessment } from '../quality-assessment/prop.js';

const hex = (c: number) => `#${c.toString(16).padStart(6, '0')}`;

/** The bands as Seq*'s binned palette over the value, from the lowest (edges 0, 50, 70, 90, 100). */
export const ConfidenceColor = {
  kind: 'field',
  params: {
    name: 'value',
    palette: {
      kind: 'binned',
      params: {
        edges: [
          0,
          ...[...PlddtBands]
            .reverse()
            .slice(1)
            .map((b) => b.above),
          100,
        ],
        colors: [...PlddtBands].reverse().map((b) => hex(b.color)),
      },
    },
  },
} as const;

const BandEdges: ReadonlySet<number> = new Set(PlddtBands.map((b) => b.above).filter(Number.isFinite));

/**
 * A score as the binned palette reads it: the theme's rule is a band's `above` (a score of exactly 90 is Confident, 70
 * Low, 50 Very low) and the palette's bins are closed with the highest taking a shared edge, so a score on an edge is put
 * one step below it.
 */
export function confidenceValue(score: number): number {
  return BandEdges.has(score) ? score - score * Number.EPSILON : score;
}

/**
 * The track's layer for a structure: a value a position of each polymer entity's sequence (its first chain's; a copy's
 * are the same model's), the position its `label_seq_id - 1`, NaN where a residue has none; none when it has no pLDDT.
 */
export function confidenceLayer(structure: Structure | undefined): SequenceTrackLayer {
  if (!structure) throw new Error('no structure');
  const values = new Map<number, number[]>();
  for (const u of structure.units) {
    if (!Unit.isAtomic(u) || !u.elements.length) continue;
    const model = u.model;
    const metric = QualityAssessment.fromModel(model).local.find((m) => m.kind === 'pLDDT');
    if (!metric?.values.size) continue;
    const scale = metric.domain?.[1] === 1 ? 100 : 1;
    const h = model.atomicHierarchy;
    const e = h.index.getEntityFromChain(u.chainIndex[u.elements[0]]);
    if (model.entities.data.type.value(e) !== 'polymer' || values.has(e)) continue;
    const list: number[] = [];
    values.set(e, list);
    const seqIds = h.residues.label_seq_id;
    const offsets = h.residueAtomSegments.index;
    let last = -1;
    for (let k = 0; k < u.elements.length; k++) {
      const r = offsets[u.elements[k]] as ResidueIndex;
      if (r === last) continue;
      last = r;
      const v = metric.values.get(r);
      const p = seqIds.value(r) - 1;
      if (typeof v !== 'number' || p < 0) continue;
      while (list.length < p) list.push(Number.NaN);
      list[p] = confidenceValue(v * scale);
    }
  }
  return { type: 'values', color: ConfidenceColor, values };
}
