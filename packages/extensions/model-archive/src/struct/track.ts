/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The confidence track (the package's `_spec`, Plugin part; plugin › Sequence › Tracks): each residue's pLDDT under
// the letters, a Seq* `color` layer over its own annotation (a value a position of each polymer entity's sequence,
// `/data/e<entity>`), colored by the confidence theme's four fixed bands. A structure with no pLDDT draws nothing.

import type { Structure } from '@molstar/model/model/structure';
import { type ResidueIndex, Unit } from '@molstar/model/model/structure';
import { PlddtBands } from '../quality-assessment/plddt-bands.js';
import { QualityAssessment } from '../quality-assessment/prop.js';

const hex = (c: number) => `#${c.toString(16).padStart(6, '0')}`;

/** The bands as Seq*'s discrete palette over the value: each band's color from its lower bound. */
export const ConfidenceTheme = {
  theme: 'field_palette',
  params: {
    field: 'value',
    palette: {
      kind: 'discrete',
      mode: 'absolute',
      colors: [...PlddtBands].reverse().map((b) => [hex(b.color), Number.isFinite(b.above) ? b.above : 0]),
    },
  },
} as const;

/**
 * The track's layer for a structure: a value a residue of each polymer entity (its first chain's; a copy's are the
 * same model's), `index` its `label_seq_id - 1` (the band's positions); none when the structure has no pLDDT.
 */
export function confidenceLayer(structure: Structure | undefined): Readonly<Record<string, unknown>> {
  if (!structure) throw new Error('no structure');
  const target: string[] = [];
  const index: number[] = [];
  const value: number[] = [];
  const seen = new Set<string>();
  for (const u of structure.units) {
    if (!Unit.isAtomic(u) || !u.elements.length) continue;
    const model = u.model;
    const metric = QualityAssessment.fromModel(model).local.find((m) => m.kind === 'pLDDT');
    if (!metric?.values.size) continue;
    const scale = metric.domain?.[1] === 1 ? 100 : 1;
    const h = model.atomicHierarchy;
    const e = h.index.getEntityFromChain(u.chainIndex[u.elements[0]]);
    if (model.entities.data.type.value(e) !== 'polymer') continue;
    const key = `${model.id}:${e}`;
    if (seen.has(key)) continue;
    seen.add(key);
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
      target.push(`/data/e${e}`);
      index.push(p);
      value.push(v * scale);
    }
  }
  return {
    type: 'color',
    color: ConfidenceTheme,
    annotation: { geometry: 'values', value: { target, index, value } },
  };
}
