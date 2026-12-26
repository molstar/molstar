/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The quality's hover line and query symbols (the package's `_spec`, Plugin part, v5's options): v5's `showTooltip`
// line ("pLDDT: 92.3 (Very high)", a residues' average when several) as a label provider, and the residue's pLDDT and
// QMEAN as query symbols (the "Confident pLDDT" keyword's). Read from the model's ModelCIF metrics, once a model: no
// property to attach first.

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import type { Model, ResidueIndex, StructureElement } from '@molstar/model/model/structure';
import { Unit } from '@molstar/model/model/structure';
import { QuerySymbolRuntime } from '@molstar/model/script/runtime/query/compiler';
import { CustomPropSymbol } from '@molstar/struct-query-language/language/symbol';
import { Type } from '@molstar/struct-query-language/language/type';
import { escapeHtml, type LabelProvider } from '@molstar/struct-plugin';
import { PlddtBands } from '../quality-assessment/plddt-bands.js';
import { QualityAssessment } from '../quality-assessment/prop.js';
import { QualityLabelId, QualitySymbols } from './types.js';

const Read = new WeakMap<Model, QualityAssessment>();
/** A model's metrics, read once. */
export function qualityOf(model: Model): QualityAssessment {
  let q = Read.get(model);
  if (!q) Read.set(model, (q = QualityAssessment.fromModel(model)));
  return q;
}

/** What a pLDDT metric's values are times to be 0 to 100 (ModelCIF's `pLDDT in [0,1]`). */
const plddtScale = (m: QualityAssessment.Local) => (m.domain?.[1] === 1 ? 100 : 1);

/** A residue's pLDDT, 0 to 100: its model's first pLDDT metric's. */
export function plddtAt({ unit, element }: StructureElement.Location): number | undefined {
  if (!Unit.isAtomic(unit)) return undefined;
  const metric = qualityOf(unit.model).local.find((m) => m.kind === 'pLDDT');
  const v = metric?.values.get(unit.residueIndex[element]);
  return v === undefined ? undefined : v * plddtScale(metric!);
}

/** A pLDDT (0 to 100) in words, the hover line's and the confidence track's: one decimal, its band ("92.3", "Very high"). */
export function plddtWords(score: number): { readonly value: string; readonly band: string } {
  const band = PlddtBands.find((b) => score > b.above) ?? PlddtBands[PlddtBands.length - 1];
  return { value: score.toFixed(1), band: band.label };
}

/** v5's quality line: each local metric's value (its average over the residues), on by default (`showTooltip`). */
export const QualityLabel: LabelProvider = {
  id: QualityLabelId,
  priority: 5,
  line(_t, ctx) {
    const loci = ctx.loci();
    if (!loci) return undefined;
    const sums = new Map<QualityAssessment.Local, { sum: number; residues: Set<string> }>();
    for (const { unit, indices } of loci.elements) {
      if (!Unit.isAtomic(unit)) continue;
      const metrics = qualityOf(unit.model).local;
      if (!metrics.length) continue;
      const residueOf = unit.model.atomicHierarchy.residueAtomSegments.index;
      OrderedSet.forEach(indices, (i) => {
        const r = residueOf[unit.elements[i]];
        for (const m of metrics) {
          const v = m.values.get(r);
          if (v === undefined) continue;
          let a = sums.get(m);
          if (!a) sums.set(m, (a = { sum: 0, residues: new Set() }));
          const key = `${unit.id}:${r}`;
          if (a.residues.has(key)) continue;
          a.residues.add(key);
          a.sum += v;
        }
      });
    }
    if (!sums.size) return undefined;
    const parts = [...sums].map(([m, { sum, residues }]) => {
      const avg = sum / residues.size;
      const name = escapeHtml(m.type !== m.name ? `${m.name} (${m.type})` : m.name);
      const count = residues.size > 1 ? ` <small>(${residues.size} residues avg.)</small>` : '';
      if (m.kind !== 'pLDDT') return `${name}${count}: ${avg.toFixed(2)}`;
      const { value, band } = plddtWords(avg * plddtScale(m));
      return `${name}${count}: ${value} <small>(${band})</small>`;
    });
    return { text: parts.join(' · '), format: 'html' };
  },
};

/** A residue's default metric of a kind, as a query symbol (-1 where it has none). */
function metricSymbol(id: string, kind: 'pLDDT' | 'qmean') {
  const [ns, name] = [id.slice(0, id.indexOf('.')), id.slice(id.indexOf('.') + 1)];
  return QuerySymbolRuntime.Dynamic(CustomPropSymbol(ns, name, Type.Num), (ctx) => {
    const { unit, element } = ctx.element;
    if (!Unit.isAtomic(unit)) return -1;
    const q = qualityOf(unit.model);
    const values = kind === 'pLDDT' ? q.pLDDT : q.qmean;
    return values?.get(unit.model.atomicHierarchy.residueAtomSegments.index[element] as ResidueIndex) ?? -1;
  });
}

/** The query symbols the loaded part registers (`QualitySymbols`). */
export const QualityQuerySymbols = [
  metricSymbol(QualitySymbols.plddt, 'pLDDT'),
  metricSymbol(QualitySymbols.qmean, 'qmean'),
];
