/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A model's PAE as the pane's matrix (the package's `_spec`, Plugin part): a ModelCIF's pairwise metric (the model's own
// file or its associated one), or AlphaFold DB's JSON over the model's polymer residues; with the residues' pLDDT for
// the strips and the confidence track. Plain reads of the model: no engine, no fetch.

import type { CifFrame } from '@molstar/io/reader/cif';
import { MmcifFormat } from '@molstar/model/formats/structure/mmcif';
import type { ChainIndex, Model, ResidueIndex } from '@molstar/model/model/structure';
import { AtomicHierarchy } from '@molstar/model/model/structure/model/properties/atomic';
import type { PaeMatrix, PaeResidue } from '../pae/data.js';
import { QualityAssessment } from '../quality-assessment/prop.js';
import { readPaeJson } from './afdb.js';

/** A residue of the model as the matrix names it (author numbering, what targets read). */
function residueOf(model: Model, r: ResidueIndex): PaeResidue {
  const h = model.atomicHierarchy;
  const c = AtomicHierarchy.residueChainIndex(h, r);
  return {
    chain: h.chains.auth_asym_id.value(c),
    seq: h.residues.auth_seq_id.value(r),
    insCode: h.residues.pdbx_PDB_ins_code.value(r) ?? '',
    name: h.atoms.label_comp_id.value(h.residueAtomSegments.offsets[r]),
  };
}

/** The model's polymer residues in order (what AlphaFold DB's matrix covers, and its size). */
export function polymerResidues(model: Model): ResidueIndex[] {
  const h = model.atomicHierarchy;
  const types = model.entities.data.type;
  const out: ResidueIndex[] = [];
  for (let c = 0 as ChainIndex, n = h.chains._rowCount; c < n; c++) {
    const e = h.index.getEntityFromChain(c);
    if (e < 0 || types.value(e) !== 'polymer') continue;
    for (
      let r = AtomicHierarchy.chainStartResidueIndex(h, c), end = AtomicHierarchy.chainEndResidueIndexExcl(h, c);
      r < end;
      r++
    )
      out.push(r as ResidueIndex);
  }
  return out;
}

/** The residues' pLDDT (0–100, NaN where none) from the model's local metric; undefined when it has none. */
export function plddtOf(model: Model, residues: readonly ResidueIndex[]): Float32Array | undefined {
  const metric = QualityAssessment.fromModel(model).local.find((m) => m.kind === 'pLDDT');
  if (!metric?.values.size) return undefined;
  // a metric in [0, 1] is scaled to the bands' 0–100
  const scale = metric.domain?.[1] === 1 ? 100 : 1;
  const out = new Float32Array(residues.length).fill(Number.NaN);
  residues.forEach((r, k) => {
    const v = metric.values.get(r);
    if (typeof v === 'number') out[k] = v * scale;
  });
  return out;
}

/** Whether a model's own file lists a PAE metric (read once a model, without its N² rows). */
export function carriesPae(model: Model): boolean {
  return (
    MmcifFormat.is(model.sourceData) &&
    QualityAssessment.findModelArchiveCIFPAEMetrics(model.sourceData.data.frame).length > 0
  );
}

/** A ModelCIF frame's PAE metrics (id, name), in the file's order (the pane's metric choice). */
export function paeMetrics(frame: CifFrame): readonly { readonly id: number; readonly name: string }[] {
  return QualityAssessment.findModelArchiveCIFPAEMetrics(frame);
}

/**
 * A PAE metric of a ModelCIF frame (the model's own, or its associated file's) over the model, by id (none: the first);
 * none without one.
 */
export function cifMatrix(model: Model, frame: CifFrame, metricId?: number): PaeMatrix | undefined {
  const metrics = QualityAssessment.findModelArchiveCIFPAEMetrics(frame);
  const found = metrics.find((m) => m.id === metricId) ?? metrics[0];
  if (!found) return undefined;
  const metric = QualityAssessment.pairwiseMetricFromModelArchiveCIF(model, frame, found.id);
  if (!metric) return undefined;
  const [lo, hi] = metric.residueRange;
  if (hi < lo) return undefined;
  const size = hi - lo + 1;
  const values = new Float32Array(size * size).fill(Number.NaN);
  for (let i = 0; i < size; i++) {
    const row = metric.values[(lo + i) as ResidueIndex];
    if (!row) continue;
    for (let j = 0; j < size; j++) {
      const v = row[(lo + j) as ResidueIndex];
      if (typeof v === 'number') values[i * size + j] = v;
    }
  }
  const residues = Array.from({ length: size }, (_, k) => (lo + k) as ResidueIndex);
  return {
    name: metric.name,
    size,
    values,
    max: metric.valueRange[1],
    residues: residues.map((r) => residueOf(model, r)),
    plddt: plddtOf(model, residues),
  };
}

/** A model's own PAE (its file's pairwise metric); none without one. */
export function ownMatrix(model: Model, metric?: number): PaeMatrix | undefined {
  return MmcifFormat.is(model.sourceData) ? cifMatrix(model, model.sourceData.data.frame, metric) : undefined;
}

/** AlphaFold DB's JSON over the model's polymer residues; a message when it is no PAE or does not fit the model. */
export function jsonMatrix(model: Model, json: unknown): PaeMatrix | string {
  const p = readPaeJson(json);
  if (typeof p === 'string') return p;
  const residues = polymerResidues(model);
  if (residues.length !== p.size)
    return `the PAE has ${p.size} residues, the model ${residues.length} polymer residues`;
  return {
    name: 'PAE',
    size: p.size,
    values: p.values,
    max: p.max,
    residues: residues.map((r) => residueOf(model, r)),
    plddt: plddtOf(model, residues),
  };
}
