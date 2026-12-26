/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// v5's hover lines of the validation report (geometry quality, density fit, random coil index), apart from its behavior
// so Struct*'s part reads them without the v5 plugin.

import { OrderedSet } from '@molstar/core/data/int';
import { cantorPairing } from '@molstar/core/data/util';
import type { Loci } from '@molstar/model/model/loci';
import { ValidationReportProvider } from './prop.js';

/** A residue's (or an atom's) issues in words, the hover line's and the sequence track's. */
export const issuesText = (names: Iterable<string>) => [...names].join(', ') || 'no issues';
/** A score in words (RSRZ, RSCC, random coil index), the hover lines' and the sequence tracks'. */
export const scoreText = (value: number) => value.toFixed(2);

export function geometryQualityLabel(loci: Loci): string | undefined {
  if (loci.kind === 'element-loci') {
    if (loci.elements.length === 0) return;

    if (loci.elements.length === 1 && OrderedSet.size(loci.elements[0].indices) === 1) {
      const { unit, indices } = loci.elements[0];

      const validationReport = ValidationReportProvider.get(unit.model).value;
      if (!validationReport) return;
      if (!unit.model.customProperties.hasReference(ValidationReportProvider.descriptor)) return;

      const { bondOutliers, angleOutliers } = validationReport;
      const eI = unit.elements[OrderedSet.start(indices)];
      const issues = new Set<string>();

      const bonds = bondOutliers.index.get(eI);
      if (bonds) bonds.forEach((b) => issues.add(bondOutliers.data[b].tag));

      const angles = angleOutliers.index.get(eI);
      if (angles) angles.forEach((a) => issues.add(angleOutliers.data[a].tag));

      return `Geometry Quality <small>(1 Atom)</small>: ${issuesText(issues)}`;
    }

    let hasValidationReport = false;
    const seen = new Set<number>();
    const cummulativeIssues = new Map<string, number>();

    for (const { indices, unit } of loci.elements) {
      const validationReport = ValidationReportProvider.get(unit.model).value;
      if (!validationReport) continue;
      if (!unit.model.customProperties.hasReference(ValidationReportProvider.descriptor)) continue;
      hasValidationReport = true;

      const { geometryIssues } = validationReport;
      const residueIndex = unit.model.atomicHierarchy.residueAtomSegments.index;
      const { elements } = unit;

      OrderedSet.forEach(indices, (idx) => {
        const eI = elements[idx];

        const rI = residueIndex[eI];
        const residueKey = cantorPairing(rI, unit.id);
        if (!seen.has(residueKey)) {
          const issues = geometryIssues.get(rI);
          if (issues) {
            issues.forEach((name) => {
              const count = cummulativeIssues.get(name) || 0;
              cummulativeIssues.set(name, count + 1);
            });
          }
          seen.add(residueKey);
        }
      });
    }

    if (!hasValidationReport) return;

    const residueCount = `<small>(${seen.size} ${seen.size > 1 ? 'Residues' : 'Residue'})</small>`;

    const summary: string[] = [];
    cummulativeIssues.forEach((count, name) => {
      summary.push(`${name}${count > 1 ? ` \u00D7 ${count}` : ''}`);
    });
    return `Geometry Quality ${residueCount}: ${issuesText(summary)}`;
  }
}

export function densityFitLabel(loci: Loci): string | undefined {
  if (loci.kind === 'element-loci') {
    if (loci.elements.length === 0) return;

    const seen = new Set<number>();
    const rsrzSeen = new Set<number>();
    const rsccSeen = new Set<number>();
    let rsrzSum = 0;
    let rsccSum = 0;

    for (const { indices, unit } of loci.elements) {
      const validationReport = ValidationReportProvider.get(unit.model).value;
      if (!validationReport) continue;
      if (!unit.model.customProperties.hasReference(ValidationReportProvider.descriptor)) continue;

      const { rsrz, rscc } = validationReport;
      const residueIndex = unit.model.atomicHierarchy.residueAtomSegments.index;
      const { elements } = unit;

      OrderedSet.forEach(indices, (idx) => {
        const eI = elements[idx];
        const rI = residueIndex[eI];

        const residueKey = cantorPairing(rI, unit.id);
        if (!seen.has(residueKey)) {
          const rsrzValue = rsrz.get(rI);
          const rsccValue = rscc.get(rI);
          if (rsrzValue !== undefined) {
            rsrzSum += rsrzValue;
            rsrzSeen.add(residueKey);
          } else if (rsccValue !== undefined) {
            rsccSum += rsccValue;
            rsccSeen.add(residueKey);
          }
          seen.add(residueKey);
        }
      });
    }

    if (seen.size === 0) return;

    const summary: string[] = [];

    if (rsrzSeen.size) {
      const rsrzCount = `<small>(${rsrzSeen.size} ${rsrzSeen.size > 1 ? 'Residues avg.' : 'Residue'})</small>`;
      const rsrzAvg = rsrzSum / rsrzSeen.size;
      summary.push(`Real-Space R Z-score ${rsrzCount}: ${scoreText(rsrzAvg)}`);
    }
    if (rsccSeen.size) {
      const rsccCount = `<small>(${rsccSeen.size} ${rsccSeen.size > 1 ? 'Residues avg.' : 'Residue'})</small>`;
      const rsccAvg = rsccSum / rsccSeen.size;
      summary.push(`Real-Space Correlation Coefficient ${rsccCount}: ${scoreText(rsccAvg)}`);
    }

    if (summary.length) {
      return summary.join('<br>');
    }
  }
}

export function randomCoilIndexLabel(loci: Loci): string | undefined {
  if (loci.kind === 'element-loci') {
    if (loci.elements.length === 0) return;

    const seen = new Set<number>();
    let sum = 0;

    for (const { indices, unit } of loci.elements) {
      const validationReport = ValidationReportProvider.get(unit.model).value;
      if (!validationReport) continue;
      if (!unit.model.customProperties.hasReference(ValidationReportProvider.descriptor)) continue;

      const { rci } = validationReport;
      const residueIndex = unit.model.atomicHierarchy.residueAtomSegments.index;
      const { elements } = unit;

      OrderedSet.forEach(indices, (idx) => {
        const eI = elements[idx];
        const rI = residueIndex[eI];

        const residueKey = cantorPairing(rI, unit.id);
        if (!seen.has(residueKey)) {
          const rciValue = rci.get(rI);
          if (rciValue !== undefined) {
            sum += rciValue;
            seen.add(residueKey);
          }
        }
      });
    }

    if (seen.size === 0) return;

    const residueCount = `<small>(${seen.size} ${seen.size > 1 ? 'Residues avg.' : 'Residue'})</small>`;
    const rciAvg = sum / seen.size;

    return `Random Coil Index ${residueCount}: ${scoreText(rciAvg)}`;
  }
}
