/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The validation report's sequence tracks (the package's `_spec`, Plugin part; plugin › Sequence › Tracks): a residue's
// geometry issues, its density fit (RSRZ) and its random coil index, each in its theme's colors, the cells the hover
// lines' words (`labels.ts`). The report is fetched from RCSB PDB when one is first shown, once for the three.

import { ColorLists } from '@molstar/core/util/color/lists';
import type { Structure, StructureElement } from '@molstar/model/model/structure';
import { Unit } from '@molstar/model/model/structure';
import {
  binnedColor,
  continuousColor,
  type SequenceTrackLayer,
  type SequenceTrackProvider,
  trackProperty,
} from '@molstar/struct-plugin/extension';
import {
  NoIssuesColor,
  OneIssueColor,
  ThreeOrMoreIssuesColor,
  TwoIssuesColor,
} from '../validation-report/color/geometry-quality.js';
import { issuesText, scoreText } from '../validation-report/labels.js';
import { type ValidationReport, ValidationReportProvider as Report } from '../validation-report/prop.js';
import { ValidationTracks } from './types.js';

type At = StructureElement.Location;
const reportAt = ({ unit }: At) => (Unit.isAtomic(unit) ? Report.get(unit.model).value : undefined);
const residueAt = ({ unit, element }: At) => (unit as Unit.Atomic).residueIndex[element];

const NoIssues: ReadonlySet<string> = new Set();
/** A residue's geometry issues; undefined: no report. */
const issuesAt = (at: At) => {
  const r = reportAt(at);
  return r && (r.geometryIssues.get(residueAt(at)) ?? NoIssues);
};
const rsrzAt = (at: At) => reportAt(at)?.rsrz.get(residueAt(at));
const rciAt = (at: At) => reportAt(at)?.rci.get(residueAt(at));

const read = trackProperty(Report, 'the validation report', 'RCSB PDB');
/** The themes' scale, poor (red) to better (blue). */
const RedToBlue = ColorLists['red-yellow-blue'].list as number[];

/** A track of the report: its layer once the report is in, drawn where `has` says it carries the values. */
const track = (
  id: string,
  label: string,
  missing: string,
  has: (r: ValidationReport) => boolean,
  layer: SequenceTrackLayer,
  cell: SequenceTrackProvider['cell'],
): SequenceTrackProvider => ({
  id,
  label,
  prepare: ({ data, assets, signal }) => read(data?.models, assets, signal),
  version: ({ data }) => data && Report.get(data.model).value,
  layer({ data }) {
    if (!some(data, has)) throw new Error(missing);
    return layer;
  },
  cell,
});
const some = (s: Structure | undefined, has: (r: ValidationReport) => boolean) =>
  !!s?.models.some((m) => {
    const r = Report.get(m).value;
    return !!r && has(r);
  });

export const ValidationReportTracks: readonly SequenceTrackProvider[] = [
  track(
    ValidationTracks.geometry,
    'Geometry issues',
    'RCSB PDB has no validation report for it',
    () => true,
    {
      values: (at) => issuesAt(at)?.size,
      domain: [0, 3],
      color: binnedColor(
        [-0.5, 0.5, 1.5, 2.5, 1e6],
        [NoIssuesColor, OneIssueColor, TwoIssuesColor, ThreeOrMoreIssuesColor],
      ),
    },
    (_r, at) => {
      const issues = at && issuesAt(at);
      return issues && issuesText(issues);
    },
  ),
  track(
    ValidationTracks.densityFit,
    'Density fit',
    'its validation report has no density fit (RSRZ)',
    (r) => r.rsrz.size > 0,
    // RSRZ: 2 and above is poor, 0 and below better (the theme's scale)
    { values: rsrzAt, domain: [-2, 4], color: continuousColor(RedToBlue, [2, 0]) },
    (_r, at) => {
      const z = at && rsrzAt(at);
      if (z !== undefined) return { text: scoreText(z), note: 'RSRZ' };
      // one without a Z-score (a modified residue): its correlation, as the hover line says it; the track draws none
      const cc = at && reportAt(at)?.rscc.get(residueAt(at));
      return cc === undefined ? undefined : { text: scoreText(cc), note: 'RSCC' };
    },
  ),
  track(
    ValidationTracks.randomCoilIndex,
    'Random coil index',
    'its validation report has no random coil index',
    (r) => r.rci.size > 0,
    // the theme's scale reversed: high (disordered) is red
    { values: rciAt, domain: [0, 0.6], color: continuousColor(RedToBlue, [0.6, 0]) },
    (_r, at) => {
      const v = at && rciAt(at);
      return v === undefined ? undefined : { text: scoreText(v), note: 'RCI' };
    },
  ),
];
