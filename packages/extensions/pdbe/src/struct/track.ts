/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The quality report's sequence track (the package's `_spec`, Plugin part; plugin › Sequence › Tracks): how many issues
// a residue has, in the theme's colors, its cell their names as the hover line says them. The report is read when the
// track is first shown (the file's category, else PDBe's).

import type { Model } from '@molstar/model/model/structure';
import { binnedColor, type SequenceTrackProvider, trackProperty } from '@molstar/struct-plugin/extension';
import { ValidationColors } from '../structure-quality-report/color.js';
import { StructureQualityReport, StructureQualityReportProvider as Report } from '../structure-quality-report/prop.js';
import { QualityTrackId } from './types.js';

/** Its report read, whether it says something of the model or not. */
const hasReport = (m: Model) => !!Report.get(m).value?.data;
const read = trackProperty(Report, 'the quality report', 'PDBe');

export const QualityTrack: SequenceTrackProvider = {
  id: QualityTrackId,
  label: 'Quality issues',
  prepare: ({ data, assets, signal }) => read(data?.models, assets, signal),
  version: ({ data }) => data && Report.get(data.model).value,
  layer({ data }) {
    if (!data?.models.some(hasReport)) throw new Error('PDBe has no quality report for it');
    return {
      // no bar for none, nor for a model not in the report: its cell says which
      values: (at) => (hasReport(at.unit.model) ? StructureQualityReport.getIssues(at).length : undefined),
      domain: [0, 3],
      // by count, the theme's: none, one, two, three or more
      color: binnedColor([-0.5, 0.5, 1.5, 2.5, 1e6], ValidationColors.slice(1)),
    };
  },
  cell: (_r, at) => (at && hasReport(at.unit.model) ? StructureQualityReport.issuesText(at) : undefined),
};
