/**
 * Copyright (c) 2018-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { StructureQualityReport, StructureQualityReportProvider } from './prop.js';
import type { Location } from '@molstar/model/model/location';
import { Bond, StructureElement } from '@molstar/model/model/structure';
import { ColorTheme, type LocationColor } from '@molstar/graphics/theme/color';
import type { ThemeDataContext } from '@molstar/graphics/theme/theme';
import { Color } from '@molstar/core/util/color';
import { TableLegend } from '@molstar/core/util/legend';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ColorThemeCategory } from '@molstar/graphics/theme/color/categories';
import { modelPropertyHash } from '@molstar/graphics/theme/context-id';
import { ensureModelProperty } from '@molstar/graphics/theme/model-property';
import { byResidue } from '@molstar/graphics/theme/shared-value';

/** By count: not applicable or not in the report, then none, one, two, three or more issues. */
export const ValidationColors = [
  Color.fromRgb(170, 170, 170), // not applicable
  Color.fromRgb(0, 255, 0), // 0 issues
  Color.fromRgb(255, 255, 0), // 1
  Color.fromRgb(255, 128, 0), // 2
  Color.fromRgb(255, 0, 0), // 3 or more
];

const ValidationColorTable: [string, Color][] = [
  ['No Issues', ValidationColors[1]],
  ['One Issue', ValidationColors[2]],
  ['Two Issues', ValidationColors[3]],
  ['Three Or More Issues', ValidationColors[4]],
  ['Not Applicable Or Not In The Report', ValidationColors[0]],
];

export const StructureQualityReportColorThemeParams = {
  type: PD.MappedStatic('issue-count', {
    'issue-count': PD.Group({}),
    'specific-issue': PD.Group({
      kind: PD.Text(),
    }),
  }),
};

type Params = typeof StructureQualityReportColorThemeParams;

export function StructureQualityReportColorTheme(ctx: ThemeDataContext, props: PD.Values<Params>): ColorTheme<Params> {
  let color: LocationColor;

  if (ctx.structure) {
    const getIssues = StructureQualityReport.getIssues;
    const l = StructureElement.Location.create(ctx.structure);
    const byCount = (at: StructureElement.Location) =>
      StructureQualityReport.isReported(at.unit)
        ? ValidationColors[Math.min(3, getIssues(at).length) + 1]
        : ValidationColors[0];
    const { type } = props;
    const getColor = byResidue(
      type.name === 'issue-count'
        ? byCount
        : (at: StructureElement.Location) => ValidationColors[getIssues(at).includes(type.params.kind) ? 4 : 0],
    );

    color = (location: Location) => {
      if (StructureElement.Location.is(location)) {
        return getColor(location);
      } else if (Bond.isLocation(location)) {
        l.unit = location.aUnit;
        l.element = location.aUnit.elements[location.aIndex];
        return getColor(l);
      }
      return ValidationColors[0];
    };
  } else {
    color = () => ValidationColors[0];
  }

  return {
    factory: StructureQualityReportColorTheme,
    granularity: 'group',
    preferSmoothing: true,
    color: color,
    props: props,
    contextHash: modelPropertyHash(ctx.structure, StructureQualityReportProvider),
    description:
      'Assigns residue colors according to the number of quality issues or a specific quality issue. Data from wwPDB Validation Report, obtained via PDBe.',
    legend: TableLegend(ValidationColorTable),
  };
}

export const StructureQualityReportColorThemeProvider: ColorTheme.Provider<Params, 'pdbe-structure-quality-report'> = {
  name: 'pdbe-structure-quality-report',
  label: 'Structure Quality Report',
  category: ColorThemeCategory.Validation,
  factory: StructureQualityReportColorTheme,
  getParams: (ctx) => {
    const issueTypes = StructureQualityReport.getIssueTypes(ctx.structure);
    if (issueTypes.length === 0) {
      return {
        type: PD.MappedStatic('issue-count', {
          'issue-count': PD.Group({}),
        }),
      };
    }

    return {
      type: PD.MappedStatic('issue-count', {
        'issue-count': PD.Group({}),
        'specific-issue': PD.Group(
          {
            kind: PD.Select(issueTypes[0], PD.arrayToOptions(issueTypes)),
          },
          { isFlat: true },
        ),
      }),
    };
  },
  defaultValues: PD.getDefaultValues(StructureQualityReportColorThemeParams),
  isApplicable: (ctx: ThemeDataContext) => !!ctx.structure?.models.some((m) => StructureQualityReport.isApplicable(m)),
  ensureCustomProperties: ensureModelProperty(StructureQualityReportProvider),
};
