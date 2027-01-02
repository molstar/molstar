/**
 * Copyright (c) 2020-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ThemeDataContext } from '@molstar/graphics/theme/theme';
import type { ColorTheme } from '@molstar/graphics/theme/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Color } from '@molstar/core/util/color';
import { ValidationReportProvider, ValidationReport } from '../prop.js';
import { TableLegend } from '@molstar/core/util/legend';
import { PolymerType } from '@molstar/model/model/structure/model/types';
import { SetUtils } from '@molstar/core/util/set';
import { ColorThemeCategory } from '@molstar/graphics/theme/color/categories';
import { modelPropertyHash } from '@molstar/graphics/theme/context-id';
import { ensureModelProperty } from '@molstar/graphics/theme/model-property';
import { colorByReport } from './by-report.js';

const DefaultColor = Color(0x909090);

export const NoIssuesColor = Color(0x2166ac);
export const OneIssueColor = Color(0xfee08b);
export const TwoIssuesColor = Color(0xf46d43);
export const ThreeOrMoreIssuesColor = Color(0xa50026);

const ColorLegend = TableLegend([
  ['Data unavailable', DefaultColor],
  ['No issues', NoIssuesColor],
  ['One issue', OneIssueColor],
  ['Two issues', TwoIssuesColor],
  ['Three or more issues', ThreeOrMoreIssuesColor],
]);

export function getGeometricQualityColorThemeParams(ctx: ThemeDataContext) {
  const kinds = new Set<string>();
  for (const model of ctx.structure?.models ?? []) {
    ValidationReportProvider.get(model).value?.geometryIssues.forEach((v) => v.forEach((k) => kinds.add(k)));
  }
  const options = Array.from(kinds, (k): [string, string] => [k, k]);
  return {
    ignore: PD.MultiSelect([] as string[], options),
  };
}
export type GeometricQualityColorThemeParams = ReturnType<typeof getGeometricQualityColorThemeParams>;

export function GeometryQualityColorTheme(
  ctx: ThemeDataContext,
  props: PD.Values<GeometricQualityColorThemeParams>,
): ColorTheme<GeometricQualityColorThemeParams> {
  const ignore = new Set(props.ignore);
  const color = colorByReport(ctx.structure, DefaultColor, (report, { atomicHierarchy }) => {
    const { geometryIssues, clashes, bondOutliers, angleOutliers } = report;
    const residueIndex = atomicHierarchy.residueAtomSegments.index;
    const { polymerType } = atomicHierarchy.derived.residue;
    return (element) => {
      const rI = residueIndex[element];

      const value = geometryIssues.get(rI);
      if (value === undefined) return DefaultColor;

      let count = SetUtils.differenceSize(value, ignore);

      if (count > 0 && polymerType[rI] === PolymerType.NA) {
        count = 0;
        if (!ignore.has('clash') && clashes.getVertexEdgeCount(element) > 0) count += 1;
        if (!ignore.has('mog-bond-outlier') && bondOutliers.index.has(element)) count += 1;
        if (!ignore.has('mog-angle-outlier') && angleOutliers.index.has(element)) count += 1;
      }

      switch (count) {
        case undefined:
          return DefaultColor;
        case 0:
          return NoIssuesColor;
        case 1:
          return OneIssueColor;
        case 2:
          return TwoIssuesColor;
        default:
          return ThreeOrMoreIssuesColor;
      }
    };
  });

  return {
    factory: GeometryQualityColorTheme,
    granularity: 'group',
    preferSmoothing: true,
    color,
    props,
    contextHash: modelPropertyHash(ctx.structure, ValidationReportProvider),
    description:
      'Assigns residue colors according to the number of (filtered) geometry issues. Data from wwPDB Validation Report, obtained via RCSB PDB.',
    legend: ColorLegend,
  };
}

export const GeometryQualityColorThemeProvider: ColorTheme.Provider<
  GeometricQualityColorThemeParams,
  ValidationReport.Tag.GeometryQuality
> = {
  name: ValidationReport.Tag.GeometryQuality,
  label: 'Geometry Quality',
  category: ColorThemeCategory.Validation,
  factory: GeometryQualityColorTheme,
  getParams: getGeometricQualityColorThemeParams,
  defaultValues: PD.getDefaultValues(getGeometricQualityColorThemeParams({})),
  isApplicable: (ctx: ThemeDataContext) => !!ctx.structure?.models.some((m) => ValidationReport.isApplicable(m)),
  ensureCustomProperties: ensureModelProperty(ValidationReportProvider),
};
