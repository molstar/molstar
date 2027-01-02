/**
 * Copyright (c) 2020-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { ThemeDataContext } from '@molstar/graphics/theme/theme';
import type { ColorTheme } from '@molstar/graphics/theme/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Color, ColorScale } from '@molstar/core/util/color';
import { Model } from '@molstar/model/model/structure';
import { ValidationReportProvider, ValidationReport } from '../prop.js';
import { ColorThemeCategory } from '@molstar/graphics/theme/color/categories';
import { modelPropertyHash } from '@molstar/graphics/theme/context-id';
import { ensureModelProperty } from '@molstar/graphics/theme/model-property';
import { colorByReport } from './by-report.js';

const DefaultColor = Color(0xcccccc);

export function RandomCoilIndexColorTheme(ctx: ThemeDataContext, props: {}): ColorTheme<{}> {
  const scale = ColorScale.create({
    reverse: true,
    domain: [0, 0.6],
    listOrName: 'red-yellow-blue',
  });

  const color = colorByReport(ctx.structure, DefaultColor, ({ rci }, { atomicHierarchy }) => {
    const residueIndex = atomicHierarchy.residueAtomSegments.index;
    return (element) => {
      const value = rci.get(residueIndex[element]);
      return value === undefined ? DefaultColor : scale.color(value);
    };
  });

  return {
    factory: RandomCoilIndexColorTheme,
    granularity: 'group',
    preferSmoothing: true,
    color,
    props,
    contextHash: modelPropertyHash(ctx.structure, ValidationReportProvider),
    description:
      'Assigns residue colors according to the Random Coil Index value. Data from wwPDB Validation Report, obtained via RCSB PDB.',
    legend: scale.legend,
  };
}

export const RandomCoilIndexColorThemeProvider: ColorTheme.Provider<{}, ValidationReport.Tag.RandomCoilIndex> = {
  name: ValidationReport.Tag.RandomCoilIndex,
  label: 'Random Coil Index',
  category: ColorThemeCategory.Validation,
  factory: RandomCoilIndexColorTheme,
  getParams: () => ({}),
  defaultValues: PD.getDefaultValues({}),
  isApplicable: (ctx: ThemeDataContext) =>
    !!ctx.structure?.models.some((m) => ValidationReport.isApplicable(m) && Model.isFromNmr(m)),
  ensureCustomProperties: ensureModelProperty(ValidationReportProvider),
};
