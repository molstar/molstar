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

export function DensityFitColorTheme(ctx: ThemeDataContext, props: {}): ColorTheme<{}> {
  const scaleRsrz = ColorScale.create({
    minLabel: 'Poor',
    maxLabel: 'Better',
    domain: [2, 0],
    listOrName: 'red-yellow-blue',
  });
  const scaleRscc = ColorScale.create({
    minLabel: 'Poor',
    maxLabel: 'Better',
    domain: [0.678, 1.0],
    listOrName: 'red-yellow-blue',
  });

  const color = colorByReport(ctx.structure, DefaultColor, ({ rsrz, rscc }, { atomicHierarchy }) => {
    const residueIndex = atomicHierarchy.residueAtomSegments.index;
    return (element) => {
      const rsrzValue = rsrz.get(residueIndex[element]);
      if (rsrzValue !== undefined) return scaleRsrz.color(rsrzValue);
      const rsccValue = rscc.get(residueIndex[element]);
      if (rsccValue !== undefined) return scaleRscc.color(rsccValue);
      return DefaultColor;
    };
  });

  return {
    factory: DensityFitColorTheme,
    granularity: 'group',
    preferSmoothing: true,
    color,
    props,
    contextHash: modelPropertyHash(ctx.structure, ValidationReportProvider),
    description:
      'Assigns residue colors according to the density fit using normalized Real Space R (RSRZ) for polymer residues and real space correlation coefficient (RSCC) for ligands. Colors range from poor (RSRZ = 2 or RSCC = 0.678) - to better (RSRZ = 0 or RSCC = 1.0). Data from wwPDB Validation Report, obtained via RCSB PDB.',
    legend: scaleRsrz.legend,
  };
}

export const DensityFitColorThemeProvider: ColorTheme.Provider<{}, ValidationReport.Tag.DensityFit> = {
  name: ValidationReport.Tag.DensityFit,
  label: 'Density Fit',
  category: ColorThemeCategory.Validation,
  factory: DensityFitColorTheme,
  getParams: () => ({}),
  defaultValues: PD.getDefaultValues({}),
  isApplicable: (ctx: ThemeDataContext) =>
    !!ctx.structure?.models.some(
      (m) => ValidationReport.isApplicable(m) && Model.isFromXray(m) && Model.probablyHasDensityMap(m),
    ),
  ensureCustomProperties: ensureModelProperty(ValidationReportProvider),
};
