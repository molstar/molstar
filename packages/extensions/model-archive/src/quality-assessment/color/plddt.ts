/**
 * Copyright (c) 2021-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Mandar Deshpande <mandar@ebi.ac.uk>
 * @author Sebastian Bittrich <sebastian.bittrich@rcsb.org>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author tlmreact
 */

import { QualityAssessment, QualityAssessmentProvider } from '../prop.js';
import type { Location } from '@molstar/model/model/location';
import { Bond, Model, type Structure, StructureElement, Unit } from '@molstar/model/model/structure';
import { ColorTheme, type LocationColor } from '@molstar/graphics/theme/color';
import type { ThemeDataContext } from '@molstar/graphics/theme/theme';
import { hashFnv32a } from '@molstar/core/data/util/hash-functions';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { TableLegend } from '@molstar/core/util/legend';
import { ColorThemeCategory } from '@molstar/graphics/theme/color/categories';
import { contextId, modelPropertyHash } from '@molstar/graphics/theme/context-id';
import { ensureModelProperty } from '@molstar/graphics/theme/model-property';
import { byResidue } from '@molstar/graphics/theme/shared-value';
import { PlddtNoScore, plddtColor } from '../plddt-bands.js';

const DefaultColor = Color(PlddtNoScore);
const ConfidenceColors = {
  'No Score': DefaultColor,
  'Very Low': Color(0xff7d45),
  Low: Color(0xffdb13),
  Confident: Color(0x65cbf3),
  'Very High': Color(0x0053d6),
};

const ConfidenceColorLegend = TableLegend(Object.entries(ConfidenceColors));

export function getPLDDTConfidenceColorThemeParams(ctx: ThemeDataContext) {
  return {
    metricId: QualityAssessment.getLocalOptions(ctx.structure?.models[0], 'pLDDT'),
  };
}
export type PLDDTConfidenceColorThemeParams = ReturnType<typeof getPLDDTConfidenceColorThemeParams>;

/** By the scores, and the B-factors used without one: the models of a file differ, the frames of a trajectory do not */
function getContextHash(structure: Structure | undefined): number {
  if (!structure) return -1;
  const ids = structure.models.map((m) => contextId(m.atomicConformation.B_iso_or_equiv));
  return hashFnv32a([modelPropertyHash(structure, QualityAssessmentProvider), ...ids]);
}

export function PLDDTConfidenceColorTheme(
  ctx: ThemeDataContext,
  props: PD.Values<PLDDTConfidenceColorThemeParams>,
): ColorTheme<PLDDTConfidenceColorThemeParams> {
  let color: LocationColor = () => DefaultColor;

  if (ctx.structure) {
    const l = StructureElement.Location.create(ctx.structure.root);

    /** None without a score of the residue */
    const getResidueColor = byResidue(({ unit, element }): Color | undefined => {
      const quality = QualityAssessmentProvider.get(unit.model).value;
      const metric = QualityAssessment.getLocal(quality, 'pLDDT', props.metricId);
      let score = metric?.values.get(unit.model.atomicHierarchy.residueAtomSegments.index[element]);
      if (typeof score !== 'number') return;
      if (metric?.domain && metric.domain[1] > metric.domain[0]) {
        // the bands are in [0, 100]
        const [min, max] = metric.domain;
        score = ((score - min) / (max - min)) * 100;
      }

      return Color(plddtColor(score));
    });

    const getColor = (location: StructureElement.Location): Color => {
      const { unit, element } = location;
      if (!Unit.isAtomic(unit)) return DefaultColor;
      // else the B-factor, which the atoms of a residue need not share
      return (
        getResidueColor(location) ?? Color(plddtColor(unit.model.atomicConformation.B_iso_or_equiv.value(element)))
      );
    };

    color = (location: Location) => {
      if (StructureElement.Location.is(location)) {
        return getColor(location);
      } else if (Bond.isLocation(location)) {
        l.unit = location.aUnit;
        l.element = location.aUnit.elements[location.aIndex];
        return getColor(l);
      }
      return DefaultColor;
    };
  }

  return {
    factory: PLDDTConfidenceColorTheme,
    granularity: 'group',
    preferSmoothing: true,
    color,
    props,
    contextHash: getContextHash(ctx.structure),
    description:
      'Assigns residue colors according to the pLDDT Confidence score. If no Model Archive quality assessment score is available, the B-factor value is used instead.',
    legend: ConfidenceColorLegend,
  };
}

export const PLDDTConfidenceColorThemeProvider: ColorTheme.Provider<
  PLDDTConfidenceColorThemeParams,
  'plddt-confidence'
> = {
  name: 'plddt-confidence',
  label: 'pLDDT Confidence',
  category: ColorThemeCategory.Validation,
  factory: PLDDTConfidenceColorTheme,
  getParams: getPLDDTConfidenceColorThemeParams,
  defaultValues: PD.getDefaultValues(getPLDDTConfidenceColorThemeParams({})),
  isApplicable: (ctx: ThemeDataContext) =>
    !!ctx.structure?.models.some(
      (m) =>
        QualityAssessment.isApplicable(m, 'pLDDT') ||
        (m.atomicConformation.B_iso_or_equiv.isDefined && !Model.isExperimental(m)),
    ),
  ensureCustomProperties: ensureModelProperty(QualityAssessmentProvider),
};
