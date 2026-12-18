/**
 * Copyright (c) 2021-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Iván Francés Alcántara <56117446+ifrancesalcantara@users.noreply.github.com>
 */

import type { Location } from '@molstar/model/model/location';
import { Bond, type Structure, StructureElement, Unit } from '@molstar/model/model/structure';
import type { ColorTheme, LocationColor } from '@molstar/graphics/theme/color';
import { ColorThemeCategory } from '@molstar/graphics/theme/color/categories';
import type { ThemeDataContext } from '@molstar/graphics/theme/theme';
import { Segmentation } from '@molstar/core/data/int/segmentation';
import { Color } from '@molstar/core/util/color';
import { TableLegend } from '@molstar/core/util/legend';
import { getPalette, getPaletteParams } from '@molstar/core/util/color/palette';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { CustomProperty } from '@molstar/model/props/common/custom-property';
import { SIFTSMapping } from '@molstar/model/props/sequence/sifts-mapping';

const DefaultColor = Color(0xfafafa);
const Description = 'Assigns a color based on SIFTS mapping.';

// same colors for same accessions
const globalAccessionMap = new Map<string, number>();

export const SIFTSMappingColorThemeParams = {
  ...getPaletteParams({ type: 'colors', colorList: 'set-1' }),
};
export type SIFTSMappingColorThemeParams = typeof SIFTSMappingColorThemeParams;
export function getSIFTSMappingColorThemeParams(ctx: ThemeDataContext) {
  return SIFTSMappingColorThemeParams; // TODO return copy
}

/** Accessions mapped to the atomic residues of a structure, in the order they first appear. */
function getStructureAccessions(structure: Structure): string[] {
  const accessions = new Set<string>();
  // the units of a symmetry group share their model and elements: one per group is enough
  for (const { units } of structure.unitSymmetryGroups) {
    const unit = units[0];
    if (!Unit.isAtomic(unit)) continue;
    const mapping = SIFTSMapping.Provider.get(unit.model).value;
    if (!mapping) continue;

    const residueIt = Segmentation.transientSegments(unit.model.atomicHierarchy.residueAtomSegments, unit.elements);
    while (residueIt.hasNext) {
      const acc = mapping.accession[residueIt.move().index];
      if (acc) accessions.add(acc);
    }
  }
  return Array.from(accessions);
}

/** One row per color; accessions that share a color (a palette shorter than their count) share its row. */
function getLegend(accessions: string[], getColor: (acc: string) => Color): TableLegend {
  const rows = new Map<Color, string[]>();
  for (const acc of accessions) {
    const color = getColor(acc);
    const row = rows.get(color);
    if (row) row.push(acc);
    else rows.set(color, [acc]);
  }
  return TableLegend(Array.from(rows, ([color, labels]) => [labels.join(', '), color]));
}

export function SIFTSMappingColorTheme(
  ctx: ThemeDataContext,
  props: PD.Values<SIFTSMappingColorThemeParams>,
): ColorTheme<SIFTSMappingColorThemeParams> {
  let color: LocationColor;
  let legend: TableLegend | undefined;

  if (ctx.structure) {
    for (const m of ctx.structure.models) {
      const mapping = SIFTSMapping.Provider.get(m).value;
      if (!mapping) continue;
      for (const acc of mapping.accession) {
        if (!acc || globalAccessionMap.has(acc)) continue;
        globalAccessionMap.set(acc, globalAccessionMap.size);
      }
    }

    const l = StructureElement.Location.create(ctx.structure);
    const palette = getPalette(globalAccessionMap.size + 1, props, { valueLabel: (i) => `${i}` });
    const colorMap = new Map<string, Color>();

    const getAccessionColor = (acc: string) => {
      if (colorMap.has(acc)) return colorMap.get(acc)!;

      const color = palette.color(globalAccessionMap.get(acc)!);
      colorMap.set(acc, color);
      return color;
    };

    const getColor = (location: StructureElement.Location) => {
      const key = SIFTSMapping.getKey(location);
      if (!key) return DefaultColor;
      return getAccessionColor(key);
    };

    const accessions = getStructureAccessions(ctx.structure);
    if (accessions.length > 0) legend = getLegend(accessions, getAccessionColor);

    color = (location: Location): Color => {
      if (StructureElement.Location.is(location) && Unit.isAtomic(location.unit)) {
        return getColor(location);
      } else if (Bond.isLocation(location)) {
        l.unit = location.aUnit;
        l.element = location.aUnit.elements[location.aIndex];
        return getColor(l);
      }
      return DefaultColor;
    };
  } else {
    color = () => DefaultColor;
  }

  return {
    factory: SIFTSMappingColorTheme,
    granularity: 'group',
    preferSmoothing: true,
    color,
    props,
    description: Description,
    legend,
  };
}

export const SIFTSMappingColorThemeProvider: ColorTheme.Provider<SIFTSMappingColorThemeParams, 'sifts-mapping'> = {
  name: 'sifts-mapping',
  label: 'SIFTS Mapping',
  category: ColorThemeCategory.Residue,
  factory: SIFTSMappingColorTheme,
  getParams: getSIFTSMappingColorThemeParams,
  defaultValues: PD.getDefaultValues(SIFTSMappingColorThemeParams),
  isApplicable: (ctx: ThemeDataContext) => !!ctx.structure?.models.some((m) => SIFTSMapping.Provider.isApplicable(m)),
  ensureCustomProperties: {
    attach: async (ctx: CustomProperty.Context, data: ThemeDataContext) => {
      if (!data.structure) return;

      for (const m of data.structure.models) {
        await SIFTSMapping.Provider.attach(ctx, m, void 0, true);
      }
    },
    detach: (data) => {
      if (!data.structure) return;
      for (const m of data.structure.models) {
        SIFTSMapping.Provider.ref(m, false);
      }
    },
  },
};
