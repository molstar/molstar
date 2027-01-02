/**
 * Copyright (c) 2021-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Iván Francés Alcántara <56117446+ifrancesalcantara@users.noreply.github.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Location } from '@molstar/model/model/location';
import { Bond, type Structure, StructureElement, Unit } from '@molstar/model/model/structure';
import type { ColorTheme, LocationColor } from '@molstar/graphics/theme/color';
import { ColorThemeCategory } from '@molstar/graphics/theme/color/categories';
import type { ThemeDataContext } from '@molstar/graphics/theme/theme';
import { modelPropertyHash } from '@molstar/graphics/theme/context-id';
import { byResidue } from '@molstar/graphics/theme/shared-value';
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

/**
 * The accessions mapped to the atomic residues of a structure, in the order they first appear.
 */
function getStructureAccessions(structure: Structure): string[] {
  const accessions = new Set<string>();

  // The units of a symmetry group share their model and their elements, so one unit per group is enough.
  for (const group of structure.unitSymmetryGroups) {
    const unit = group.units[0];
    if (!Unit.isAtomic(unit)) {
      continue;
    }

    const mapping = SIFTSMapping.Provider.get(unit.model).value;
    if (!mapping) {
      continue;
    }

    const residueSegments = unit.model.atomicHierarchy.residueAtomSegments;
    const residues = Segmentation.transientSegments(residueSegments, unit.elements);

    while (residues.hasNext) {
      const residueIndex = residues.move().index;
      const accession = mapping.accession[residueIndex];

      if (accession) {
        accessions.add(accession);
      }
    }
  }

  return Array.from(accessions);
}

/**
 * A legend with one row per color. When the palette has fewer colors than there are accessions,
 * the accessions that end up with the same color share its row.
 */
function getLegend(accessions: string[], getAccessionColor: (accession: string) => Color): TableLegend {
  const accessionsByColor = new Map<Color, string[]>();

  for (const accession of accessions) {
    const color = getAccessionColor(accession);
    const accessionsWithColor = accessionsByColor.get(color);

    if (accessionsWithColor) {
      accessionsWithColor.push(accession);
    } else {
      accessionsByColor.set(color, [accession]);
    }
  }

  const rows: [string, Color][] = [];
  for (const [color, accessionsWithColor] of accessionsByColor) {
    rows.push([accessionsWithColor.join(', '), color]);
  }

  return TableLegend(rows);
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

    const getAccessionColor = (accession: string) => {
      const knownColor = colorMap.get(accession);
      if (knownColor !== undefined) {
        return knownColor;
      }

      const color = palette.color(globalAccessionMap.get(accession)!);
      colorMap.set(accession, color);
      return color;
    };

    const getColor = byResidue((location) => {
      const accession = SIFTSMapping.getKey(location);
      if (!accession) {
        return DefaultColor;
      }

      return getAccessionColor(accession);
    });

    const accessions = getStructureAccessions(ctx.structure);
    if (accessions.length > 0) {
      legend = getLegend(accessions, getAccessionColor);
    }

    color = (location: Location): Color => {
      if (StructureElement.Location.is(location)) {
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
    contextHash: modelPropertyHash(ctx.structure, SIFTSMapping.Provider),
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
