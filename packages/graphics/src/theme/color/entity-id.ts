/**
 * Copyright (c) 2021-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Adam Midlik <midlik@gmail.com>
 * @author Taylor Hoffmann <taylor@hoffmann.io>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { StructureProperties, StructureElement, Bond, type Structure, Unit } from '@molstar/model/model/structure';
import { Color } from '@molstar/core/util/color';
import type { Location } from '@molstar/model/model/location';
import type { ColorTheme, LocationColor } from '../color.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ThemeDataContext } from '../theme.js';
import { byChain } from '../shared-value.js';
import { getPaletteParams, getPalette } from '@molstar/core/util/color/palette';
import type { TableLegend, ScaleLegend } from '@molstar/core/util/legend';
import { ColorThemeCategory } from './categories.js';
import type { ModelFormat } from '@molstar/model/formats/format';

const DefaultList = 'many-distinct';
const DefaultColor = Color(0xfafafa);
const DefaultWaterColor = Color(0xff0d0d);
const Description = 'Gives every chain a color based on its `label_entity_id` value.';

export const EntityIdColorThemeParams = {
  ...getPaletteParams({ type: 'colors', colorList: DefaultList }),
  overrideWater: PD.Boolean(false, { description: 'Override the color for water molecules.' }),
  waterColor: PD.Color(DefaultWaterColor, {
    hideIf: (p) => !p.overrideWater,
    description: 'Color for water molecules (if overrideWater is true).',
  }),
};
export type EntityIdColorThemeParams = typeof EntityIdColorThemeParams;
export function getEntityIdColorThemeParams(ctx: ThemeDataContext) {
  const params = PD.clone(EntityIdColorThemeParams);
  return params;
}

function key(entityId: string, sourceSerial: number) {
  return `${entityId}|${sourceSerial}`;
}

function getSourceSerialMap(structure: Structure) {
  const map = new WeakMap<ModelFormat, number>();
  let count = 0;
  for (let i = 0, il = structure.models.length; i < il; ++i) {
    const sd = structure.models[i].sourceData;
    if (!map.has(sd)) map.set(sd, count++);
  }
  return map;
}

function getEntityIdSerialMap(structure: Structure, sourceMap: WeakMap<ModelFormat, number>) {
  const map = new Map<string, number>();
  for (let i = 0, il = structure.models.length; i < il; ++i) {
    const sourceSerial = sourceMap.get(structure.models[i].sourceData) ?? -1;
    const { label_entity_id } = structure.models[i].atomicHierarchy.chains;
    for (let j = 0, jl = label_entity_id.rowCount; j < jl; ++j) {
      const k = key(label_entity_id.value(j), sourceSerial);
      if (!map.has(k)) map.set(k, map.size);
    }
    const { coarseHierarchy } = structure.models[i];
    if (coarseHierarchy.isDefined) {
      const { entity_id: spheres_entity_id } = coarseHierarchy.spheres;
      for (let j = 0, jl = spheres_entity_id.rowCount; j < jl; ++j) {
        const k = key(spheres_entity_id.value(j), sourceSerial);
        if (!map.has(k)) map.set(k, map.size);
      }
      const { entity_id: gaussians_entity_id } = coarseHierarchy.gaussians;
      for (let j = 0, jl = gaussians_entity_id.rowCount; j < jl; ++j) {
        const k = key(gaussians_entity_id.value(j), sourceSerial);
        if (!map.has(k)) map.set(k, map.size);
      }
    }
  }
  return map;
}

function getEntityId(location: StructureElement.Location): string {
  switch (location.unit.kind) {
    case Unit.Kind.Atomic:
      return StructureProperties.chain.label_entity_id(location);
    case Unit.Kind.Spheres:
    case Unit.Kind.Gaussians:
      return StructureProperties.coarse.entity_id(location);
  }
}

const EntityIdSerialMapProp = '__EntityIdColorTheme_SerialMaps__';

/**
 * Cached on `structure`, not on its root: the source serials come from `structure`'s models.
 * Every theme created for the structure (one per representation) shares the maps.
 */
function getCachedSerialMaps(structure: Structure): {
  sourceSerialMap: WeakMap<ModelFormat, number>;
  entityIdSerialMap: Map<string, number>;
} {
  const cached = structure.currentPropertyData[EntityIdSerialMapProp];
  if (cached) return cached;
  const sourceSerialMap = getSourceSerialMap(structure);
  const entityIdSerialMap = getEntityIdSerialMap(structure.root, sourceSerialMap);
  const maps = { sourceSerialMap, entityIdSerialMap };
  structure.currentPropertyData[EntityIdSerialMapProp] = maps;
  return maps;
}

export function EntityIdColorTheme(
  ctx: ThemeDataContext,
  props: PD.Values<EntityIdColorThemeParams>,
): ColorTheme<EntityIdColorThemeParams> {
  let color: LocationColor;
  let legend: ScaleLegend | TableLegend | undefined;

  if (ctx.structure) {
    const l = StructureElement.Location.create(ctx.structure.root);
    const { sourceSerialMap, entityIdSerialMap } = getCachedSerialMaps(ctx.structure);

    const labelTable = Array.from(entityIdSerialMap.keys());
    const valueLabel = (i: number) => labelTable[i];

    const palette = getPalette(entityIdSerialMap.size, props, { valueLabel });
    legend = palette.legend;

    // the atoms of a chain are of one entity
    const chainColor = byChain((location) => {
      const entityId = getEntityId(location);
      const sourceSerial = sourceSerialMap.get(location.unit.model.sourceData) ?? -1;
      if (props.overrideWater) {
        const entities = location.unit.model.entities;
        const entityType = entities.data.type.value(entities.getEntityIndex(entityId));
        if (entityType === 'water') return props.waterColor;
      }
      const serial = entityIdSerialMap.get(key(entityId, sourceSerial));
      return serial === undefined ? DefaultColor : palette.color(serial);
    });

    color = (location: Location): Color => {
      if (StructureElement.Location.is(location)) {
        return chainColor(location);
      } else if (Bond.isLocation(location)) {
        l.unit = location.aUnit;
        l.element = location.aUnit.elements[location.aIndex];
        return chainColor(l);
      }
      return DefaultColor;
    };
  } else {
    color = () => DefaultColor;
  }

  return {
    factory: EntityIdColorTheme,
    granularity: 'group',
    color,
    props,
    description: Description,
    legend,
  };
}

export const EntityIdColorThemeProvider: ColorTheme.Provider<EntityIdColorThemeParams, 'entity-id'> = {
  name: 'entity-id',
  label: 'Entity Id',
  category: ColorThemeCategory.Chain,
  factory: EntityIdColorTheme,
  getParams: getEntityIdColorThemeParams,
  defaultValues: PD.getDefaultValues(EntityIdColorThemeParams),
  isApplicable: (ctx: ThemeDataContext) => !!ctx.structure,
};
