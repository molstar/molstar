/**
 * Copyright (c) 2019-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { ElementIndex, Model } from '@molstar/model/model/structure';
import { Bond, StructureElement, Unit } from '@molstar/model/model/structure/structure';
import type { Location } from '@molstar/model/model/location';
import type { ThemeDataContext } from '@molstar/graphics/theme/theme';
import type { ColorTheme, LocationColor } from '@molstar/graphics/theme/color';
import { ensureModelProperty } from '@molstar/graphics/theme/model-property';
import type { Color } from '@molstar/core/util/color';
import type { Loci } from '@molstar/model/model/loci';
import { OrderedSet } from '@molstar/core/data/int';
import { hashFnv32a } from '@molstar/core/data/util/hash-functions';
import { CustomModelProperty } from '@molstar/model/props/common/custom-model-property';
import type { CustomProperty } from '@molstar/model/props/common/custom-property';
import type { LociLabelProvider } from '@molstar/engine/state/manager/loci-label';
import { CustomPropertyDescriptor } from '@molstar/model/model/custom-property';

export { CustomElementProperty };

interface CustomElementProperty<T> {
  propertyProvider: CustomModelProperty.Provider<{}, CustomElementProperty.Value<T>>;
  colorThemeProvider?: ColorTheme.Provider<{}>;
  labelProvider?: LociLabelProvider;
}

namespace CustomElementProperty {
  export type Value<T> = Map<ElementIndex, T>;
  export type Data<T> = CustomProperty.Data<Value<T>>;

  export interface Builder<T> {
    label: string;
    name: string;
    getData(model: Model, ctx?: CustomProperty.Context): Data<T> | Promise<Data<T>>;
    coloring?: {
      getColor: (p: T) => Color;
      defaultColor: Color;
    };
    getLabel?: (p: T) => string | undefined;
    isApplicable?: (data: Model) => boolean;
    type?: CustomModelProperty.Type;
  }

  export function create<T>(builder: Builder<T>): CustomElementProperty<T> {
    const modelProperty = createModelProperty(builder);
    return {
      propertyProvider: modelProperty,
      colorThemeProvider:
        builder.coloring?.getColor &&
        createColorThemeProvider(modelProperty, builder.coloring.getColor, builder.coloring.defaultColor),
      labelProvider: builder.getLabel && createLabelProvider(modelProperty, builder.getLabel),
    };
  }

  function createModelProperty<T>(builder: Builder<T>) {
    return CustomModelProperty.createProvider({
      label: builder.label,
      descriptor: CustomPropertyDescriptor({
        name: builder.name,
      }),
      type: builder.type || 'dynamic',
      defaultParams: {},
      getParams: (data: Model) => ({}),
      isApplicable: (data: Model) => !builder.isApplicable || !!builder.isApplicable(data),
      obtain: async (ctx: CustomProperty.Context, data: Model) => {
        return await builder.getData(data, ctx);
      },
    });
  }

  /**
   * The values of a unit's elements. A model's are by the index of its atoms: none for its coarse elements, which are
   * counted from zero too, unless it has nothing else; then of its spheres, which its gaussians are counted beside.
   */
  function getValues<T>(
    modelProperty: CustomModelProperty.Provider<{}, Value<T>>,
    { kind, model }: Unit,
  ): Value<T> | undefined {
    if (kind !== Unit.Kind.Atomic && model.atomicHierarchy.atoms._rowCount > 0) return;
    if (kind === Unit.Kind.Gaussians && model.coarseHierarchy.spheres.count > 0) return;
    return modelProperty.get(model).value;
  }

  function createColorThemeProvider<T>(
    modelProperty: CustomModelProperty.Provider<{}, Value<T>>,
    getColor: (p: T) => Color,
    defaultColor: Color,
  ): ColorTheme.Provider<{}> {
    function Coloring(ctx: ThemeDataContext, props: {}): ColorTheme<{}> {
      let color: LocationColor = () => defaultColor;
      let contextHash = -1;

      if (ctx.structure) {
        // the id tells apart the values of a trajectory's frames, each at its first version
        contextHash = hashFnv32a(
          ctx.structure.models.flatMap((model) => {
            const { id, version } = modelProperty.get(model);
            return [id, version];
          }),
        );

        const l = StructureElement.Location.create(ctx.structure);
        let unit: Unit | undefined;
        let data: Value<T> | undefined;
        const getElementColor = (location: StructureElement.Location) => {
          if (location.unit !== unit) {
            unit = location.unit;
            data = getValues(modelProperty, unit);
          }
          const e = data?.get(location.element);
          return e === undefined ? defaultColor : getColor(e);
        };

        color = (location: Location) => {
          if (StructureElement.Location.is(location)) return getElementColor(location);
          if (Bond.isLocation(location)) {
            l.unit = location.aUnit;
            l.element = location.aUnit.elements[location.aIndex];
            return getElementColor(l);
          }
          return defaultColor;
        };
      }

      return {
        factory: Coloring,
        granularity: 'group',
        color: color,
        props: props,
        contextHash,
        description: `Assign element colors based on '${modelProperty.label}' data.`,
      };
    }

    return {
      name: modelProperty.descriptor.name,
      label: modelProperty.label,
      category: 'Custom',
      factory: Coloring,
      getParams: () => ({}),
      defaultValues: {},
      isApplicable: (ctx: ThemeDataContext) => !!ctx.structure,
      ensureCustomProperties: ensureModelProperty(modelProperty),
    };
  }

  function createLabelProvider<T>(
    modelProperty: CustomModelProperty.Provider<{}, Value<T>>,
    getLabel: (p: T) => string | undefined,
  ): LociLabelProvider {
    return {
      label: (loci: Loci) => {
        if (loci.kind === 'element-loci') {
          const e = loci.elements[0];
          if (!e || !e.unit.model.customProperties.hasReference(modelProperty.descriptor)) return;
          const data = getValues(modelProperty, e.unit);
          const element = e.unit.elements[OrderedSet.start(e.indices)];
          const value = data?.get(element);
          if (value === undefined) return;
          return getLabel(value);
        }
        return;
      },
    };
  }
}
