/**
 * Copyright (c) 2023-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Adam Midlik <midlik@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ColorTypeLocation } from '@molstar/graphics/theme/color';
import type { Location } from '@molstar/model/model/location';
import { Bond, queryMeterOf, Structure, StructureElement } from '@molstar/model/model/structure';
import { ColorTheme, type LocationColor } from '@molstar/graphics/theme/color';
import { ColorThemeCategory } from '@molstar/graphics/theme/color/categories';
import type { ThemeDataContext } from '@molstar/graphics/theme/theme';
import { Task } from '@molstar/core/task';
import { deepEqual } from '@molstar/core/util';
import { Color } from '@molstar/core/util/color';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { stringToWords } from '@molstar/core/util/string';
import { isMVSStructure } from './is-mvs-model-prop.js';
import { askSelector, ElementSet, SelectorParams, isSelectorAll, substructureFromRootSelector } from './selector.js';

/** Special value that can be used as color with null-like semantic (i.e. "no color provided").
 * By some lucky coincidence, Mol* treats -1 as white. */
export const NoColor = Color(-1);

/** Return true if `color` is a real color, false if it is `NoColor`. */
function isValidColor(color: Color): boolean {
  return color >= 0;
}

const DefaultBackgroundColor = ColorNames.white;

/** Parameter definition for color theme "Multilayer" */
export function makeMultilayerColorThemeParams(colorThemeRegistry: ColorTheme.Registry, ctx: ThemeDataContext) {
  const colorThemeInfo = {
    help: (value: { name: string; params: {} }) => {
      const { name, params } = value;
      const p = colorThemeRegistry.get(name);
      const ct = p.factory({}, params);
      return { description: ct.description, legend: ct.legend };
    },
  };
  const nestedThemeTypes = colorThemeRegistry.types.filter(
    ([name, label, category]) => name !== MultilayerColorThemeName && colorThemeRegistry.get(name).isApplicable(ctx),
  ); // Adding 'multilayer' theme itself would cause infinite recursion
  return {
    layers: PD.ObjectList(
      {
        theme: PD.Mapped<any>(
          'uniform',
          nestedThemeTypes,
          (name) => PD.Group<any>(colorThemeRegistry.get(name).getParams({ structure: Structure.Empty })),
          colorThemeInfo,
        ),
        selection: SelectorParams,
      },
      (obj) => stringToWords(obj.theme.name),
      {
        description:
          'A list of layers, each defining a color theme. The last listed layer is the top layer (applies first). If the top layer does not provide color for a location or its selection does not cover the location, the underneath layers will apply.',
      },
    ),
    background: PD.Color(DefaultBackgroundColor, { description: 'Color for elements where no layer applies' }),
  };
}
/** Parameter definition for color theme "Multilayer" */
export type MultilayerColorThemeParams = ReturnType<typeof makeMultilayerColorThemeParams>;

/** Parameter values for color theme "Multilayer" */
export type MultilayerColorThemeProps = PD.Values<MultilayerColorThemeParams>;

/** Default values for `MultilayerColorThemeProps` */
export const DefaultMultilayerColorThemeProps: MultilayerColorThemeProps = {
  layers: [],
  background: DefaultBackgroundColor,
};

/** Return color theme that assigns colors based on a list of nested color themes (layers).
 * The last layer in the list whose selection covers the given location
 * and which provides a valid (non-negative) color value will be used.
 * What the nested themes read is attached by the provider's `ensureCustomProperties`, given the theme's props. */
function makeMultilayerColorTheme(
  ctx: ThemeDataContext,
  props: MultilayerColorThemeProps,
  colorThemeRegistry: ColorTheme.Registry,
): ColorTheme<MultilayerColorThemeParams> {
  const { colorLayers, granularity, preferSmoothing } = makeLayers(ctx, props, colorThemeRegistry);

  function structureElementColor(loc: StructureElement.Location, isSecondary: boolean): Color {
    for (const layer of colorLayers) {
      const matches = !layer.elementSet || ElementSet.has(layer.elementSet, loc);
      if (!matches) continue;
      const color = layer.color(loc, isSecondary);
      if (!isValidColor(color)) continue;
      return color;
    }
    return props.background;
  }
  const auxLocation = StructureElement.Location.create(ctx.structure);

  const color: LocationColor = (location: Location, isSecondary: boolean) => {
    if (StructureElement.Location.is(location)) {
      return structureElementColor(location, isSecondary);
    } else if (Bond.isLocation(location)) {
      // this will be applied for each bond twice, to get color of each half (a* refers to the adjacent atom, b* to the opposite atom)
      auxLocation.unit = location.aUnit;
      auxLocation.element = location.aUnit.elements[location.aIndex];
      return structureElementColor(auxLocation, isSecondary);
    }
    return props.background;
  };

  return {
    factory: (ctx_, props_) => makeMultilayerColorTheme(ctx_, props_, colorThemeRegistry),
    granularity,
    preferSmoothing,
    color: color,
    props: props,
    description: 'Combines colors from multiple color themes.',
  };
}

const GRAN_INSTANCE = 1,
  GRAN_GROUP = 2,
  GRAN_VERTEX = 4;

const granularityFlagsFromName = {
  uniform: 0,
  // one color for the object (a texel): as uniform, varying with nothing
  object: 0,
  instance: GRAN_INSTANCE,
  group: GRAN_GROUP,
  groupInstance: GRAN_GROUP | GRAN_INSTANCE,
  vertex: GRAN_VERTEX,
  vertexInstance: GRAN_VERTEX | GRAN_INSTANCE,
} satisfies { [name in ColorTypeLocation]: number };

function granularityNameFromFlags(flags: number): ColorTypeLocation {
  if (flags & GRAN_VERTEX) return flags & GRAN_INSTANCE ? 'vertexInstance' : 'vertex';
  if (flags & GRAN_GROUP) return flags & GRAN_INSTANCE ? 'groupInstance' : 'group';
  return flags & GRAN_INSTANCE ? 'instance' : 'uniform';
}

interface ColorLayer {
  /** Substructure to which the layer is applied, undefined means 'all' */
  elementSet: ElementSet | undefined;
  /** Color theme for the layer */
  color: LocationColor;
}

function makeLayers(ctx: ThemeDataContext, props: MultilayerColorThemeProps, colorThemeRegistry: ColorTheme.Registry) {
  const colorLayers: ColorLayer[] = [];
  let granularityFlags = 0;
  let preferSmoothing = false;
  for (let i = props.layers.length - 1; i >= 0; i--) {
    // iterate from the end to get top layer first, bottom layer last
    const layer = props.layers[i];
    const themeProvider = colorThemeRegistry.get(layer.theme.name);
    if (!themeProvider) {
      console.warn(`Skipping color theme '${layer.theme.name}', cannot find it in registry.`);
      continue;
    }
    const theme = themeProvider.factory(ctx, layer.theme.params);
    switch (theme.granularity) {
      case 'uniform':
      case 'instance':
      case 'group':
      case 'groupInstance':
      case 'vertex':
      case 'vertexInstance':
        let elementSet: ElementSet | undefined;
        let selectionGranularity: 'uniform' | 'instance' | 'group' | 'groupInstance';
        if (!ctx.structure) {
          elementSet = {};
          selectionGranularity = 'uniform';
        } else if (isSelectorAll(layer.selection)) {
          // Treating 'all' specially for performance reasons (it's expected to be used most often)
          elementSet = undefined;
          selectionGranularity = 'uniform';
        } else {
          const substructure = substructureFromRootSelector(ctx.structure, layer.selection);
          elementSet = ElementSet.fromStructure(substructure);
          selectionGranularity = getSubstructureGranularity(ctx.structure, substructure);
        }
        colorLayers.push({ elementSet, color: theme.color });
        granularityFlags |= granularityFlagsFromName[selectionGranularity];
        granularityFlags |= granularityFlagsFromName[theme.granularity];
        break;
      default:
        console.warn(`Skipping color theme '${layer.theme.name}', cannot process granularity '${theme.granularity}'`);
    }
    if (theme.preferSmoothing) preferSmoothing = true;
  }
  return { colorLayers, granularity: granularityNameFromFlags(granularityFlags), preferSmoothing };
}

function getSubstructureGranularity(parent: Structure, substructure: Structure) {
  const parentCounts: { [instance: string]: number } = {};
  for (const unit of parent.units) {
    const instance = unit.conformation.operator.instanceId;
    parentCounts[instance] ??= 0;
    parentCounts[instance] += unit.elements.length;
  }

  const childCounts: { [instance: string]: number } = {};
  const elementsPerInstance: { [instance: string]: { [invariantId: number]: StructureElement.Set } } = {};
  for (const unit of substructure.units) {
    const instance = unit.conformation.operator.instanceId;
    childCounts[instance] ??= 0;
    childCounts[instance] += unit.elements.length;
    (elementsPerInstance[instance] ??= {})[unit.invariantId] = unit.elements;
  }

  const parentInstances = Object.keys(parentCounts);
  const childInstances = Object.keys(childCounts);
  const groupGranularity = !childInstances.every((inst) => childCounts[inst] === parentCounts[inst]);
  let instanceGranularity: boolean;

  if (childInstances.length === 0) {
    instanceGranularity = false;
  } else if (childInstances.length < parentInstances.length) {
    instanceGranularity = true;
  } else {
    instanceGranularity = false;
    for (let i = 1; i < childInstances.length; i++) {
      if (!deepEqual(elementsPerInstance[childInstances[0]], elementsPerInstance[childInstances[i]])) {
        instanceGranularity = true;
        break;
      }
    }
  }
  if (groupGranularity) return instanceGranularity ? 'groupInstance' : 'group';
  else return instanceGranularity ? 'instance' : 'uniform';
}

/** Unique name for "Multilayer" color theme */
export const MultilayerColorThemeName = 'mvs-multilayer';

/** A thingy that is needed to register color theme "Multilayer" */
export function makeMultilayerColorThemeProvider(
  colorThemeRegistry: ColorTheme.Registry,
): ColorTheme.Provider<MultilayerColorThemeParams, typeof MultilayerColorThemeName> {
  return {
    name: MultilayerColorThemeName,
    label: 'MVS Multi-layer',
    category: ColorThemeCategory.Misc,
    factory: (ctx, props) => makeMultilayerColorTheme(ctx, props, colorThemeRegistry),
    getParams: (ctx: ThemeDataContext) => makeMultilayerColorThemeParams(colorThemeRegistry, ctx),
    defaultValues: DefaultMultilayerColorThemeProps,
    isApplicable: (ctx: ThemeDataContext) => !!ctx.structure && isMVSStructure(ctx.structure),
    getSignatureGranularities: (props) => getSignatureGranularities(props, colorThemeRegistry),
    ensureCustomProperties: {
      attach: async (ctx, data, props) => {
        for (const { provider, params } of layerProviders(props, colorThemeRegistry)) {
          try {
            await provider.ensureCustomProperties?.attach(ctx, data, params);
          } catch (e) {
            if (Task.isAbort(e)) throw e;
            // one layer without its data draws nothing over the ones below; the others stay
            console.warn(`Multilayer color theme: the data of layer "${provider.name}" cannot be read.`, e);
          }
        }
        const { structure } = data;
        const meter = structure && queryMeterOf(structure);
        if (!meter) return;
        await meter.runIn(ctx.runtime, function* (turns) {
          for (const { selection } of props?.layers ?? []) {
            if (!isSelectorAll(selection)) yield* askSelector(structure, selection, turns);
          }
        });
      },
      detach: (data, props) => {
        for (const { provider, params } of layerProviders(props, colorThemeRegistry)) {
          provider.ensureCustomProperties?.detach(data, params);
        }
      },
    },
  };
}

/** The registered providers of the layers' themes, once for each params (they may say what the theme reads). */
function layerProviders(props: MultilayerColorThemeProps | undefined, registry: ColorTheme.Registry) {
  const out: { provider: ColorTheme.Provider<any>; params: any }[] = [];
  for (const { theme } of props?.layers ?? []) {
    if (!registry.has(theme.name)) continue;
    if (out.some((o) => o.provider.name === theme.name && deepEqual(o.params, theme.params))) continue;
    out.push({ provider: registry.get(theme.name) as ColorTheme.Provider<any>, params: theme.params });
  }
  return out;
}

/**
 * The granularities of the layers' themes (created without data) combined with those their selections may have:
 * uniform for 'all', any for others (see `makeLayers`)
 */
function getSignatureGranularities(props: MultilayerColorThemeProps, colorThemeRegistry: ColorTheme.Registry) {
  let themeFlags = 0;
  let selections = false;
  for (const layer of props.layers) {
    const provider = colorThemeRegistry.get(layer.theme.name);
    if (!provider) continue;
    const { granularity } = provider.factory({}, layer.theme.params);
    if (!(granularity in granularityFlagsFromName)) continue;
    themeFlags |= granularityFlagsFromName[granularity as ColorTypeLocation];
    if (!isSelectorAll(layer.selection)) selections = true;
  }
  const selectionFlags = selections ? [0, GRAN_INSTANCE, GRAN_GROUP, GRAN_GROUP | GRAN_INSTANCE] : [0];
  return [...new Set(selectionFlags.map((f) => granularityNameFromFlags(themeFlags | f)))];
}
