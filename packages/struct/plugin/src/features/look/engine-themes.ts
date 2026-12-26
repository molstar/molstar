/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The engine's other themes by name (plugin › Themes › On demand): what a name a document uses resolves to when it is
// neither registered nor one of the look's lazy themes (`lazy.ts`): color themes over a structure, size themes, color
// themes over a volume. Part of the names chunk (`names.ts`); each theme a chunk of its own. Their labels and
// categories are the catalog's (`choices.ts`), so a form lists them before they load.

import type { PluginRegistryEntry } from '@molstar/engine/spec';

type Load = () => Promise<PluginRegistryEntry>;

const color =
  (load: () => Promise<unknown>): Load =>
  async () => ({ structure: { themes: { color: [(await load()) as never] } } });

/**
 * The engine's color themes over a structure alone (`BuiltInColorThemes` but particles and volumes, which need their
 * own data, and those a behavior brings, which are the behavior's), beyond the look's own and lazy ones.
 */
export const EngineColorThemes: Readonly<Record<string, Load>> = {
  'atom-id': color(async () => (await import('@molstar/graphics/theme/color/atom-id')).AtomIdColorThemeProvider),
  'carbohydrate-symbol': color(
    async () =>
      (await import('@molstar/graphics/theme/color/carbohydrate-symbol')).CarbohydrateSymbolColorThemeProvider,
  ),
  cartoon: color(async () => (await import('@molstar/graphics/theme/color/cartoon')).CartoonColorThemeProvider),
  'element-index': color(
    async () => (await import('@molstar/graphics/theme/color/element-index')).ElementIndexColorThemeProvider,
  ),
  'entity-source': color(
    async () => (await import('@molstar/graphics/theme/color/entity-source')).EntitySourceColorThemeProvider,
  ),
  'formal-charge': color(
    async () => (await import('@molstar/graphics/theme/color/formal-charge')).FormalChargeColorThemeProvider,
  ),
  hydrophobicity: color(
    async () => (await import('@molstar/graphics/theme/color/hydrophobicity')).HydrophobicityColorThemeProvider,
  ),
  illustrative: color(
    async () => (await import('@molstar/graphics/theme/color/illustrative')).IllustrativeColorThemeProvider,
  ),
  'model-index': color(
    async () => (await import('@molstar/graphics/theme/color/model-index')).ModelIndexColorThemeProvider,
  ),
  'molecule-type': color(
    async () => (await import('@molstar/graphics/theme/color/molecule-type')).MoleculeTypeColorThemeProvider,
  ),
  occupancy: color(async () => (await import('@molstar/graphics/theme/color/occupancy')).OccupancyColorThemeProvider),
  'operator-hkl': color(
    async () => (await import('@molstar/graphics/theme/color/operator-hkl')).OperatorHklColorThemeProvider,
  ),
  'operator-name': color(
    async () => (await import('@molstar/graphics/theme/color/operator-name')).OperatorNameColorThemeProvider,
  ),
  'partial-charge': color(
    async () => (await import('@molstar/graphics/theme/color/partial-charge')).PartialChargeColorThemeProvider,
  ),
  'polymer-id': color(
    async () => (await import('@molstar/graphics/theme/color/polymer-id')).PolymerIdColorThemeProvider,
  ),
  'polymer-index': color(
    async () => (await import('@molstar/graphics/theme/color/polymer-index')).PolymerIndexColorThemeProvider,
  ),
  'residue-charge': color(
    async () => (await import('@molstar/graphics/theme/color/residue-charge')).ResidueChargeColorThemeProvider,
  ),
  'structure-index': color(
    async () => (await import('@molstar/graphics/theme/color/structure-index')).StructureIndexColorThemeProvider,
  ),
  'trajectory-index': color(
    async () => (await import('@molstar/graphics/theme/color/trajectory-index')).TrajectoryIndexColorThemeProvider,
  ),
  'unit-index': color(
    async () => (await import('@molstar/graphics/theme/color/unit-index')).UnitIndexColorThemeProvider,
  ),
};

const size =
  (load: () => Promise<unknown>): Load =>
  async () => ({ structure: { themes: { size: [(await load()) as never] } } });

/** The engine's size themes beyond those the representations bring (particles' are the particles feature's). */
export const EngineSizeThemes: Readonly<Record<string, Load>> = {
  uncertainty: size(
    async () => (await import('@molstar/graphics/theme/size/uncertainty')).UncertaintySizeThemeProvider,
  ),
  'shape-group': size(
    async () => (await import('@molstar/graphics/theme/size/shape-group')).ShapeGroupSizeThemeProvider,
  ),
  'volume-value': size(
    async () => (await import('@molstar/graphics/theme/size/volume-value')).VolumeValueSizeThemeProvider,
  ),
};

const volumeColor =
  (load: () => Promise<unknown>): Load =>
  async () => ({ volume: { themes: { color: [(await load()) as never] } } });

/** The engine's color themes over a volume (a volume representation's), beyond those the volume feature brings. */
export const EngineVolumeColorThemes: Readonly<Record<string, Load>> = {
  'volume-value': volumeColor(
    async () => (await import('@molstar/graphics/theme/color/volume-value')).VolumeValueColorThemeProvider,
  ),
  'volume-segment': volumeColor(
    async () => (await import('@molstar/graphics/theme/color/volume-segment')).VolumeSegmentColorThemeProvider,
  ),
  'volume-instance': volumeColor(
    async () => (await import('@molstar/graphics/theme/color/volume-instance')).VolumeInstanceColorThemeProvider,
  ),
};

/**
 * The engine's themes that color by another object of the scene, over a structure: a document names them with the
 * object. Apart from `EngineColorThemes`: no form lists them, as none has a default that draws.
 */
export const ExternalColorThemes: Readonly<Record<string, Load>> = {
  'external-structure': color(
    async () => (await import('@molstar/engine/themes/external-structure')).ExternalStructureColorThemeProvider,
  ),
  'external-volume': color(
    async () => (await import('@molstar/engine/themes/external-volume')).ExternalVolumeColorThemeProvider,
  ),
};
