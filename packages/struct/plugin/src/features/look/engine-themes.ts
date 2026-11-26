/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The engine's other color themes by name (plugin › Themes › On demand): what a name a document uses resolves to when
// it is neither registered nor one of the look's lazy themes (`lazy.ts`). A chunk of its own, loaded by the first such
// name; each theme a chunk of its own again. Not in the catalog: a theme shown in the pickers is `LazyThemes`'.

import type { PluginRegistryEntry } from '@molstar/plugin/spec';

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
