/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { PluginBehavior } from '@molstar/engine/behavior/behavior';
import { ValidationReport, ValidationReportProvider } from './prop.js';
import { RandomCoilIndexColorThemeProvider } from './color/random-coil-index.js';
import { GeometryQualityColorThemeProvider } from './color/geometry-quality.js';
import { Loci } from '@molstar/model/model/loci';
import { ClashesRepresentationProvider } from './representation.js';
import { densityFitLabel, geometryQualityLabel, randomCoilIndexLabel } from './labels.js';
import { DensityFitColorThemeProvider } from './color/density-fit.js';
import { DefaultQueryRuntimeTable } from '@molstar/model/script/runtime/query/compiler';
import { StructureSelectionQuery, StructureSelectionCategory } from '@molstar/engine/state/queries/structure/query';
import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import { Task } from '@molstar/core/task';
import { StructureRepresentationPresetProvider } from '@molstar/engine/state/builder/structure/representation-presets/types';
import { AutoPreset } from '@molstar/engine/state/builder/structure/representation-presets/auto';
import { StateObjectRef } from '@molstar/core/state';
import { Model } from '@molstar/model/model/structure';
import type { PluginRegistryEntry } from '@molstar/engine/spec';

export const RCSBValidationReport = PluginBehavior.create<{ autoAttach: boolean; showTooltip: boolean }>({
  name: 'rcsb-validation-report-prop',
  category: 'custom-props',
  display: {
    name: 'Validation Report',
    description: 'Data from wwPDB Validation Report, obtained via RCSB PDB.',
  },
  ctor: class extends PluginBehavior.Handler<{ autoAttach: boolean; showTooltip: boolean }> {
    private provider = ValidationReportProvider;

    private labelProvider = {
      label: (loci: Loci): string | undefined => {
        if (!this.params.showTooltip) return;
        return [geometryQualityLabel(loci), densityFitLabel(loci), randomCoilIndexLabel(loci)]
          .filter((l) => !!l)
          .join('<br>');
      },
    };

    private unregisterEntry: (() => void) | undefined;

    register(): void {
      DefaultQueryRuntimeTable.addCustomProp(this.provider.descriptor);

      this.ctx.customModelProperties.register(this.provider, this.params.autoAttach);

      const entry: PluginRegistryEntry = {
        structure: {
          themes: {
            color: [DensityFitColorThemeProvider, GeometryQualityColorThemeProvider, RandomCoilIndexColorThemeProvider],
          },
          representations: [ClashesRepresentationProvider],
          presets: {
            representation: [
              ValidationReportGeometryQualityPreset,
              ValidationReportDensityFitPreset,
              ValidationReportRandomCoilIndexPreset,
            ],
          },
          selectionQueries: [hasClash],
        },
        lociLabels: [this.labelProvider],
      };
      this.unregisterEntry = this.ctx.register(entry);
    }

    update(p: { autoAttach: boolean; showTooltip: boolean }) {
      const updated = this.params.autoAttach !== p.autoAttach;
      this.params.autoAttach = p.autoAttach;
      this.params.showTooltip = p.showTooltip;
      this.ctx.customModelProperties.setDefaultAutoAttach(this.provider.descriptor.name, this.params.autoAttach);
      return updated;
    }

    unregister() {
      DefaultQueryRuntimeTable.removeCustomProp(this.provider.descriptor);

      this.ctx.customModelProperties.unregister(this.provider.descriptor.name);

      this.unregisterEntry?.();
      this.unregisterEntry = undefined;
    }
  },
  params: () => ({
    autoAttach: PD.Boolean(false),
    showTooltip: PD.Boolean(true),
    baseUrl: PD.Text(ValidationReport.DefaultBaseUrl),
  }),
});

//

//

const hasClash = StructureSelectionQuery(
  'Residues with Clashes',
  MS.struct.modifier.union([
    MS.struct.modifier.wholeResidues([
      MS.struct.modifier.union([
        MS.struct.generator.atomGroups({
          'chain-test': MS.core.rel.eq([MS.ammp('objectPrimitive'), 'atomistic']),
          'atom-test': ValidationReport.symbols.hasClash.symbol(),
        }),
      ]),
    ]),
  ]),
  {
    description: 'Select residues with clashes in the wwPDB validation report.',
    category: StructureSelectionCategory.Residue,
    ensureCustomProperties: (ctx, structure) => {
      return ValidationReportProvider.attach(ctx, structure.models[0]);
    },
  },
);

//

export const ValidationReportGeometryQualityPreset = StructureRepresentationPresetProvider({
  id: 'preset-structure-representation-rcsb-validation-report-geometry-uality',
  display: {
    name: 'Validation Report (Geometry Quality)',
    group: 'Annotation',
    description:
      'Color structure based on geometry quality; show geometry clashes. Data from wwPDB Validation Report, obtained via RCSB PDB.',
  },
  isApplicable(a) {
    return a.data.models.length === 1 && ValidationReport.isApplicable(a.data.models[0]);
  },
  params: () => StructureRepresentationPresetProvider.CommonParams,
  async apply(ref, params, plugin) {
    const structureCell = StateObjectRef.resolveAndCheck(plugin.state.data, ref);
    const structure = structureCell?.obj?.data;
    if (!structureCell || !structure) return {};

    await plugin.runTask(
      Task.create('Validation Report', async (runtime) => {
        await ValidationReportProvider.attach(
          { runtime, assetManager: plugin.managers.asset, errorContext: plugin.errorContext },
          structure.models[0],
        );
      }),
    );

    const colorTheme = GeometryQualityColorThemeProvider.name as any;
    const { components, representations } = await AutoPreset.apply(
      ref,
      { ...params, theme: { globalName: colorTheme, focus: { name: colorTheme } } },
      plugin,
    );

    const clashes = await plugin.builders.structure.tryCreateComponentFromExpression(
      structureCell,
      hasClash.expression,
      'clashes',
      { label: 'Clashes' },
    );

    const { update, builder, typeParams, color } = StructureRepresentationPresetProvider.reprBuilder(plugin, params);
    let clashesBallAndStick, clashesRepr;
    if (representations) {
      clashesBallAndStick = builder.buildRepresentation(
        update,
        clashes,
        { type: 'ball-and-stick', typeParams, color: colorTheme },
        { tag: 'clashes-ball-and-stick' },
      );
      clashesRepr = builder.buildRepresentation<any>(
        update,
        clashes,
        { type: ClashesRepresentationProvider.name, typeParams, color },
        { tag: 'clashes-repr' },
      );
    }

    await update.commit({ revertOnError: true });

    return {
      components: { ...components, clashes },
      representations: { ...representations, clashesBallAndStick, clashesRepr },
    };
  },
});

export const ValidationReportDensityFitPreset = StructureRepresentationPresetProvider({
  id: 'preset-structure-representation-rcsb-validation-report-density-fit',
  display: {
    name: 'Validation Report (Density Fit)',
    group: 'Annotation',
    description: 'Color structure based on density fit. Data from wwPDB Validation Report, obtained via RCSB PDB.',
  },
  isApplicable(a) {
    return (
      a.data.models.length === 1 &&
      ValidationReport.isApplicable(a.data.models[0]) &&
      Model.isFromXray(a.data.models[0]) &&
      Model.probablyHasDensityMap(a.data.models[0])
    );
  },
  params: () => StructureRepresentationPresetProvider.CommonParams,
  async apply(ref, params, plugin) {
    const structureCell = StateObjectRef.resolveAndCheck(plugin.state.data, ref);
    const structure = structureCell?.obj?.data;
    if (!structureCell || !structure) return {};

    await plugin.runTask(
      Task.create('Validation Report', async (runtime) => {
        await ValidationReportProvider.attach(
          { runtime, assetManager: plugin.managers.asset, errorContext: plugin.errorContext },
          structure.models[0],
        );
      }),
    );

    const colorTheme = DensityFitColorThemeProvider.name as any;
    return await AutoPreset.apply(
      ref,
      { ...params, theme: { globalName: colorTheme, focus: { name: colorTheme } } },
      plugin,
    );
  },
});

export const ValidationReportRandomCoilIndexPreset = StructureRepresentationPresetProvider({
  id: 'preset-structure-representation-rcsb-validation-report-random-coil-index',
  display: {
    name: 'Validation Report (Random Coil Index)',
    group: 'Annotation',
    description:
      'Color structure based on Random Coil Index. Data from wwPDB Validation Report, obtained via RCSB PDB.',
  },
  isApplicable(a) {
    return (
      a.data.models.length === 1 && ValidationReport.isApplicable(a.data.models[0]) && Model.isFromNmr(a.data.models[0])
    );
  },
  params: () => StructureRepresentationPresetProvider.CommonParams,
  async apply(ref, params, plugin) {
    const structureCell = StateObjectRef.resolveAndCheck(plugin.state.data, ref);
    const structure = structureCell?.obj?.data;
    if (!structureCell || !structure) return {};

    await plugin.runTask(
      Task.create('Validation Report', async (runtime) => {
        await ValidationReportProvider.attach(
          { runtime, assetManager: plugin.managers.asset, errorContext: plugin.errorContext },
          structure.models[0],
        );
      }),
    );

    const colorTheme = RandomCoilIndexColorThemeProvider.name as any;
    return await AutoPreset.apply(
      ref,
      { ...params, theme: { globalName: colorTheme, focus: { name: colorTheme } } },
      plugin,
    );
  },
});
