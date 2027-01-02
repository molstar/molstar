/**
 * Copyright (c) 2021-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { PluginBehavior } from '@molstar/engine/behavior/behavior';
import { Loci } from '@molstar/model/model/loci';
import { DefaultQueryRuntimeTable } from '@molstar/model/script/runtime/query/compiler';
import { PLDDTConfidenceColorThemeProvider } from './color/plddt.js';
import { QualityAssessment, QualityAssessmentProvider } from './prop.js';
import { Unit } from '@molstar/model/model/structure';
import { CustomModelProperty } from '@molstar/model/props/common/custom-model-property';
import { StructureSelectionCategory, StructureSelectionQuery } from '@molstar/engine/state/queries/structure/query';
import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import { OrderedSet } from '@molstar/core/data/int';
import { cantorPairing } from '@molstar/core/data/util';
import { QmeanScoreColorThemeProvider } from './color/qmean.js';
import { StructureRepresentationPresetProvider } from '@molstar/engine/state/builder/structure/representation-presets/types';
import { AutoPreset } from '@molstar/engine/state/builder/structure/representation-presets/auto';
import { StateObjectRef } from '@molstar/core/state';
import { MAPairwiseScorePlotPanel } from './pairwise/ui.js';
import { PluginConfigItem } from '@molstar/engine/config';
import type { PluginRegistryEntry } from '@molstar/engine/spec';

export const MAQualityAssessmentConfig = {
  EnablePairwiseScorePlot: new PluginConfigItem('ma-quality-assessment-prop.enable-pairwise-score-plot', true),
};

export const MAQualityAssessment = PluginBehavior.create<{ autoAttach: boolean; showTooltip: boolean }>({
  name: 'ma-quality-assessment-prop',
  category: 'custom-props',
  display: {
    name: 'Quality Assessment',
    description: 'Data included in Model Archive files.',
  },
  ctor: class extends PluginBehavior.Handler<{ autoAttach: boolean; showTooltip: boolean }> {
    private provider = QualityAssessmentProvider;

    private labelProvider = {
      label: (loci: Loci): string | undefined => {
        if (!this.params.showTooltip) return;
        return metricLabels(loci)?.join('</br>');
      },
    };

    private unregisterEntry: (() => void) | undefined;

    register(): void {
      DefaultQueryRuntimeTable.addCustomProp(this.provider.descriptor);

      this.ctx.customModelProperties.register(this.provider, this.params.autoAttach);

      const entry: PluginRegistryEntry = {
        structure: {
          themes: { color: [PLDDTConfidenceColorThemeProvider, QmeanScoreColorThemeProvider] },
          presets: { representation: [QualityAssessmentPLDDTPreset, QualityAssessmentQmeanPreset] },
          selectionQueries: [confidentPLDDT],
        },
        lociLabels: [this.labelProvider],
      };
      this.unregisterEntry = this.ctx.register(entry);

      if (this.ctx.config.get(MAQualityAssessmentConfig.EnablePairwiseScorePlot)) {
        this.ctx.customStructureControls.set('ma-quality-assessment-pairwise-plot', MAPairwiseScorePlotPanel as any);
      }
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

      this.ctx.customStructureControls.delete('ma-quality-assessment-pairwise-plot');
    }
  },
  params: () => ({
    autoAttach: PD.Boolean(false),
    showTooltip: PD.Boolean(true),
  }),
});

//

function plddtCategory(score: number) {
  if (score > 50 && score <= 70) return 'Low';
  if (score > 70 && score <= 90) return 'Confident';
  if (score > 90) return 'Very high';
  return 'Very low';
}

function buildLabel(metric: QualityAssessment.Local, scoreAvg: number, countInfo: string) {
  let label = metric.name;
  if (metric.type !== metric.name) label += ` (${metric.type})`;
  if (countInfo) label += countInfo;
  label += `: ${scoreAvg.toFixed(2)}`;
  if (metric.kind === 'pLDDT') label += ` <small>(${plddtCategory(scoreAvg)})</small>`;
  return label;
}

interface MetricAggregate {
  metric: QualityAssessment.Local;
  scoreSum: number;
  seenResidues: Set<number>;
}

function metricLabels(loci: Loci): string[] | undefined {
  if (loci.kind !== 'element-loci') return;
  if (loci.elements.length === 0) return;

  const seenMetrics: MetricAggregate[] = [];
  const aggregates = new Map<string, MetricAggregate>();

  for (const { indices, unit } of loci.elements) {
    // once attached to a model of the file, for each of them
    if (!Unit.isAtomic(unit) || !unit.model.customProperties.has(QualityAssessmentProvider.descriptor)) continue;
    const metrics = QualityAssessment.fromModel(unit.model).local;

    const residueIndex = unit.model.atomicHierarchy.residueAtomSegments.index;
    const { elements } = unit;

    for (const metric of metrics) {
      const key = `${metric.name}-${metric.type}`;
      let aggregate = aggregates.get(key);
      if (!aggregate) {
        aggregate = { metric, scoreSum: 0, seenResidues: new Set() };
        aggregates.set(key, aggregate);
        seenMetrics.push(aggregate);
      }

      const values = metric.values;
      const { seenResidues } = aggregate;

      OrderedSet.forEach(indices, (idx) => {
        const eI = elements[idx];
        const rI = residueIndex[eI];

        const residueKey = cantorPairing(rI, unit.id);
        if (seenResidues.has(residueKey)) return;

        const score = values.get(residueIndex[eI]);
        if (typeof score === 'undefined') return;

        aggregate!.scoreSum += score;
        aggregate!.seenResidues.add(residueKey);
      });
    }
  }

  // a residue may have no score (a water)
  const scored = seenMetrics.filter((m) => m.seenResidues.size > 0);
  if (scored.length === 0) return;

  const labels: string[] = [];
  for (const { metric, scoreSum, seenResidues } of scored) {
    let countInfo = '';
    if (seenResidues.size > 1) {
      countInfo = ` <small>(${seenResidues.size} Residues avg.)</small>`;
    }
    const scoreAvg = scoreSum / seenResidues.size;
    const label = buildLabel(metric, scoreAvg, countInfo);
    labels.push(label);
  }

  return labels;
}

//

const confidentPLDDT = StructureSelectionQuery(
  'Confident pLDDT (> 70)',
  MS.struct.modifier.union([
    MS.struct.modifier.wholeResidues([
      MS.struct.modifier.union([
        MS.struct.generator.atomGroups({
          'chain-test': MS.core.rel.eq([MS.ammp('objectPrimitive'), 'atomistic']),
          'residue-test': MS.core.rel.gr([QualityAssessment.symbols.pLDDT.symbol(), 70]),
        }),
      ]),
    ]),
  ]),
  {
    description: 'Select residues with a pLDDT > 70 (confident).',
    category: StructureSelectionCategory.Validation,
    ensureCustomProperties: (ctx, structure) =>
      CustomModelProperty.attachToModels(ctx, QualityAssessmentProvider, structure.models),
  },
);

//

export const QualityAssessmentPLDDTPreset = StructureRepresentationPresetProvider({
  id: 'preset-structure-representation-ma-quality-assessment-plddt',
  display: {
    name: 'Quality Assessment (pLDDT)',
    group: 'Annotation',
    description: 'Color structure based on pLDDT Confidence.',
  },
  isApplicable(a) {
    return !!a.data.models.some((m) => QualityAssessment.isApplicable(m, 'pLDDT'));
  },
  params: () => StructureRepresentationPresetProvider.CommonParams,
  async apply(ref, params, plugin) {
    const structureCell = StateObjectRef.resolveAndCheck(plugin.state.data, ref);
    const structure = structureCell?.obj?.data;
    if (!structureCell || !structure) return {};

    const colorTheme = PLDDTConfidenceColorThemeProvider.name as any;
    return await AutoPreset.apply(
      ref,
      { ...params, theme: { globalName: colorTheme, focus: { name: colorTheme } } },
      plugin,
    );
  },
});

export const QualityAssessmentQmeanPreset = StructureRepresentationPresetProvider({
  id: 'preset-structure-representation-ma-quality-assessment-qmean',
  display: {
    name: 'Quality Assessment (QMEAN)',
    group: 'Annotation',
    description: 'Color structure based on QMEAN Score.',
  },
  isApplicable(a) {
    return !!a.data.models.some((m) => QualityAssessment.isApplicable(m, 'qmean'));
  },
  params: () => StructureRepresentationPresetProvider.CommonParams,
  async apply(ref, params, plugin) {
    const structureCell = StateObjectRef.resolveAndCheck(plugin.state.data, ref);
    const structure = structureCell?.obj?.data;
    if (!structureCell || !structure) return {};

    const colorTheme = QmeanScoreColorThemeProvider.name as any;
    return await AutoPreset.apply(
      ref,
      { ...params, theme: { globalName: colorTheme, focus: { name: colorTheme } } },
      plugin,
    );
  },
});
