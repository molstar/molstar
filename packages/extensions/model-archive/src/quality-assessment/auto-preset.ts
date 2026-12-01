/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The extension's default representation preset: Mol*'s automatic one, colored by the model's own confidence score
// when it carries one (pLDDT first, then QMEAN), so a predicted model opens colored by it, as v5's "Automatic (w/
// Annotation)" did. A structure without a score gets the automatic preset as it is.

import { StateObjectRef } from '@molstar/core/state';
import { AutoPreset } from '@molstar/plugin/state/builder/structure/representation-presets/auto';
import { StructureRepresentationPresetProvider } from '@molstar/plugin/state/builder/structure/representation-presets/types';
import { PLDDTConfidenceColorThemeProvider } from './color/plddt.js';
import { QmeanScoreColorThemeProvider } from './color/qmean.js';
import { QualityAssessment } from './prop.js';

type QaModel = Parameters<typeof QualityAssessment.isApplicable>[0];

/** The color theme of the score the models carry: pLDDT if any has it, else QMEAN, else none. */
export function qualityThemeOf(models: readonly QaModel[]) {
  const carries = (metric: 'pLDDT' | 'qmean') => models.some((m) => QualityAssessment.isApplicable(m, metric));
  if (carries('pLDDT')) return PLDDTConfidenceColorThemeProvider.name;
  if (carries('qmean')) return QmeanScoreColorThemeProvider.name;
  return undefined;
}

type PresetParams = StructureRepresentationPresetProvider.Params<typeof AutoPreset>;

/** `params` with the color theme, and the focus's, set to `name`. */
function coloredBy(params: PresetParams, name: string): PresetParams {
  const theme = params.theme ?? {};
  const named = name as NonNullable<NonNullable<PresetParams['theme']>['globalName']>;
  return { ...params, theme: { ...theme, globalName: named, focus: { ...theme.focus, name: named } } };
}

export const QualityAutoPreset = StructureRepresentationPresetProvider({
  id: 'model-archive.preset.auto',
  display: {
    name: 'Automatic (quality)',
    group: 'Annotation',
    description: "The automatic representation, colored by the model's pLDDT or QMEAN when it carries one.",
  },
  isApplicable: () => true,
  params: () => StructureRepresentationPresetProvider.CommonParams,
  async apply(ref, params, plugin) {
    const models = StateObjectRef.resolveAndCheck(plugin.state.data, ref)?.obj?.data.models;
    if (!models) return {};
    const theme = qualityThemeOf(models);
    return AutoPreset.apply(ref, theme ? coloredBy(params, theme) : params, plugin);
  },
});
