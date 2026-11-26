/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The the presets design's code mocks: a pure preset, applying it headless, a dry run of what a preset would change, a
// load with presets and the auto rule's numbers set by the host. Imports are the package's; `../api/index.js` holds only what it lacks (the viewer, `loci`, stock formats).

import { createStructPlugin, type StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { CommonPresetParams, component, repr, type StructPreset } from '@molstar/struct-plugin/features/look/presets';

// A feature's preset, pure.
export const PolymerAndLigand: StructPreset<typeof CommonPresetParams> = {
  id: 'polymer-and-ligand',
  kind: 'representation',
  title: 'Polymer and ligand',
  group: 'Basic',
  params: () => CommonPresetParams,
  build: (facts, p) => ({
    nodes: [
      component('polymer', 'Polymer', [repr('cartoon', { color: p.theme.global ?? 'chain-id' })]),
      component('ligand', 'Ligand', [
        repr('ball-and-stick', { color: 'element-symbol', colorParams: { carbon: p.theme.carbon } }),
      ]),
      ...(facts.hasCarbohydrates ? [component('branched', 'Carbohydrate', [repr('carbohydrate')])] : []),
    ],
  }),
};

export async function examplePresets(plugin: StructPlugin) {
  // Applying, headless; one undo step.
  await plugin.commands.run('structure.apply-preset', {
    target: '@structure-1',
    preset: 'polymer-and-ligand',
    mode: 'replace',
  });
  await plugin.api.structure.applyPreset({ preset: 'auto' }); // the selection's structures, else all

  // Previewing what a preset would do, without applying: the same command, a dry run.
  const result = plugin.models.presets.build('structure-1', 'molecular-surface', { quality: 'high' });
  const patch = await plugin.commands.run(
    'structure.apply-preset',
    { target: '@structure-1', preset: 'molecular-surface', params: { quality: 'high' } },
    { dryRun: true },
  ); // what would change: added, removed, changed

  // A load with presets and the auto rule's numbers set by the host.
  const plugin2 = await createStructPlugin({
    ...DefaultStructPluginSpec(),
    config: { presets: { auto: { gapRatio: 4 } } },
  });
  await plugin2.api.data.loadEntry({ ids: ['1cbs'], hierarchy: 'default', preset: 'auto' });
  return { result, patch };
}
