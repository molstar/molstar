/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The the selection design's code mocks: text and data as one target, a named selection, an event's target passed back,
// Loci from the `loci` entry. Imports are the package's entries; `../api/index.js` holds only the viewer.

import { type StructPlugin, type StructPluginSpec, type Target, MinimalStructPluginSpec } from '@molstar/struct-plugin';
import { QueryLanguages } from '@molstar/struct-plugin/default';
import { toLoci } from '@molstar/struct-plugin/loci';

export async function exampleSelection(plugin: StructPlugin) {
  // Text and data are the same target.
  const t1 = plugin.targets.read('A:12-40'); // { select: { address: 'A:12-40' } }
  const t2: Target = { select: { query: 'resn REA', language: 'pymol' } };
  const r = plugin.targets.resolve(t2); // per structure: bundle, counts

  // The selection as a target, kept as a named selection.
  await plugin.commands.run('selection.set', { target: { select: { keyword: 'ligand' } } });
  await plugin.commands.run('selection.save-named', { name: 'Ligands' });

  // A host passes an event's target straight back.
  plugin.on('click', (e) => e.target && plugin.commands.run('focus.set', { target: e.target, frame: true }));

  // Loci for a host that speaks @molstar/model: one per structure the target selects atoms in.
  const loci = toLoci(plugin, plugin.targets.resolve(t1));
  return { r, loci };
}

export async function exampleSelectionGestures(plugin: StructPlugin) {
  // A gesture's pick at the person's level; a command names its own (add, remove, toggle and extend take one).
  const toggled = await plugin.commands.run('selection.toggle', { target: 'A:12', granularity: 'chain' });
  if (toggled.ok) console.log(toggled.value?.count, toggled.value?.target); // `{ count, target }`: what the pick was

  // @ts-expect-error a granularity is one of the levels: there is no 'atom' (it is 'element').
  await plugin.commands.run('selection.add', { target: 'A:12', granularity: 'atom' });
  // @ts-expect-error `selection.invert` answers its count, not the target.
  (await plugin.commands.run('selection.invert')).value?.target;

  // A host lists what its plugin reads: the composed keywords and languages, read-only.
  const words = plugin.targets.keywords.map((k) => k.name);
  const languages = plugin.targets.languages.map((l) => l.id); // MolScript; PyMOL, VMD, Jmol with `QueryLanguages`
  // @ts-expect-error the composition's lists are read-only: a keyword comes from a feature's `targets.keywords`.
  plugin.targets.keywords = [];

  // A measurement the engine could not make is a coded failure, not a throw.
  const m = await plugin.commands.run('measurement.add-distance', {});
  if (!m.ok && m.detail?.code === 'struct.measurement.failed') console.log('no distance:', m.message);
  return { words, languages };
}

// A minimal plugin reads MolScript only; the transpilers are the `QueryLanguages` feature.
export function withTranspilers(): StructPluginSpec {
  const minimal = MinimalStructPluginSpec();
  // @ts-expect-error a feature is not narrowed by options: `QueryLanguages` has no `with`.
  QueryLanguages.with({ languages: ['pymol'] });
  return { ...minimal, features: [...minimal.features, QueryLanguages] };
}
