/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The the selection design's code mocks: text and data as one target, a named selection, an event's target passed back,
// Loci from the `loci` entry. `../api/index.js` stands for `@molstar/struct-plugin` and its `/loci` entry.

import { type StructPlugin, type Target, toLoci } from '../api/index.js';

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

  // Loci for a host that speaks @molstar/model.
  const loci = toLoci(plugin, plugin.targets.resolve(t1));
  return { r, loci };
}
