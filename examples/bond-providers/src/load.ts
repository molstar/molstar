/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Paul Pillot <paul.pillot@tandemai.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { CCDFormat } from '@molstar/model/formats/structure/mmcif';
import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import type { StructPlugin } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import type { Bonds, Loaded, Removals } from './extension.js';

export type { Bonds, Removals } from './extension.js';

// Loading the two sides (the bond-order benchmark's plan §7): the file is downloaded once and its bytes given to both
// plugins. Left, the file as served with its built-in bonds; right, the same file through the removals, with the bonds
// of the provider under test. Each a run of the example's `bond-providers.load`, then the look's preset.

/** A PDB entry (`models.rcsb.org`'s BinaryCIF) or a CCD component at its ideal or model coordinates. */
export interface Source {
  kind: 'pdb' | 'ccd';
  id: string;
  coords: CCDFormat.CoordinateType;
}

/** The right side's load: its parse (the removals updated in place), trajectory, model and structure. */
export type Tested = Loaded;

/** The file's bytes, BinaryCIF for an entry, mmCIF text for a component. */
export async function download(source: Source): Promise<Uint8Array<ArrayBuffer> | string> {
  const url =
    source.kind === 'pdb'
      ? `https://models.rcsb.org/${source.id.toLowerCase()}.bcif`
      : `https://files.rcsb.org/ligands/download/${source.id}.cif`;
  const response = await fetch(url);
  if (!response.ok) throw new Error(`${source.id}: ${response.status} ${response.statusText} (${url})`);
  return source.kind === 'pdb' ? new Uint8Array(await response.arrayBuffer()) : response.text();
}

function presetOf(source: Source) {
  return source.kind === 'pdb' ? 'polymer-and-ligand' : 'atomic-detail';
}

async function show(
  plugin: StructPlugin,
  source: Source,
  data: Uint8Array<ArrayBuffer> | string,
  more: { removals?: Removals; bonds?: Bonds },
): Promise<Loaded> {
  const cleared = await plugin.api.session.clear({ confirm: true });
  if (!cleared.ok) throw new Error(cleared.message);
  // two runs, not a group: a preset's target resolves over the scene, which shows the structure once its load is a step
  const loaded = await plugin.commands.run('bond-providers.load', {
    data,
    label: source.id,
    kind: source.kind,
    coords: source.coords,
    ...more,
  });
  if (!loaded.ok) throw new Error(loaded.message);
  const value = loaded.value as Loaded;
  const preset = await plugin.api.structure.applyPreset({
    target: { structures: [value.structure], select: { keyword: 'all' } },
    preset: presetOf(source),
  });
  if (!preset.ok) throw new Error(preset.message);
  return value;
}

/** Left: the file as served, its built-in bonds. */
export async function showServed(plugin: StructPlugin, source: Source, data: Uint8Array<ArrayBuffer> | string) {
  await show(plugin, source, data, {});
  await plugin.api.camera.reset();
}

/** Right: the file through the removals, with `bonds`. */
export function showTested(
  plugin: StructPlugin,
  source: Source,
  data: Uint8Array<ArrayBuffer> | string,
  removals: Removals,
  bonds: Bonds,
): Promise<Tested> {
  return show(plugin, source, data, { removals, bonds });
}

/** The right side's bonds switched in place (`structure.set-bonds`). */
export async function setBonds(plugin: StructPlugin, tested: Tested, bonds: Bonds) {
  return plugin.api.structure.setBonds({ structure: tested.structure, provider: bonds.provider, params: bonds.params });
}

/** Applies other removals to the right side: parsed again, what depends on it updated (the camera kept). */
export async function updateRemovals(plugin: StructPlugin, tested: Tested, removals: Removals) {
  const r = await plugin.commands.run('bond-providers.set-removals', { parse: tested.parse, removals });
  if (!r.ok) throw new Error(r.message);
}

/** Whether the right side's model states its bond orders, so that `auto` keeps them (plan §7). */
export async function statesOrders(plugin: StructPlugin, tested: Tested) {
  const r = await plugin.commands.run('bond-providers.states-orders', {
    trajectory: tested.trajectory,
    modelIndex: tested.modelIndex,
  });
  return r.ok && r.value === true;
}

/** A copy to focus: its `label_asym_id` and `auth_seq_id`. */
export async function focusOn(plugin: StructPlugin, asym: string, seq: number) {
  // a query already compiled (plugin › Targets): the copy by its label chain and its author number
  const expression = MS.struct.generator.atomGroups({
    'chain-test': MS.core.rel.eq([MS.ammp('label_asym_id'), asym]),
    'residue-test': MS.core.rel.eq([MS.ammp('auth_seq_id'), seq]),
  }) as { readonly head: unknown; readonly args?: unknown };
  const r = await plugin.api.focus.set({ target: { select: { expression }, label: `${asym} ${seq}` } });
  if (!r.ok) throw new Error(r.message);
}
