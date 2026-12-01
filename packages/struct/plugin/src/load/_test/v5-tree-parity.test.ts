/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { afterEach, describe, expect, it } from 'vitest';
import type { StateTree } from '@molstar/core/state';
import { PluginContext } from '@molstar/plugin/context';
import { DefaultPluginSpec } from '@molstar/plugin/default-spec';
import type { StructPlugin, StructPluginInternals } from '../../plugin.js';
import { testStructPlugin } from '../../testing.js';

const Examples = new URL('../../../../../../data/examples/', import.meta.url);
const text = (name: string) => readFileSync(new URL(name, Examples), 'utf8');

const Fixture = '1grm_updated.cif';

/** Two models of one residue: what makes `all-models` build a structure per model. */
const TwoModels = `data_test
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N N . GLY A 1 1 0.000 0.000 0.000 1 10 1 A 1
ATOM 2 C CA . GLY A 1 1 1.450 0.000 0.000 1 10 1 A 1
ATOM 3 N N . GLY A 1 1 0.100 0.000 0.000 1 10 1 A 2
ATOM 4 C CA . GLY A 1 1 1.550 0.000 0.000 1 10 1 A 2
#
`;

/** Struct*'s hierarchy ids and v5's way to the same tree: v5's `model` is its default preset on the model's own type. */
const Cases = [
  { preset: 'default', v5: ['default', {}] },
  { preset: 'model', v5: ['default', { structure: { name: 'model', params: {} } }] },
  { preset: 'all-models', v5: ['all-models', {}] },
] as const;

/**
 * Differences from v5 that are recorded decisions, by hierarchy: the chains v5 has that Struct* does not (`missing`) and
 * the chains Struct* has that v5 does not (`extra`), each with the spec section recording it. A difference not listed
 * fails (AGENTS.md: v5's structure is kept where code relies on it).
 */
const Recorded: Record<string, { missing?: readonly string[]; extra?: readonly string[]; spec: string }> = {};

/** The tree's chains of transformer names from the root, in order, the representations' nodes dropped (their count is a preset's). */
function chains(tree: StateTree): string[] {
  const out: string[] = [];
  const walk = (ref: string, path: string[]) => {
    const name = tree.transforms.get(ref).transformer.definition.name;
    if (name === 'structure-representation-3d') return;
    const next = ref === tree.root.ref ? path : [...path, name];
    const kids = [...tree.children.get(ref).values()];
    if (!kids.length || ref !== tree.root.ref) out.push(next.join(' > '));
    for (const k of kids) walk(k, next);
  };
  walk(tree.root.ref, []);
  // consecutive repeats are one chain (siblings of one kind: a preset's components)
  return out.filter((c, i) => c !== out[i - 1]);
}

let q: StructPlugin | undefined;
let v5: PluginContext | undefined;
afterEach(async () => {
  await q?.dispose();
  v5?.dispose();
  q = v5 = undefined;
});

describe("v5's state tree is Struct*'s load's, by kind and order", () => {
  for (const c of Cases) {
    it(`hierarchy ${c.preset}`, async () => {
      v5 = new PluginContext({ registry: DefaultPluginSpec().registry, behaviors: DefaultPluginSpec().behaviors });
      await v5.init();
      const source = c.preset === 'all-models' ? TwoModels : text(Fixture);
      const data = await v5.builders.data.rawData({ data: source });
      const traj = await v5.builders.structure.parseTrajectory(data, 'mmcif');
      await v5.builders.structure.hierarchy.applyPreset(traj, c.v5[0], c.v5[1] as never);
      const expected = chains(v5.state.data.tree);

      q = await testStructPlugin();
      const r = await q.api.data.loadData({ data: source, format: 'mmcif', hierarchy: c.preset } as never);
      expect(r.ok, JSON.stringify(r)).toBe(true);
      const actual = chains((q as StructPluginInternals).host.engine.state.data.tree);

      const known = Recorded[c.preset];
      const missing = expected.filter((x) => !actual.includes(x));
      const extra = actual.filter((x) => !expected.includes(x));
      // a root structure per model, the same count
      const roots = (tree: StateTree) =>
        [...tree.transforms.values()].filter((x) => x.transformer.definition.name === 'structure-from-model').length;
      const engine = (q as StructPluginInternals).host.engine.state.data.tree;
      expect(roots(engine)).toBe(roots(v5.state.data.tree));
      if (c.preset === 'all-models') expect(roots(engine)).toBe(2);
      expect({ missing, extra }).toEqual({ missing: [...(known?.missing ?? [])], extra: [...(known?.extra ?? [])] });
      // the order of what both have
      const both = (xs: string[], ys: string[]) => xs.filter((x) => ys.includes(x));
      expect(both(actual, expected)).toEqual(both(expected, actual));
      if (known) expect(known.spec).toMatch(/^packages\/struct\/plugin\/_spec\//);
    });
  }
});
