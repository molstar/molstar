/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import type { QueryTurns } from '@molstar/model/model/structure';
import { PluginContext } from '@molstar/engine/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { StructureComponent } from '@molstar/engine/state/transforms/structure/selection';
import { afterEach, expect, it } from 'vitest';

// The page's turns in a plugin's own updates (`query-work.ts`), a turn due at every place where one can be taken.

const Cif = readFileSync(new URL('../../../../../data/examples/1crn.cif', import.meta.url), 'utf8');

let plugin: PluginContext;
afterEach(() => plugin.dispose());

async function setup() {
  plugin = new PluginContext({ registry: DefaultPluginSpec().registry, behaviors: [] });
  await plugin.init();
  const { structure } = plugin.builders;
  const data = await plugin.builders.data.rawData({ data: Cif });
  const model = await structure.createModel(await structure.parseTrajectory(data, 'mmcif'));
  const { ref } = await structure.createStructure(model);
  const { queryWork } = plugin;
  Object.defineProperty((queryWork as unknown as { turns: QueryTurns }).turns, 'isDue', { get: () => true, set() {} });
  /** The number of the parts being made at each turn. */
  const turns: number[] = [];
  let hears = () => {};
  queryWork.told = ({ max }) => {
    turns.push(max);
    hears();
  };
  const parts = (count: number) => {
    const b = plugin.build().to(ref);
    for (let i = 0; i < count; i++) {
      const params = MS.struct.generator.atomGroups({ 'atom-test': MS.core.rel.gr([MS.ammp('id'), i]) });
      b.apply(StructureComponent, { type: { name: 'expression', params }, label: 'Part' });
    }
    return b;
  };
  const { cells } = plugin.state.data;
  const made = () =>
    [...cells.values()].filter((c) => c.status === 'ok' && c.transform.params?.label === 'Part').length;
  return { parts, made, turns, onTurn: (f: () => void) => (hears = f) };
}

it('an edit queued behind a frame has its turns, the frame none', async () => {
  const { parts, made, turns } = await setup();
  const [two, five] = [parts(2), parts(5)];
  const frame = plugin.queryWork.asFrame(() => two.commit());
  const edit = five.commit();
  await frame;
  await edit;
  expect(made()).toBe(7);
  expect(turns.length).toBeGreaterThan(5);
  expect(new Set(turns)).toEqual(new Set([5]));
});

it('a plugin disposed of in a turn makes no more of the change', async () => {
  const { parts, made, turns, onTurn } = await setup();
  onTurn(() => turns.length === 3 && plugin.dispose());
  await parts(20)
    .commit()
    .catch(() => {});
  expect(turns).toHaveLength(3);
  expect(made()).toBeLessThan(2);
});
