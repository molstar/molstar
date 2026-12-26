/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A component that cannot be made is taken away by `tryCreateComponent`: what was made beside it stays, and an act that
// made nothing is no undo step.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { PluginContext } from '@molstar/engine/context';
import { DefaultRegistry } from '@molstar/engine/default-registry';
import { StructureSelectionQuery } from '@molstar/engine/state/queries/structure/query';
import type { Expression } from '@molstar/struct-query-language/language/expression';
import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import { StructureRepresentationPresetProvider } from '../../builder/structure/representation-presets/types.js';

const Pdb = `ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00  0.00           N
ATOM      2  CA  ALA A   1      11.639   6.071  -5.147  1.00  0.00           C
END
`;
/** Its symbol is of no language: the component's cell fails. */
const Failing = { head: { name: 'no.such.symbol' }, args: [] } as unknown as Expression;

const Preset = StructureRepresentationPresetProvider({
  id: 'test-failed-component',
  display: { name: 'Test' },
  async apply(ref, _, plugin) {
    const { structure } = plugin.builders;
    const all = await structure.tryCreateComponentStatic(ref, 'all');
    const failing = await structure.tryCreateComponentFromExpression(ref, Failing, 'failing');
    return { components: { all, failing } };
  },
});

let plugin: PluginContext;
const manager = () => plugin.managers.structure.component;
const components = () => plugin.managers.structure.hierarchy.current.structures[0].components.map((c) => c.cell.status);
const add = (expression: Expression) =>
  manager().add({
    selection: StructureSelectionQuery('Test', expression),
    options: { checkExisting: false, label: '' },
    representation: 'none',
  });

describe('a component that cannot be made', () => {
  beforeEach(async () => {
    vi.spyOn(console, 'error').mockImplementation(() => {});
    plugin = new PluginContext({ behaviors: [], registry: [...DefaultRegistry] });
    await plugin.init();
    const { data, structure } = plugin.builders;
    const trajectory = await structure.parseTrajectory(await data.rawData({ data: Pdb }), 'pdb');
    await structure.createStructure(await structure.createModel(trajectory));
  });
  afterEach(() => plugin.dispose());

  it('leaves the others of its preset, one undo step', async () => {
    await manager().applyPreset(plugin.managers.structure.hierarchy.current.structures, Preset);
    expect(components()).toEqual(['ok']);
    expect(plugin.state.data.latestUndoLabel).toBe('Preset');
  });

  it('is no undo step alone, nor is an empty one', async () => {
    await add(Failing);
    await add(MS.struct.generator.empty());
    expect(components()).toEqual([]);
    expect(plugin.state.data.canUndo).toBe(false);
  });
});
