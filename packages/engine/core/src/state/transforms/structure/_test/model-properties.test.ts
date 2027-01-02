/**
 * Copyright (c) 2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CustomPropertyDescriptor } from '@molstar/model/model/custom-property';
import type { Model } from '@molstar/model/model/structure';
import { CustomModelProperty } from '@molstar/model/props/common/custom-model-property';
import type { PluginContext } from '@molstar/engine/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { CustomModelProperties, ModelFromTrajectory } from '@molstar/engine/state/transforms/structure/hierarchy';
import { createPlaybackPlugin } from '../../../animation/_test/harness.js';

// The properties nodes of two structures of one file: a property taken back from one is what the other names for the
// same values, else the default.

const TwoModels = [1, 2]
  .flatMap((n) => [
    `MODEL        ${n}`,
    `ATOM      1  CA  ALA A   1      ${n}.000   0.000   0.000  1.00  0.00           C`,
    'ENDMDL',
  ])
  .join('\n');

let plugin: PluginContext | undefined;
afterEach(() => {
  plugin?.dispose();
  plugin = undefined;
});

async function setup(type: CustomModelProperty.Type, shown: readonly [a: number, b: number]) {
  plugin = (await createPlaybackPlugin(DefaultPluginSpec())).plugin;
  const p = plugin;
  const state = p.state.data;
  const data = await p.builders.data.rawData({ data: TwoModels });
  const trajectory = await p.builders.structure.parseTrajectory(data, 'pdb');
  const params = { tag: PD.Text('') };
  const name = `test-nodes-${type}`;
  const node = async (modelIndex: number) => {
    const model = await p.build().to(trajectory).apply(ModelFromTrajectory, { modelIndex }).commit();
    const properties = await p.build().to(model).apply(CustomModelProperties).commit();
    return {
      ref: model.ref,
      model: () => state.cells.get(properties.ref)!.obj!.data as Model,
      set: (tag: string) =>
        p
          .build()
          .to(properties)
          .update({ autoAttach: [], properties: { [name]: { tag } } })
          .commit(),
      show: (modelIndex: number) => p.build().to(model).update({ modelIndex }).commit(),
    };
  };
  const [a, b] = [await node(shown[0]), await node(shown[1])];
  // as of an extension loaded on demand: the nodes name it once it is set
  const property = CustomModelProperty.createProvider({
    label: 'Test',
    descriptor: CustomPropertyDescriptor({ name }),
    type,
    defaultParams: params,
    getParams: () => params,
    isApplicable: () => true,
    obtain: async (_ctx, _model, { tag }) => ({ value: tag }),
  });
  p.customModelProperties.register(property, false);
  const models = [a.model(), b.model()];
  const remove = async (...nodes: { ref: string }[]) => {
    const update = p.build();
    for (const { ref } of nodes) update.delete(ref);
    await update.commit();
  };
  /** The tree as it is; an undo puts it back. */
  const tree = () => state.tree.asImmutable();
  const undoTo = (then: ReturnType<typeof tree>) => p.runTask(state.updateTree(then));
  return { a, b, remove, tree, undoTo, tags: () => models.map((m) => property.props(m).tag) };
}

describe('the properties nodes of two structures', () => {
  it.each(['undone', 'removed'])('of two models, one %s after it has shown the other’s: each its own', async (how) => {
    const { a, b, remove, tree, undoTo, tags } = await setup('per-model', [0, 1]);
    const start = tree();
    await b.set('b');
    const before = tree();
    await a.set('a');
    await a.show(1);
    await a.show(0);
    expect(tags()).toEqual(['a', 'a']);
    await (how === 'undone' ? undoTo(before) : remove(a));
    expect(tags()).toEqual(['', 'b']);
    await undoTo(start);
    expect(tags()).toEqual(['', '']);
  });

  it.each([
    ['per-model', [0, 0]],
    ['static', [0, 1]],
  ] as const)('that share the values (%s): undone, what the other names', async (type, shown) => {
    const { a, b, tree, undoTo, tags } = await setup(type, shown);
    const start = tree();
    await a.set('a');
    const before = tree();
    await b.set('b');
    expect(tags()).toEqual(['b', 'b']);
    await undoTo(before);
    expect(tags()).toEqual(['a', 'a']);
    await undoTo(start);
    expect(tags()).toEqual(['', '']);
  });

  it('that share none (dynamic): undone, the other’s stay', async () => {
    const { a, b, tree, undoTo, tags } = await setup('dynamic', [0, 1]);
    await a.set('a');
    const before = tree();
    await b.set('b');
    expect(tags()).toEqual(['a', 'b']);
    await undoTo(before);
    expect(tags()).toEqual(['a', '']);
  });

  it('both taken out at once: the default, not what the other named', async () => {
    const { a, b, remove, tags } = await setup('per-model', [0, 0]);
    await a.set('a');
    await b.set('b');
    await remove(a, b);
    expect(tags()).toEqual(['', '']);
  });
});
