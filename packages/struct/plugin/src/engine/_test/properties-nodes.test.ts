/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { StateTransformer } from '@molstar/core/state';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CustomPropertyDescriptor } from '@molstar/model/model/custom-property';
import type { Structure } from '@molstar/model/model/structure';
import { CustomStructureProperty } from '@molstar/model/props/common/custom-structure-property';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import { propertiesNodeOf, StructurePropertiesId } from '../properties-nodes.js';

// v5's properties nodes as the plugin relies on them (plugin › Loading › Hierarchy): a property set through the node
// is a param update; one the params no longer name reads its defaults (an undo of its first set, a replay); one whose
// owner unregistered is skipped, the rest attached.

let p: SceneTestPlugin;
let structure: string;
beforeAll(async () => {
  p = await sceneTestPlugin();
  structure = (await load1cbs(p.engine)).structure;
  await p.engine
    .build()
    .to(structure)
    .apply(StateTransformer.get(StructurePropertiesId) as never)
    .commit();
});
afterAll(() => p.dispose());

const provider = (name: string) =>
  CustomStructureProperty.createProvider({
    label: name,
    descriptor: CustomPropertyDescriptor({ name }),
    type: 'root',
    defaultParams: { source: PD.Numeric(1) },
    getParams: () => ({ source: PD.Numeric(1) }),
    isApplicable: () => true,
    obtain: async (_ctx, _data, props) => ({ value: `read from ${props.source}` }),
  });

type Params = { autoAttach: string[]; properties: Record<string, unknown> };
const node = () => propertiesNodeOf(p.engine, structure)!;
const update = (params: Params) =>
  p.engine
    .build()
    .to(node().ref)
    .update(params as never)
    .commit();
const data = () => p.engine.state.data.cells.get(structure)!.obj!.data as Structure;
/** The tree back as it was (an undo: the engine's own params restore, no normalization). */
const restore = (tree: typeof p.engine.state.data.tree) =>
  p.engine.runTask(p.engine.state.data.updateTree(tree, { doNotLogTiming: true }));

describe("v5's properties nodes", () => {
  it('a property the params no longer name reads its defaults again', async () => {
    const A = provider('test-properties-a');
    p.engine.customStructureProperties.register(A, false);
    try {
      const before = p.engine.state.data.tree;
      const was = node().params as Params;
      await update({ ...was, properties: { ...was.properties, [A.descriptor.name]: { source: 5 } } });
      expect(A.props(data()).source).toBe(5);
      await restore(before);
      expect((node().params as Params).properties[A.descriptor.name]).toBeUndefined();
      expect(A.props(data()).source).toBe(1);
    } finally {
      p.engine.customStructureProperties.unregister(A.descriptor.name);
    }
  });

  it('a property whose owner unregistered is skipped, never a throw; the rest attached', async () => {
    const A = provider('test-properties-gone');
    const B = provider('test-properties-kept');
    p.engine.customStructureProperties.register(A, false);
    p.engine.customStructureProperties.register(B, false);
    try {
      const was = node().params as Params;
      const both = { ...was.properties, [A.descriptor.name]: { source: 3 }, [B.descriptor.name]: { source: 4 } };
      await update({ ...was, properties: both });
      const named = p.engine.state.data.tree;
      await update({ ...was, properties: { ...both, [B.descriptor.name]: { source: 6 } } });
      // A's owner unmounts; the tree that names it comes back (an undo)
      p.engine.customStructureProperties.unregister(A.descriptor.name);
      await restore(named);
      expect(p.engine.state.data.cells.get(node().ref)?.status).toBe('ok');
      expect(B.props(data()).source).toBe(4);
    } finally {
      p.engine.customStructureProperties.unregister(B.descriptor.name);
    }
  });
});
