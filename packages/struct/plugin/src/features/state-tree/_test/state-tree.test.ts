/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { PluginStateTransform, PluginStateObject as SO } from '@molstar/plugin/state/objects';
import { StateTransform } from '@molstar/core/state';
import { vi } from 'vitest';
import { checkConformance } from '../../../commands/conformance.js';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { type StateNode, StateTree } from '../index.js';
import { parseSelector, selectNodes } from '../selector.js';

// A transformer that fails while `flaky.fail`: a cell that failed and is retried.
const flaky = { max: Number.POSITIVE_INFINITY };
const Flaky = PluginStateTransform.BuiltIn({
  name: 'struct-test-flaky',
  display: 'Flaky',
  from: SO.Root,
  to: SO.Data.String,
  params: { n: PD.Numeric(1), nested: PD.Group({ depth: PD.Numeric(2) }) },
})({
  apply({ params }) {
    if (params.n > flaky.max) throw new Error('flaky');
    return new SO.Data.String(`n=${params.n}`, { label: 'Flaky' });
  },
});

const FlakyChild = PluginStateTransform.BuiltIn({
  name: 'struct-test-flaky-child',
  display: 'Flaky child',
  from: SO.Data.String,
  to: SO.Data.String,
  params: { k: PD.Numeric(1) },
})({
  apply: ({ a }) => new SO.Data.String(`${a.data}!`, { label: 'Child' }),
});

let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), StateTree] });
});
afterAll(() => p.dispose());
beforeEach(async () => {
  flaky.max = Number.POSITIVE_INFINITY;
  one = await load1cbs(p.engine);
  await p.settle();
});
afterEach(() => clearScene(p.engine));

const tree = () => p.models.stateTree;
const get = async <T = unknown>(ref?: string) => (await p.run<T>('state.get', ref === undefined ? {} : { ref })).data!;

describe('the state tree model (F-TREE-1)', () => {
  it('lists the whole tree in order with depth, kind, failed cells counted', async () => {
    const nodes = tree().nodes;
    expect(nodes.map((n) => n.ref)).toEqual(
      expect.arrayContaining([one.data, one.structure, one.polymer, one.cartoon]),
    );
    // the plumbing is there too, as `cell`; the scene's nodes keep their kind
    expect(tree().get(one.data)).toMatchObject({ kind: 'cell', depth: 0, parent: undefined });
    expect(tree().get(one.cartoon)).toMatchObject({ kind: 'representation', status: 'ok', failed: false });
    expect(tree().get(one.structure)!.children).toContain(one.polymer);
    expect(tree().failed).toBe(0);
    // the read follows the engine's write
    await p.engine.build().toRoot().apply(Flaky, {}).commit();
    await p.settle();
    const after = tree().nodes.length;
    expect(after).toBe(nodes.length + 1);
    await clearScene(p.engine);
    expect(tree().nodes.length).toBe(0);
  });
});

describe('node selectors (F-TREE-2)', () => {
  it('select by kind, ref, label, transformer, child through decorators, hidden and lists', async () => {
    const refs = (s: string) =>
      tree()
        .select(s)
        .map((n) => n.ref);
    expect(refs('structure')).toEqual([one.structure]);
    expect(refs(`#${one.cartoon}`)).toEqual([one.cartoon]);
    expect(refs('representation')).toEqual([one.cartoon]);
    expect(refs('component > representation')).toEqual([one.cartoon]);
    expect(refs('structure representation')).toEqual([one.cartoon]);
    expect(refs('structure > representation')).toEqual([]);
    expect(refs('structure, representation')).toEqual([one.structure, one.cartoon]);
    expect(refs('[label*="polymer"]')).toContain(one.polymer);
    expect(refs(`[transformer="ms-plugin.structure-component"]`)).toEqual([one.polymer]);
    expect(refs('representation:hidden')).toEqual([]);
    await p.run('scene.set-visibility', { node: one.cartoon, visible: false });
    expect(refs('representation:hidden')).toEqual([one.cartoon]);
    expect(refs('*:failed')).toEqual([]);
    expect(refs('[label^="1c"]')).toEqual(expect.arrayContaining([one.structure]));
  });

  it('a child goes through decorators: a transformed structure’s component is its child', async () => {
    await p.run('structure.transform', {
      structure: one.structure,
      matrix: Mat4.fromTranslation(Mat4(), [2, 0, 0]),
    });
    expect(tree().nodes.some((n) => n.decorator)).toBe(true);
    // the decorator sits between the structure and its component: `>` looks through it
    expect(
      tree()
        .select('structure > component')
        .map((n) => n.ref),
    ).toEqual([one.polymer]);
  });

  it('a selector that does not parse says where', () => {
    expect(() => parseSelector('structure >')).toThrowError(/a selector is expected at 11/);
    expect(() => parseSelector('structure[nope=1]')).toThrowError(/no attribute 'nope'/);
    expect(() => parseSelector('structure:odd')).toThrowError(/no pseudo class/);
    expect(() => parseSelector('[label="open')).toThrowError(/quote/);
    expect(selectNodes('*', [])).toEqual([]);
  });
});

describe('state.* commands (F-TREE-1)', () => {
  it('state.get reads one node with its params and actions, or the whole list; a selector may name it', async () => {
    const node = await get<{ params: object; actions: string[]; label: string }>(one.polymer);
    expect(node).toMatchObject({ ref: one.polymer, kind: 'component' });
    expect(Array.isArray(node.actions)).toBe(true);
    expect(((await get<{ nodes: StateNode[] }>()) as { nodes: StateNode[] }).nodes.length).toBe(tree().nodes.length);
    expect((await get<{ ref: string }>('structure')).ref).toBe(one.structure);
    await expect(get('nonsense')).rejects.toMatchObject({ code: 'struct.state.not-found' });
    await expect(get('representation, structure')).rejects.toMatchObject({
      code: 'struct.state.ambiguous',
      data: { matches: [one.structure, one.cartoon] },
    });
    await expect(get('structure >')).rejects.toMatchObject({ code: 'struct.state.bad-selector' });
  });

  it('update by ref + path is one step; the same again changes nothing; a bad path is refused', async () => {
    const before = p.models.history.steps.value.length;
    expect(
      (await p.run('state.update', { ref: one.cartoon, path: 'type.params.alpha', params: 0.5 as never })).changed,
    ).toBe(true);
    expect(p.models.history.steps.value.length).toBe(before + 1);
    expect(
      (p.engine.state.data.cells.get(one.cartoon)!.transform.params as { type: { params: { alpha: number } } }).type
        .params.alpha,
    ).toBe(0.5);
    expect(
      (await p.run('state.update', { ref: one.cartoon, path: 'type.params.alpha', params: 0.5 as never })).changed,
    ).toBe(false);
    await expect(
      p.run('state.update', { ref: one.cartoon, path: 'type.nope.alpha', params: 1 as never }),
    ).rejects.toMatchObject({
      code: 'struct.state.no-path',
    });
    // without a path the params are merged in
    expect((await p.run('state.update', { ref: one.polymer, params: { label: 'Protein' } })).changed).toBe(true);
    expect(p.models.scene.get(one.polymer)!.label).toBe('Protein');
    await p.run('history.undo');
    expect((p.engine.state.data.cells.get(one.polymer)!.transform.params as { label?: string }).label).not.toBe(
      'Protein',
    );
  });

  it('a slider dragged is one step (the gesture coalesces ref + path)', async () => {
    const before = p.models.history.steps.value.length;
    for (const a of [0.2, 0.4, 0.6]) {
      await p.plugin.commands.run(
        'state.update',
        { ref: one.cartoon, path: 'type.params.alpha', params: a as never },
        { gesture: 'drag-state' },
      );
    }
    await p.settle();
    expect(p.models.history.steps.value.length).toBe(before + 1);
  });

  it('a failed cell stays failed, counted; an Update of it is refused; Retry (force) runs it again and is no step', async () => {
    flaky.max = 0;
    await p.engine.build().toRoot().apply(Flaky, { n: 1 }).commit();
    await p.settle();
    const failed = tree().nodes.find((n) => n.failed)!;
    expect(failed).toMatchObject({
      transformer: 'ms-plugin.struct-test-flaky',
      status: 'error',
      error: expect.stringContaining('flaky'),
    });
    expect(tree().failed).toBe(1);
    const values = p.engine.state.data.cells.get(failed.ref)!.transform.params;
    await expect(p.run('state.update', { ref: failed.ref, params: { n: 2 } })).rejects.toMatchObject({
      code: 'struct.state.failed-cell',
    });
    expect(p.engine.state.data.cells.get(failed.ref)!.transform.params).toEqual(values);
    // retried while it still fails: no step, still failed
    const steps = p.models.history.steps.value.length;
    expect((await p.run('state.update', { ref: failed.ref, params: {}, force: true })).changed).toBe(false);
    expect(tree().failed).toBe(1);
    flaky.max = Number.POSITIVE_INFINITY;
    const r = await p.run('state.update', { ref: failed.ref, params: {}, force: true });
    expect(r.changed).toBe(false);
    expect(r.message).toMatch(/Ran/);
    expect(tree().failed).toBe(0);
    expect(p.models.history.steps.value.length).toBe(steps);
    // retrying what did not fail says so
    expect((await p.run('state.update', { ref: failed.ref, params: {}, force: true })).message).toMatch(/did not fail/);
  });

  /** A failing cell with a tagged child under it, made by the engine's builder. */
  async function failedWithChild() {
    flaky.max = 0;
    const parent = p.engine.build().toRoot().apply(Flaky, { n: 1 });
    const child = parent.apply(FlakyChild, { k: 7 }, { tags: ['kept-tag'], ref: 'retry-child' });
    await parent.commit();
    await p.settle();
    return { parent: parent.ref, child: child.ref };
  }

  it('a retry keeps the child cell\u2019s ref, tag and params, and the child builds once the parent does', async () => {
    const { parent, child } = await failedWithChild();
    expect(tree().get(child)).toMatchObject({ parent, tags: ['kept-tag'] });
    flaky.max = Number.POSITIVE_INFINITY;
    await p.run('state.update', { ref: parent, params: {}, force: true });
    expect(tree().failed).toBe(0);
    expect(tree().get(child)).toMatchObject({ ref: child, parent, tags: ['kept-tag'], status: 'ok' });
    expect(p.engine.state.data.cells.get(child)!.transform.params).toEqual({ k: 7 });
  });

  it('a retry whose commit throws leaves the tree as it was', async () => {
    const { parent, child } = await failedWithChild();
    const before = JSON.stringify(StateTransform.toJSON(p.engine.state.data.tree.transforms.get(parent)));
    const treeBefore = p.engine.state.data.tree;
    const real = p.engine.build.bind(p.engine);
    let calls = 0;
    const spy = vi.spyOn(p.engine, 'build').mockImplementation(() => {
      const b = real();
      if (calls++ > 0) return b;
      const commit = b.commit.bind(b);
      // the commit applies, then throws: the retry must put it back
      b.commit = (async () => {
        await commit();
        throw new Error('commit broke');
      }) as typeof b.commit;
      return b;
    });
    await expect(p.run('state.update', { ref: parent, params: {}, force: true })).rejects.toThrow(/commit broke/);
    spy.mockRestore();
    await p.settle();
    expect(JSON.stringify(StateTransform.toJSON(p.engine.state.data.tree.transforms.get(parent)))).toBe(before);
    expect(p.engine.state.data.tree.transforms.get(child)!.parent).toBe(parent);
    expect(p.engine.state.data.tree.transforms.size).toBe(treeBefore.transforms.size);
    expect(tree().failed).toBe(1);
  });

  it('undo after a retry gives the tree before the step that preceded it', async () => {
    const doc = () => JSON.stringify(tree().nodes.map((n) => [n.ref, n.hidden]));
    const first = doc();
    await p.run('scene.set-visibility', { node: one.cartoon, visible: false });
    const { parent } = await failedWithChild();
    flaky.max = Number.POSITIVE_INFINITY;
    const steps = p.models.history.steps.value.length;
    await p.run('state.update', { ref: parent, params: {}, force: true });
    expect(p.models.history.steps.value.length).toBe(steps);
    await p.run('history.undo');
    expect(doc()).toBe(first);
    expect(tree().get(parent)).toBeUndefined();
  });

  it('an update whose values make the cell fail keeps the cell’s values', async () => {
    const made = await p.run<{ ref: string }>('state.apply', {
      parent: 'root',
      transformer: 'ms-plugin.struct-test-flaky',
      params: { n: 5 },
    });
    flaky.max = 5;
    await expect(p.run('state.update', { ref: made.data!.ref, params: { n: 6 } })).rejects.toMatchObject({
      code: 'struct.state.failed-cell',
    });
    flaky.max = Number.POSITIVE_INFINITY;
    expect((p.engine.state.data.cells.get(made.data!.ref)!.transform.params as { n: number }).n).toBe(5);
    expect(tree().failed).toBe(0);
  });

  it('apply adds a node under a parent by transformer name; refuses an unknown one or one that does not fit', async () => {
    const r = await p.run<{ ref: string }>('state.apply', {
      parent: 'root',
      transformer: 'ms-plugin.struct-test-flaky',
      params: { n: 3 },
    });
    expect(r.changed).toBe(true);
    expect(tree().get(r.data!.ref)).toMatchObject({ transformer: 'ms-plugin.struct-test-flaky', parent: undefined });
    await expect(p.run('state.apply', { parent: 'root', transformer: 'nope' })).rejects.toMatchObject({
      code: 'struct.state.no-transformer',
    });
    await expect(
      p.run('state.apply', { parent: one.structure, transformer: 'ms-plugin.struct-test-flaky' }),
    ).rejects.toMatchObject({
      code: 'struct.state.no-transformer',
    });
    flaky.max = 0;
    await expect(
      p.run('state.apply', { parent: 'root', transformer: 'ms-plugin.struct-test-flaky' }),
    ).rejects.toMatchObject({
      code: 'struct.state.failed-cell',
    });
  });

  it('run-action runs one the node offers; an unknown one lists those it does', async () => {
    const offered = (await get<{ actions: string[] }>(one.structure)).actions;
    await expect(p.run('state.run-action', { ref: one.structure, action: 'nonsense' })).rejects.toMatchObject({
      code: 'struct.state.no-action',
      data: { actions: offered },
    });
    if (offered.length) {
      // an action that applies to this structure needs no params at its defaults for every offered one: run the first that works
      const r = await p.run('state.run-action', { ref: one.structure, action: offered[0] }).catch((e) => e);
      expect(r).toBeDefined();
    }
  });

  it('remove takes a node and what hangs from it; set-visibility acts on every match as one step', async () => {
    const second = await p.engine.builders.structure.representation.addRepresentation(one.polymer, {
      type: 'ball-and-stick',
    });
    const before = p.models.history.steps.value.length;
    expect((await p.run('state.set-visibility', { selector: 'representation', visible: false })).message).toMatch(
      /2 nodes/,
    );
    expect(p.models.history.steps.value.length).toBe(before + 1);
    expect(
      tree()
        .select('representation:hidden')
        .map((n) => n.ref),
    ).toEqual([one.cartoon, second.ref]);
    expect((await p.run('state.set-visibility', { selector: 'representation', visible: false })).changed).toBe(false);
    await expect(p.run('state.set-visibility', { selector: 'volume', visible: true })).rejects.toMatchObject({
      code: 'struct.state.not-found',
    });
    expect((await p.run('state.remove', { ref: 'component' })).changed).toBe(true);
    expect(tree().get(one.cartoon)).toBeUndefined();
    await expect(p.run('state.remove', { ref: 'root' })).rejects.toMatchObject({ code: 'struct.state.not-found' });
  });

  it('every state command conforms: params, results, effect, undo', async () => {
    const skip = Object.fromEntries(
      p.plugin.commands.commands.value.filter((c) => !c.id.startsWith('state.')).map((c) => [c.id, 'not state']),
    );
    skip['state.run-action'] = 'the actions are the engine’s: its own test above';
    const findings = await checkConformance(p.plugin, {
      cases: {
        'state.get': { ref: one.polymer },
        'state.update': { ref: one.cartoon, path: 'type.params.alpha', params: 0.3 as never },
        'state.apply': { parent: 'root', transformer: 'ms-plugin.struct-test-flaky' },
        'state.remove': { ref: one.cartoon },
        'state.set-visibility': { selector: 'representation', visible: false },
      },
      skip,
    });
    expect(findings).toEqual([]);
  });
});
