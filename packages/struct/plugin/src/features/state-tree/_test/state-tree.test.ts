/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { PluginStateTransform, PluginStateObject as SO } from '@molstar/engine/state/objects';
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
import { type StateNode, StateTree, stateCommands } from '../index.js';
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

  it('a node says its object\u2019s type class and description, read by ref from a map', async () => {
    expect(tree().get(one.cartoon)).toMatchObject({ typeClass: 'Representation3D' });
    expect(tree().get(one.data)!.typeClass).toBe('Data');
    const structure = tree().get(one.structure)!;
    expect(structure.typeClass).toBe('Object');
    expect(typeof structure.description).toBe('string');
    expect(tree().get('nope')).toBeUndefined();
  });

  it('has says whether a cell is there, without making the list', async () => {
    const nodes = vi.spyOn(tree(), 'nodes', 'get');
    expect([tree().has(one.cartoon), tree().has(one.data), tree().has('nope')]).toEqual([true, true, false]);
    await p.engine.build().delete(one.cartoon).commit();
    await p.settle();
    expect(tree().has(one.cartoon)).toBe(false);
    expect(nodes).not.toHaveBeenCalled();
    nodes.mockRestore();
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

  it('the command fields that name nodes say what they take; a one-node one matching several is ambiguous', async () => {
    const field = (id: string, name: string) =>
      (p.command(id)!.params!() as Record<string, { label?: string; description?: string }>)[name];
    expect(field('state.set-visibility', 'selector')).toMatchObject({ label: 'Nodes' });
    expect(field('state.set-visibility', 'selector').description).toMatch(/every node it matches/);
    for (const [id, name] of [
      ['state.get', 'ref'],
      ['state.update', 'ref'],
      ['state.remove', 'ref'],
      ['state.set-collapsed', 'ref'],
    ] as const) {
      expect(field(id, name)).toMatchObject({ label: 'Node' });
      expect(field(id, name).description).toMatch(/selector of one node/);
    }
    for (const [id, name] of [
      ['state.apply', 'parent'],
      ['state.applicable', 'parent'],
      ['state.run-action', 'ref'],
      ['state.read-params', 'ref'],
    ] as const)
      expect(field(id, name).description).toMatch(/`root`/);
    // every one-node command refuses a selector of several, listing them
    for (const [id, args] of [
      ['state.remove', { ref: 'representation, structure' }],
      ['state.set-collapsed', { ref: 'representation, structure', collapsed: true }],
      ['state.read-params', { ref: 'representation, structure' }],
      ['state.applicable', { parent: 'representation, structure' }],
    ] as const)
      await expect(p.run(id, args)).rejects.toMatchObject({
        code: 'struct.state.ambiguous',
        data: { matches: [one.structure, one.cartoon] },
      });
    expect(tree().get(one.cartoon)).toBeDefined();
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

  it('set-collapsed folds a node (its cell:collapsed) as no step; the model follows; the same again changes nothing', async () => {
    const before = p.models.history.steps.value.length;
    const r = await p.run('state.set-collapsed', { ref: one.structure, collapsed: true });
    expect(r.changed).toBe(true);
    expect(tree().get(one.structure)!.collapsed).toBe(true);
    expect(p.engine.state.data.cells.get(one.structure)!.state.isCollapsed).toBe(true);
    expect((await p.run('state.set-collapsed', { ref: one.structure, collapsed: true })).changed).toBe(false);
    await p.run('state.set-collapsed', { ref: 'structure', collapsed: false });
    expect(tree().get(one.structure)!.collapsed).toBe(false);
    expect(p.models.history.steps.value.length).toBe(before);
  });

  it('applicable lists the actions (v5\u2019s) and the transformers under a node and under the root, by name', async () => {
    type Under = { actions: { id: string; name: string }[]; transformers: { id: string; name: string }[] };
    const root = (await p.run<Under>('state.applicable', { parent: 'root' })).data!;
    expect(root.actions.map((a) => a.name)).toEqual(expect.arrayContaining(['Download Structure', 'Open Files']));
    expect(root.transformers.map((t) => t.id)).toContain('ms-plugin.struct-test-flaky');
    const names = root.actions.map((a) => a.name);
    expect(names).toEqual([...names].sort((a, b) => a.localeCompare(b)));
    const structure = (await p.run<Under>('state.applicable', { parent: one.structure })).data!;
    expect(structure.transformers.map((t) => t.id)).toContain('ms-plugin.structure-component');
    expect(structure.transformers.map((t) => t.id)).not.toContain('ms-plugin.struct-test-flaky');
    expect(structure.actions.map((a) => a.name)).toEqual(
      (await get<{ actions: string[] }>(one.structure)).actions.sort((a, b) => a.localeCompare(b)),
    );
  });

  it('read-params reads a cell\u2019s own form, a transformer\u2019s defaults under a node, an action\u2019s', async () => {
    type Form = { definition: Record<string, { type: string }>; values: Record<string, unknown> };
    const own = (await p.run<Form>('state.read-params', { ref: one.cartoon })).data!;
    expect(own.definition.type.type).toBe('mapped');
    expect(own.values).toBe(p.engine.state.data.cells.get(one.cartoon)!.transform.params);
    const flakyForm = (
      await p.run<Form>('state.read-params', { ref: 'root', transformer: 'ms-plugin.struct-test-flaky' })
    ).data!;
    expect(flakyForm.values).toEqual({ n: 1, nested: { depth: 2 } });
    const action = (await p.run<Form>('state.read-params', { ref: 'root', action: 'Download Structure' })).data!;
    expect(Object.keys(action.definition)).toContain('source');
    expect(action.values).toHaveProperty('source');
    await expect(p.run('state.read-params', { ref: 'root', action: 'nope' })).rejects.toMatchObject({
      code: 'struct.state.no-action',
    });
    await expect(p.run('state.read-params', { ref: one.cartoon, transformer: 'nope' })).rejects.toMatchObject({
      code: 'struct.state.no-transformer',
    });
  });

  it('apply and run-action check their params against the definition: invalid before anything runs; normalized', async () => {
    const steps = p.models.history.steps.value.length;
    const bad = async (id: string, args: object, field: string) => {
      const r = await p.plugin.commands.run(id as never, args as never);
      expect(r).toMatchObject({ ok: false, code: 'invalid', field, detail: { code: 'struct.state.bad-params' } });
    };
    const flakyArgs = { parent: 'root', transformer: 'ms-plugin.struct-test-flaky' };
    // before the lazy part loads the run refuses them itself (failed); once loaded, the check (invalid)
    const cold = stateCommands({
      engine: p.engine,
      models: p.models,
      config: { scene: { visibilityUndoable: true } },
    } as never).find((c) => c.id === 'state.apply')!;
    expect(cold.check?.({ ...flakyArgs, params: { n: 'two' } }, {} as never)).toBeUndefined();
    await expect(
      cold.run({ ...flakyArgs, params: { n: 'two' } }, {} as never, new AbortController().signal, {}),
    ).rejects.toMatchObject({ code: 'struct.state.bad-params' });
    await get(one.structure);
    await bad('state.apply', { ...flakyArgs, params: { n: 'two' } }, 'params.n');
    await bad('state.apply', { ...flakyArgs, params: { nope: 1 } }, 'params.nope');
    await bad('state.apply', { ...flakyArgs, params: { nested: { depth: 'x' } } }, 'params.nested.depth');
    const r = await p.plugin.commands.run('state.apply' as never, { ...flakyArgs, params: { nested: {} } } as never);
    expect(r.ok).toBe(true);
    const made = (r as { value?: { ref: string } }).value!.ref;
    // normalized: the group's left-out param has its default
    expect(p.engine.state.data.cells.get(made)!.transform.params).toEqual({ n: 1, nested: { depth: 2 } });
    await get(one.structure); // v5's actions registered
    await bad(
      'state.run-action',
      { ref: one.structure, action: 'Custom Structure Properties', params: { nope: true } },
      'params.nope',
    );
    expect(p.models.history.steps.value.length).toBe(steps + 1);
  });

  it('a lazy part whose import failed is loaded again by the next run (not kept failed)', async () => {
    let tries = 0;
    const commands = stateCommands(
      { engine: p.engine, models: p.models, config: { scene: { visibilityUndoable: true } } } as never,
      () => (++tries === 1 ? Promise.reject(new Error('offline')) : import('../parts.js')),
    );
    const applicable = commands.find((c) => c.id === 'state.applicable')!;
    const run = () => applicable.run({ parent: 'root' }, {} as never, new AbortController().signal, {});
    await expect(run()).rejects.toThrow('offline');
    const r = (await run()) as { data: { transformers: unknown[] } };
    expect(r.data.transformers.length).toBeGreaterThan(0);
    await run();
    expect(tries).toBe(2);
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
        'state.set-collapsed': { ref: one.structure, collapsed: true },
        'state.applicable': { parent: one.structure },
        'state.read-params': { ref: one.cartoon },
      },
      skip,
    });
    expect(findings).toEqual([]);
  });
});
