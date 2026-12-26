/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import {
  State,
  StateObject,
  StateObjectCell,
  StateTransform,
  StateTransformer,
  StateTree,
  StateTreeCycleError,
} from '../index.js';
import { Task } from '@molstar/core/task';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';

interface TypeInfo {
  name: string;
  typeClass: 'Root' | 'Data';
}
const Create = StateObject.factory<TypeInfo>();

class Root extends Create({ name: 'Root', typeClass: 'Root' }) {}
class Leaf extends Create<{ value: number }>({ name: 'Leaf', typeClass: 'Data' }) {}

const NS = 'state-deps-spec';
let counter = 0;
const uniq = (s: string) => `${s}-${counter++}`;

function newState() {
  return State.create(new Root({}), { runTask: <T>(t: Task<T>) => t.run() });
}

/** Plain leaf created from Root with a number param. */
function constLeaf() {
  return StateTransformer.create<Root, Leaf, { value: number }>(NS, {
    name: uniq('const-leaf'),
    from: [Root],
    to: [Leaf],
    display: { name: 'Const Leaf' },
    params: () => ({ value: PD.Numeric(0) }) as any,
    apply({ params }) {
      return new Leaf({ value: params.value });
    },
    update({ oldParams, newParams }) {
      return oldParams.value === newParams.value
        ? StateTransformer.UpdateResult.Unchanged
        : StateTransformer.UpdateResult.Recreate;
    },
  });
}

/** Leaf whose value is read from a single explicit dependsOn ref. */
function deriveFromDep(depRef: string) {
  return StateTransformer.create<Root, Leaf, {}>(NS, {
    name: uniq('derive-from-dep'),
    from: [Root],
    to: [Leaf],
    display: { name: 'Derive From Dep' },
    params: () => ({}) as any,
    apply({ dependencies }) {
      const dep = dependencies?.[depRef] as Leaf;
      if (!dep) throw new Error('missing dep');
      return new Leaf({ value: dep.data.value + 100 });
    },
    update({ b, dependencies }) {
      const dep = dependencies?.[depRef] as Leaf;
      if (!dep) throw new Error('missing dep');
      (b.data as { value: number }).value = dep.data.value + 100;
      return StateTransformer.UpdateResult.Updated;
    },
  });
}

describe('State dependencies - linking', () => {
  it('explicit dependsOn establishes an edge and passes the dep object to apply', async () => {
    const state = newState();
    const A = constLeaf();
    const B = deriveFromDep('leaf-a');

    const builder = state.build();
    builder.toRoot<Root>().apply(A as any, { value: 7 }, { ref: 'leaf-a' });
    builder.toRoot<Root>().apply(B as any, {}, { ref: 'leaf-b', dependsOn: ['leaf-a'] });
    await state.runTask(state.updateTree(builder));

    const b = state.cells.get('leaf-b')!;
    expect(b.dependencies.dependsOn.map((c) => c.transform.ref)).toEqual(['leaf-a']);
    expect((b.obj as Leaf).data.value).toBe(107);

    const a = state.cells.get('leaf-a')!;
    expect(a.dependencies.dependentBy.map((c) => c.transform.ref)).toEqual(['leaf-b']);
  });

  it('re-evaluates dependents when the source updates', async () => {
    const state = newState();
    const A = constLeaf();
    const B = deriveFromDep('leaf-a');

    const builder1 = state.build();
    builder1.toRoot<Root>().apply(A as any, { value: 1 }, { ref: 'leaf-a' });
    builder1.toRoot<Root>().apply(B as any, {}, { ref: 'leaf-b', dependsOn: ['leaf-a'] });
    await state.runTask(state.updateTree(builder1));
    expect((state.cells.get('leaf-b')!.obj as Leaf).data.value).toBe(101);

    const builder2 = state.build();
    builder2.to('leaf-a').update({ value: 5 });
    await state.runTask(state.updateTree(builder2));
    expect((state.cells.get('leaf-b')!.obj as Leaf).data.value).toBe(105);
  });

  it('throws when an explicit dependsOn references a non-existent transform', async () => {
    const state = newState();
    const B = deriveFromDep('missing-ref');

    const builder = state.build();
    builder.toRoot<Root>().apply(B as any, {}, { ref: 'leaf-b', dependsOn: ['missing-ref'] });
    await expect(state.runTask(state.updateTree(builder))).rejects.toThrow(/non-existent transform/);
  });

  it('honors getDependencies(params) and relinks when params change', async () => {
    const state = newState();
    const A = constLeaf();
    const A2 = constLeaf();

    const PickViaParams = StateTransformer.create<Root, Leaf, { which: string }>(NS, {
      name: uniq('pick-via-params'),
      from: [Root],
      to: [Leaf],
      display: { name: 'Pick' },
      params: () => ({ which: PD.Text('leaf-a') }) as any,
      getDependencies(params) {
        return params.which ? [params.which as StateTransform.Ref] : [];
      },
      apply({ params, dependencies }) {
        const dep = dependencies?.[params.which] as Leaf;
        return new Leaf({ value: dep ? dep.data.value : -1 });
      },
      update({ b, newParams, dependencies }) {
        const dep = dependencies?.[newParams.which] as Leaf;
        (b.data as { value: number }).value = dep ? dep.data.value : -1;
        return StateTransformer.UpdateResult.Updated;
      },
    });

    const builder = state.build();
    builder.toRoot<Root>().apply(A as any, { value: 11 }, { ref: 'leaf-a' });
    builder.toRoot<Root>().apply(A2 as any, { value: 22 }, { ref: 'leaf-a2' });
    builder.toRoot<Root>().apply(PickViaParams as any, { which: 'leaf-a' }, { ref: 'pick' });
    await state.runTask(state.updateTree(builder));

    const pick = state.cells.get('pick')!;
    expect(pick.dependencies.dependsOn.map((c) => c.transform.ref)).toEqual(['leaf-a']);
    expect((pick.obj as Leaf).data.value).toBe(11);

    const update = state.build();
    update.to('pick').update({ which: 'leaf-a2' });
    await state.runTask(state.updateTree(update));

    const pick2 = state.cells.get('pick')!;
    expect(pick2.dependencies.dependsOn.map((c) => c.transform.ref)).toEqual(['leaf-a2']);
    expect((pick2.obj as Leaf).data.value).toBe(22);
    // Old source no longer reverse-linked.
    expect(state.cells.get('leaf-a')!.dependencies.dependentBy.length).toBe(0);
    expect(state.cells.get('leaf-a2')!.dependencies.dependentBy.map((c) => c.transform.ref)).toEqual(['pick']);
  });

  it('auto-collects refs from PD.ValueRef parameter values', async () => {
    const state = newState();
    const A = constLeaf();

    const ViaValueRef = StateTransformer.create<Root, Leaf, { target: { ref: string; getValue: () => Leaf } }>(NS, {
      name: uniq('via-value-ref'),
      from: [Root],
      to: [Leaf],
      display: { name: 'Via ValueRef' },
      params: () =>
        ({
          target: PD.ValueRef<Leaf>(
            () => [],
            (ref, getData) => getData(ref),
          ),
        }) as any,
      apply({ params, dependencies }) {
        const dep = dependencies?.[params.target.ref] as Leaf;
        return new Leaf({ value: dep ? dep.data.value * 2 : -1 });
      },
    });

    const builder = state.build();
    builder.toRoot<Root>().apply(A as any, { value: 9 }, { ref: 'leaf-a' });
    builder.toRoot<Root>().apply(
      ViaValueRef as any,
      {
        target: { ref: 'leaf-a', getValue: () => null as any },
      },
      { ref: 'vr' },
    );
    await state.runTask(state.updateTree(builder));

    const vr = state.cells.get('vr')!;
    expect(vr.dependencies.dependsOn.map((c) => c.transform.ref)).toEqual(['leaf-a']);
    expect((vr.obj as Leaf).data.value).toBe(18);
  });

  it('falls back to a structural scan when the schema is unavailable', async () => {
    const state = newState();
    const A = constLeaf();

    // No `def.params` - params normalization will drop unknown fields at
    // evaluation time, but link-time collection (via the structural
    // fallback) still happens against the original transform.params.
    const Structural = StateTransformer.create<Root, Leaf, any>(NS, {
      name: uniq('structural'),
      from: [Root],
      to: [Leaf],
      display: { name: 'Structural' },
      apply({ dependencies }) {
        const ref = dependencies ? Object.keys(dependencies)[0] : undefined;
        const dep = ref ? (dependencies![ref] as Leaf) : undefined;
        return new Leaf({ value: dep ? dep.data.value + 1000 : -1 });
      },
    });

    const builder = state.build();
    builder.toRoot<Root>().apply(A as any, { value: 3 }, { ref: 'leaf-a' });
    builder.toRoot<Root>().apply(
      Structural as any,
      {
        link: { ref: 'leaf-a', getValue: () => null },
      },
      { ref: 'struct' },
    );
    await state.runTask(state.updateTree(builder));

    const s = state.cells.get('struct')!;
    expect(s.dependencies.dependsOn.map((c) => c.transform.ref)).toEqual(['leaf-a']);
    expect((s.obj as Leaf).data.value).toBe(1003);
  });

  it('filters out self and root refs from getDependencies', async () => {
    const state = newState();

    const SelfRef = StateTransformer.create<Root, Leaf, {}>(NS, {
      name: uniq('self-ref'),
      from: [Root],
      to: [Leaf],
      display: { name: 'Self Ref' },
      params: () => ({}) as any,
      getDependencies() {
        return ['self', StateTransform.RootRef as any];
      },
      apply() {
        return new Leaf({ value: 42 });
      },
    });

    const builder = state.build();
    builder.toRoot<Root>().apply(SelfRef as any, {}, { ref: 'self' });
    await state.runTask(state.updateTree(builder));

    const cell = state.cells.get('self')!;
    expect(cell.dependencies.dependsOn.length).toBe(0);
    expect((cell.obj as Leaf).data.value).toBe(42);
  });
});

describe('State dependencies - set later', () => {
  it('a dependsOn added by the builder cascades a delete of the dependency (perf-audit-2 03/B4)', async () => {
    const state = newState();
    const A = constLeaf();
    const B = constLeaf();
    const b0 = state.build();
    b0.toRoot<Root>().apply(A as any, { value: 1 }, { ref: 'a' });
    b0.toRoot<Root>().apply(B as any, { value: 2 }, { ref: 'b' });
    await state.runTask(state.updateTree(b0));

    const b1 = state.build();
    b1.to('b').dependsOn('a');
    await state.runTask(state.updateTree(b1));
    expect(state.tree.dependencies.get('a')?.toArray()).toEqual(['b']);

    await state.runTask(state.updateTree(state.build().delete('a')));
    expect(state.cells.has('a')).toBe(false);
    expect(state.cells.has('b')).toBe(false);
  });

  it('a replaced dependsOn drops the old edge', () => {
    const tree = StateTree.createEmpty().asTransient();
    const a = StateTransform.create(StateTransform.RootRef, constLeaf(), { value: 1 }, { ref: 'a' });
    const c = StateTransform.create(StateTransform.RootRef, constLeaf(), { value: 1 }, { ref: 'c' });
    const b = StateTransform.create(StateTransform.RootRef, constLeaf(), { value: 1 }, { ref: 'b', dependsOn: ['a'] });
    tree.add(a).add(c).add(b);
    tree.setDependsOn('b', ['c']);
    expect(tree.dependencies.get('a')?.toArray() ?? []).toEqual([]);
    expect(tree.dependencies.get('c')?.toArray()).toEqual(['b']);
    // deleting the old dependency leaves the node
    expect(tree.remove('a').map((t) => t.ref)).toEqual(['a']);
    expect(tree.transforms.has('b')).toBe(true);
  });
});

describe('State dependencies - cycle detection', () => {
  it('throws StateTreeCycleError for a direct A → B → A cycle', async () => {
    const state = newState();

    // Two transformers, each declaring a getDependencies pointing at the other.
    const A = StateTransformer.create<Root, Leaf, {}>(NS, {
      name: uniq('cycle-a'),
      from: [Root],
      to: [Leaf],
      display: { name: 'Cycle A' },
      params: () => ({}) as any,
      getDependencies() {
        return ['cyc-b' as any];
      },
      apply() {
        return new Leaf({ value: 0 });
      },
    });
    const B = StateTransformer.create<Root, Leaf, {}>(NS, {
      name: uniq('cycle-b'),
      from: [Root],
      to: [Leaf],
      display: { name: 'Cycle B' },
      params: () => ({}) as any,
      getDependencies() {
        return ['cyc-a' as any];
      },
      apply() {
        return new Leaf({ value: 0 });
      },
    });

    const builder = state.build();
    builder.toRoot<Root>().apply(A as any, {}, { ref: 'cyc-a' });
    builder.toRoot<Root>().apply(B as any, {}, { ref: 'cyc-b' });

    let caught: unknown;
    try {
      await state.runTask(state.updateTree(builder));
    } catch (e) {
      caught = e;
    }
    expect(caught).toBeInstanceOf(StateTreeCycleError);
    const cycle = (caught as StateTreeCycleError).cycle;
    expect(cycle[0]).toBe(cycle[cycle.length - 1]);
    expect(cycle).toEqual(expect.arrayContaining(['cyc-a', 'cyc-b']));
  });
});

describe('State dependencies - deferred resolution', () => {
  /** Force evaluation order: place dependent subtree first under root so
   *  tree pre-order visits it before its dependency. */
  it('resolves cross-subtree deps even when the dependent is scheduled first', async () => {
    const state = newState();
    const A = constLeaf();
    const B = deriveFromDep('leaf-a');

    const builder = state.build();
    // B added FIRST - so its subtree comes before A's in tree pre-order.
    builder.toRoot<Root>().apply(B as any, {}, { ref: 'leaf-b', dependsOn: ['leaf-a'] });
    builder.toRoot<Root>().apply(A as any, { value: 4 }, { ref: 'leaf-a' });

    await state.runTask(state.updateTree(builder));

    expect((state.cells.get('leaf-a')!.obj as Leaf).data.value).toBe(4);
    expect((state.cells.get('leaf-b')!.obj as Leaf).data.value).toBe(104);
  });

  it('propagates a clear error when a dep has errored and cannot resolve', async () => {
    const state = newState();

    const Boom = StateTransformer.create<Root, Leaf, {}>(NS, {
      name: uniq('boom'),
      from: [Root],
      to: [Leaf],
      display: { name: 'Boom' },
      params: () => ({}) as any,
      apply() {
        throw new Error('intentional');
      },
    });
    const B = deriveFromDep('boom');

    const builder = state.build();
    builder.toRoot<Root>().apply(Boom as any, {}, { ref: 'boom' });
    builder.toRoot<Root>().apply(B as any, {}, { ref: 'leaf-b', dependsOn: ['boom'] });
    // The state surfaces transform errors via console.error; suppress the noise.
    const err = vi.spyOn(console, 'error').mockImplementation(() => {});
    try {
      await state.runTask(state.updateTree(builder));
    } finally {
      err.mockRestore();
    }

    const b: StateObjectCell = state.cells.get('leaf-b')!;
    expect(b.status).toBe('error');
    expect(b.errorText).toMatch(/Unresolved dependency|missing dep|intentional/);
  });
});

describe('State dependencies - at the end of decorators', () => {
  /** Adds to the leaf it decorates. */
  const plus = () =>
    StateTransformer.create<Leaf, Leaf, { value: number }>(NS, {
      name: uniq('plus'),
      from: [Leaf],
      to: [Leaf],
      isDecorator: true,
      display: { name: 'Plus' },
      params: () => ({ value: PD.Numeric(0) }) as any,
      apply: ({ a, params }) => new Leaf({ value: a.data.value + params.value }),
    });
  /** Leaf of the one it depends on, and its tags. */
  const follower = (followsDecorators?: true) =>
    StateTransformer.create<Root, Leaf, {}>(NS, {
      name: uniq('follower'),
      from: [Root],
      to: [Leaf],
      display: { name: 'Follower' },
      params: () => ({}) as any,
      ...(followsDecorators ? { followsDecorators } : {}),
      apply({ dependencies }) {
        const [[ref, dep]] = Object.entries(dependencies!) as [string, Leaf][];
        return new Leaf({ value: dep.data.value, ref, tags: dep.tags } as never);
      },
    });

  async function make(follows = true) {
    const state = newState();
    const b = state.build();
    const node = b.toRoot().apply(constLeaf(), { value: 1 } as never, { tags: ['named'] });
    const by = b.toRoot().apply(follower(follows || undefined), {}, { dependsOn: [node.ref] });
    await state.runTask(state.updateTree(b));
    const read = () => state.cells.get(by.ref)!.obj!.data as { value: number; ref: string; tags: string[] };
    const insert = async (value: number, at = node.ref) => {
      const c = state.build();
      const { ref } = c.to(at).insert(plus() as never, { value } as never);
      await state.runTask(state.updateTree(c));
      return ref;
    };
    return { state, node: node.ref, by: by.ref, read, insert };
  }

  it('one inserted, updated, put between and removed is followed; the ref and the tags are the named ones', async () => {
    const { state, node, by, read, insert } = await make();
    expect(read()).toEqual({ value: 1, ref: node, tags: ['named'] });
    const first = await insert(10);
    expect(read()).toEqual({ value: 11, ref: node, tags: ['named'] });
    expect(state.cells.get(first)!.obj!.tags).toBeUndefined();
    await state.runTask(
      state.updateTree(
        state
          .build()
          .to(first)
          .update({ value: 20 } as never),
      ),
    );
    expect(read().value).toBe(21);
    const last = await insert(100, first);
    expect(read().value).toBe(121);
    await insert(1000, node);
    expect(read().value).toBe(1121);
    await state.runTask(state.updateTree(state.build().delete(last)));
    expect(state.cells.get(by)!.status).toBe('ok');
    expect(read().value).toBe(1021);
    await state.runTask(
      state.updateTree(
        state
          .build()
          .to(node)
          .update({ value: 2 } as never),
      ),
    );
    expect(read().value).toBe(1022);
  });

  it('a tree set back and forth is followed', async () => {
    const { state, read, insert } = await make();
    const before = state.tree;
    await insert(10);
    const after = state.tree;
    await state.runTask(state.updateTree(before));
    expect(read().value).toBe(1);
    await state.runTask(state.updateTree(after));
    expect(read().value).toBe(11);
  });

  /** Follows the node its params name: it stays when that is deleted. */
  const byParams = (followsDecorators?: true) =>
    StateTransformer.create<Root, Leaf, { of: string }>(NS, {
      name: uniq('by-params'),
      from: [Root],
      to: [Leaf],
      display: { name: 'By Params' },
      params: () => ({ of: PD.Text('') }) as any,
      ...(followsDecorators ? { followsDecorators } : {}),
      getDependencies: ({ of }) => [of],
      apply: ({ params, dependencies }) => {
        const dep = dependencies![params.of] as Leaf;
        return new Leaf({ value: dep === StateObject.Null ? -1 : dep.data.value });
      },
    });
  /** `mode`: adds ten, throws, is aborted or gives nothing. */
  type Mode = 'ten' | 'throw' | 'abort' | 'null';
  const moody = () =>
    StateTransformer.create<Leaf, Leaf, { mode: Mode }>(NS, {
      name: uniq('moody'),
      from: [Leaf],
      to: [Leaf],
      isDecorator: true,
      display: { name: 'Moody' },
      params: () => ({ mode: PD.Text('ten') }) as any,
      apply({ a, params: { mode } }) {
        if (mode === 'throw') throw new Error('decorator failed');
        if (mode === 'abort') throw Task.Aborted('stopped');
        return mode === 'null' ? (StateObject.Null as never) : new Leaf({ value: a.data.value + 10 });
      },
    });

  async function makeByParams(follows: boolean) {
    const state = newState();
    const said: string[] = [];
    state.events.log.subscribe((e) => void (e.type === 'error' && said.push(e.message)));
    const Node = constLeaf();
    const Decorator = moody();
    const run = (b: { getTree(): StateTree }) => state.runTask(state.updateTree(b as never));
    const node = async (value: number) => {
      const b = state.build();
      b.toRoot().apply(Node, { value } as never, { ref: 'node' });
      await run(b);
    };
    const decorate = async () => {
      const b = state.build();
      b.to('node').insert(Decorator as never, { mode: 'ten' } as never, { ref: 'decorator' });
      await run(b);
    };
    const mode = async (to: Mode) => {
      const b = state.build();
      b.to('decorator').update({ mode: to } as never);
      await run(b);
    };
    await node(1);
    const b = state.build();
    b.toRoot().apply(byParams(follows || undefined), { of: 'node' } as never, { ref: 'by' });
    await run(b);
    await decorate();
    const by = () => {
      const cell = state.cells.get('by')!;
      return cell.status === 'ok' ? (cell.obj!.data as { value: number }).value : cell.errorText;
    };
    return { state, said, run, node, decorate, mode, by };
  }

  it('the decorated node deleted: its follower alone waits for it, as without the flag, and is back with it', async () => {
    for (const follows of [false, true]) {
      const { state, run, node, decorate, by } = await makeByParams(follows);
      expect(by()).toBe(follows ? 11 : 1);
      const b = state.build();
      b.toRoot().apply(constLeaf(), { value: 7 } as never, { ref: 'beside' });
      b.delete('node');
      await run(b);
      expect(by()).toMatch(/Unresolved dependency/);
      expect(state.cells.get('by')!.obj).toBeUndefined();
      expect(state.cells.get('beside')!.status).toBe('ok');
      await node(5);
      expect(by()).toBe(5);
      await decorate();
      expect(by()).toBe(follows ? 15 : 5);
    }
  });

  it('a decorator that failed or was aborted: its follower has the node, with no message of its own', async () => {
    for (const mode of ['throw', 'abort'] as const) {
      const it = await makeByParams(true);
      await it.mode(mode);
      expect(it.by()).toBe(1);
      expect(it.said).toEqual(mode === 'throw' ? ['Error: decorator failed'] : []);
      await it.mode('ten');
      expect(it.by()).toBe(11);
    }
  });

  it('a decorator that is Null is Null itself; so is a node that is, whatever is under it', async () => {
    const it = await makeByParams(true);
    await it.mode('null');
    expect(it.by()).toBe(-1);
    await it.mode('ten');
    expect(it.by()).toBe(11);

    const state = newState();
    const b = state.build();
    const node = b.toRoot().apply(maybeNull(), { isNull: true } as never, { ref: 'node' });
    node.insert(moody() as never, { mode: 'ten' } as never);
    b.toRoot().apply(byParams(true), { of: 'node' } as never, { ref: 'by' });
    await state.runTask(state.updateTree(b));
    const value = () => (state.cells.get('by')!.obj?.data as { value: number } | undefined)?.value;
    expect(value()).toBe(-1);
    await state.runTask(
      state.updateTree(
        state
          .build()
          .to('node')
          .update({ isNull: false } as never),
      ),
    );
    expect(value()).toBe(11);
  });

  /** One, or nothing. */
  const maybeNull = () =>
    StateTransformer.create<Root, Leaf, { isNull: boolean }>(NS, {
      name: uniq('maybe-null'),
      from: [Root],
      to: [Leaf],
      display: { name: 'Maybe Null' },
      params: () => ({ isNull: PD.Boolean(false) }) as any,
      apply: ({ params }) => (params.isNull ? (StateObject.Null as never) : new Leaf({ value: 1 })),
    });

  it('a decorator that depends on a follower of the node it decorates is a cycle', async () => {
    const { state, by, node } = await make();
    const b = state.build();
    b.to(node).insert(plus() as never, { value: 1 } as never, { dependsOn: [by] });
    await expect(state.runTask(state.updateTree(b))).rejects.toThrow(StateTreeCycleError);
  });

  it('one that does not follow is of the node itself', async () => {
    const { read, insert } = await make(false);
    await insert(10);
    expect(read().value).toBe(1);
  });
});
