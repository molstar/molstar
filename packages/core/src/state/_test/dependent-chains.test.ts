/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { State, StateObject, StateTransformer } from '../index.js';
import type { Task } from '@molstar/core/task';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';

// Dependents of dependents (_spec/dependencies.md §4): what is made from a cell that was itself evaluated only because
// of a dependency is evaluated after it, once, and not at all where that one came out unchanged.

interface TypeInfo {
  name: string;
  typeClass: 'Root' | 'Data';
}
const Create = StateObject.factory<TypeInfo>();
class Root extends Create({ name: 'Root', typeClass: 'Root' }) {}
class Leaf extends Create<{ value: number }>({ name: 'Leaf', typeClass: 'Data' }) {}

type Mode = 'recreate' | 'in-place' | 'max' | 'throw' | 'null';
interface Params {
  add: number;
  of: string;
  mode: Mode;
}
const NS = 'state-chains-spec';
/** The nodes evaluated, in order. */
const runs: string[] = [];

/** Its number and those of its parent and of the nodes it names (`of`, a list); `max`: at most 100, unchanged where it is. */
const sumOf = (name: string, more?: { isDecorator?: boolean; followsDecorators?: boolean }) =>
  StateTransformer.create<Root | Leaf, Leaf, Params>(NS, {
    name,
    ...more,
    from: [Root, Leaf],
    to: [Leaf],
    display: { name: 'Sum' },
    params: () => ({ add: PD.Numeric(0), of: PD.Text(''), mode: PD.Text('recreate') }) as any,
    getDependencies: ({ of }) => (of ? of.split(',') : []),
    apply: ({ a, params, dependencies, spine }) => {
      runs.push((spine as unknown as { current: { transform: { ref: string } } }).current.transform.ref);
      return leafOf(a, params, dependencies);
    },
    update: ({ a, b, newParams, dependencies, spine }) => {
      runs.push((spine as unknown as { current: { transform: { ref: string } } }).current.transform.ref);
      const next = leafOf(a, newParams, dependencies);
      if (next === StateObject.Null) return StateTransformer.UpdateResult.Null;
      if (newParams.mode === 'max' && next.data.value === b.data.value) return StateTransformer.UpdateResult.Unchanged;
      if (newParams.mode !== 'in-place') {
        // (`apply` follows: one evaluation)
        runs.pop();
        return StateTransformer.UpdateResult.Recreate;
      }
      b.data.value = next.data.value;
      return StateTransformer.UpdateResult.Updated;
    },
  });
const Sum = sumOf('sum');
const Follows = sumOf('sum-follows', { followsDecorators: true });
const Decorator = sumOf('sum-decorator', { isDecorator: true });

function leafOf(a: Root | Leaf, { add, mode }: Params, dependencies: Record<string, StateObject> | undefined): Leaf {
  if (mode === 'throw') throw new Error('it fails');
  if (mode === 'null') return StateObject.Null as never;
  let value = add + ((a as Leaf).data?.value ?? 0);
  for (const d of Object.values(dependencies ?? {})) value += (d as Leaf).data?.value ?? 0;
  return new Leaf({ value: mode === 'max' ? Math.min(100, value) : value });
}

type NodeOf = readonly [ref: string, params: Partial<Params>, parent?: string];

async function made(...nodes: NodeOf[]) {
  const state = State.create(new Root({}), { runTask: <T>(t: Task<T>) => t.run() });
  const add = async (...more: NodeOf[]) => {
    const b = state.build();
    for (const [ref, params, parent] of more)
      (parent ? b.to(parent) : b.toRoot<Root>()).apply(Sum as never, params as never, { ref });
    await state.runTask(state.updateTree(b));
  };
  // (each when what it names is there)
  for (const node of nodes) await add(node);
  /** The params of these nodes changed in one update; what was evaluated for it. */
  const set = async (changes: Record<string, Partial<Params>>) => {
    runs.length = 0;
    const b = state.build();
    for (const [ref, params] of Object.entries(changes))
      b.to(ref).update({ ...(state.tree.transforms.get(ref).params as Params), ...params } as never);
    await state.runTask(state.updateTree(b));
    return [...runs];
  };
  const value = (ref: string) => {
    const cell = state.cells.get(ref)!;
    return cell.status === 'ok' ? (cell.obj?.data as { value: number } | undefined)?.value : cell.errorText;
  };
  return { state, add, set, value };
}

describe('a dependent of a dependent', () => {
  it('is evaluated after it, whatever the length of the chain', async () => {
    const { set, value } = await made(
      ['s', { add: 1 }],
      ['p', { of: 's' }],
      ['q', { of: 'p' }],
      ['r', { of: 'q' }],
      ['other', { add: 5 }],
    );
    expect(await set({ s: { add: 2 } })).toEqual(['s', 'p', 'q', 'r']);
    expect(value('r')).toBe(2);
  });

  it('is evaluated once, after all it depends on, in whatever order they were made', async () => {
    // `r` names the first of them, a later one and the last of a chain
    const { set, value, state } = await made(
      ['s', { add: 1 }],
      ['r', { of: 's' }],
      ['p', { of: 's' }],
      ['q', { of: 'p' }],
    );
    await set({ r: { of: 's,p,q' } });
    expect(await set({ s: { add: 2 } })).toEqual(['s', 'p', 'q', 'r']);
    expect(value('r')).toBe(6);
    expect([...state.cells.values()].every((c) => c.status === 'ok')).toBe(true);
  });

  it('is not evaluated where the one before came out unchanged; one changed in place is a change', async () => {
    const { set, value } = await made(
      ['s', { add: 200 }],
      ['p', { of: 's', mode: 'max' }],
      ['q', { of: 'p', mode: 'in-place' }],
      ['r', { of: 'q' }],
    );
    expect(await set({ s: { add: 300 } })).toEqual(['s', 'p']);
    expect(await set({ s: { add: 7 } })).toEqual(['s', 'p', 'q', 'r']);
    expect(value('r')).toBe(7);
  });

  it('nothing is said of one that is not evaluated', async () => {
    const { set, state } = await made(['s', { add: 200 }], ['p', { of: 's', mode: 'max' }], ['q', { of: 'p' }]);
    const said: string[] = [];
    state.events.cell.stateUpdated.subscribe((e) => void said.push(e.ref));
    await set({ s: { add: 300 } });
    expect(said).not.toContain('q');
    expect(state.cells.get('q')!.status).toBe('ok');
  });

  it('of a node below a dependent, and one that is below what changed', async () => {
    const { set, value } = await made(
      ['s', { add: 1 }],
      ['p', { of: 's' }],
      ['under-p', {}, 'p'],
      ['q', { of: 'under-p' }],
      ['under-s', { add: 10, of: 'q' }, 's'],
    );
    expect(await set({ s: { add: 2 } })).toEqual(['s', 'p', 'under-p', 'q', 'under-s']);
    expect(value('under-s')).toBe(14);
  });

  it('one inside another that is evaluated is evaluated with it, once', async () => {
    const { set, value } = await made(
      ['s', { add: 1 }],
      ['p', { of: 's' }],
      ['q', { of: 'p' }],
      ['under-q', { of: 'p' }, 'q'],
    );
    expect(await set({ s: { add: 2 } })).toEqual(['s', 'p', 'q', 'under-q']);
    expect(value('under-q')).toBe(4);
  });

  it('one inside another that is not evaluated is evaluated by itself', async () => {
    const { set, value } = await made(
      ['s', { add: 200 }],
      ['p', { of: 's', mode: 'max' }],
      ['p2', { of: 's' }],
      ['q', { of: 'p' }],
      ['under-q', { of: 'p2' }, 'q'],
    );
    expect(await set({ s: { add: 300 } })).toEqual(['s', 'p', 'p2', 'under-q']);
    expect(value('under-q')).toBe(400);
  });

  it('one changed in the same update as what its parent comes from is evaluated with the parent, once', async () => {
    const { set, value } = await made(
      ['s', { add: 1 }],
      ['p', { of: 's' }],
      ['q', { of: 'p' }],
      ['under-q', { add: 1 }, 'q'],
    );
    expect(await set({ 'under-q': { add: 5 }, s: { add: 2 } })).toEqual(['s', 'p', 'q', 'under-q']);
    expect(value('under-q')).toBe(7);
  });

  it('one made below a node that waits is evaluated with it, once', async () => {
    const { state, value } = await made(
      ['s', { add: 1 }],
      ['p', { of: 's' }],
      ['q', { of: 'p' }],
      ['r', { of: 's,q' }],
    );
    runs.length = 0;
    const b = state.build();
    b.to('s').update({ add: 2, of: '', mode: 'recreate' } as never);
    b.to('r').apply(Sum as never, { of: 'q' } as never, { ref: 'under-r' });
    await state.runTask(state.updateTree(b));
    expect(runs).toEqual(['s', 'p', 'q', 'r', 'under-r']);
    expect(value('under-r')).toBe(6);
  });

  it('two whose subtrees need each other: each is evaluated, none stalls the update', async () => {
    const { set, state } = await made(
      ['s', { add: 1 }],
      ['p', { of: 's' }],
      ['a', { of: 'p' }],
      ['b', { of: 'p' }],
      ['under-a', {}, 'a'],
      ['under-b', {}, 'b'],
    );
    await set({ a: { of: 'p,under-b' } });
    await set({ b: { of: 'p,under-a' } });
    const ran = await set({ s: { add: 2 } });
    expect([...new Set(ran)].sort()).toEqual(['a', 'b', 'p', 's', 'under-a', 'under-b']);
    expect([...state.cells.values()].every((c) => c.status === 'ok')).toBe(true);
  });

  it('a failure and what is no value go down the chain, and back', async () => {
    const mute = vi.spyOn(console, 'error').mockImplementation(() => {});
    const { set, value } = await made(['s', { add: 1 }], ['p', { of: 's' }], ['q', { of: 'p' }], ['r', { of: 'q' }]);
    await set({ s: { mode: 'throw' } });
    expect([value('p'), value('q'), value('r')]).toEqual(Array(3).fill('Error: Unresolved dependency.'));
    await set({ s: { mode: 'recreate', add: 3 } });
    expect([value('p'), value('q'), value('r')]).toEqual([3, 3, 3]);
    mute.mockRestore();
  });

  it('one below a node without a value is left alone', async () => {
    const { set, state } = await made(['s', { add: 1 }], ['p', { of: 's' }], ['none', {}], ['q', { of: 'p' }, 'none']);
    await set({ none: { mode: 'null' } });
    expect(await set({ s: { add: 2 } })).toEqual(['s', 'p']);
    expect(state.cells.get('q')!.status).toBe('ok');
    expect(state.cells.get('q')!.obj).toBeUndefined();
  });

  describe('what the chain asks for and cannot have is no failure of the update', () => {
    const mute = () => vi.spyOn(console, 'error').mockImplementation(() => {});

    /** Nodes made in one update with another: below a failed node they get no cell, nobody looks at what they name. */
    const PAD = ['pad', {}] as const;

    it('a node nobody looked at yet, which names one that is gone', async () => {
      const spy = mute();
      const { state, add, set, value } = await made(
        ['s', { add: 1 }],
        ['p', { of: 's' }],
        ['q', { of: 'p', mode: 'throw' }],
        ['gone', {}],
      );
      await add(['below-q', { of: 'gone' }, 'q'], PAD);
      await state.runTask(state.updateTree(state.build().delete('gone')));
      await set({ s: { add: 2 } });
      expect(value('p')).toBe(2);
      spy.mockRestore();
    });

    it('a cycle through a decorator nobody looked at yet', async () => {
      const spy = mute();
      const { state, add, set, value } = await made(['s', { mode: 'throw' }], ['a', { of: 's' }]);
      const b = state.build();
      b.toRoot<Root>().apply(Follows as never, { of: 'a' } as never, { ref: 'b' });
      await state.runTask(state.updateTree(b));
      await add(['c', { of: 'b' }]);
      const d = state.build();
      d.to('a').insert(Decorator as never, { of: 'c' } as never, { ref: 'd' });
      d.toRoot<Root>().apply(Sum as never, {} as never, { ref: 'pad' });
      await state.runTask(state.updateTree(d));
      await set({ s: { mode: 'recreate', add: 2 } });
      expect(value('a')).toBe(2);
      spy.mockRestore();
    });

    it('a node that needs one of its own subtree', async () => {
      const spy = mute();
      const { state, set, value } = await made(
        ['s', { add: 1 }],
        ['p', { of: 's' }],
        ['q', { of: 'p' }],
        ['u', { of: 's' }, 'q'],
      );
      // (put between the two)
      const b = state.build();
      b.to('q').insert(Decorator as never, { of: 's,u', mode: 'null' } as never, { ref: 'k' });
      await state.runTask(state.updateTree(b));
      await set({ s: { add: 2 } });
      expect(value('q')).toBe(2);
      spy.mockRestore();
    });
  });
});
