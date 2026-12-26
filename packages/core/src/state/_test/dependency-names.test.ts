/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { State, StateObject, StateTransform, StateTransformer } from '../index.js';
import type { Task } from '@molstar/core/task';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';

// A dependency by a name (`State.registerRefResolver`): on the node its data is of (_spec/dependencies.md §2).

interface TypeInfo {
  name: string;
  typeClass: 'Root' | 'Data';
}
const Create = StateObject.factory<TypeInfo>();
class Root extends Create({ name: 'Root', typeClass: 'Root' }) {}
class Leaf extends Create<number>({ name: 'Leaf', typeClass: 'Data' }) {}
const NS = 'state-names-spec';

const Value = StateTransformer.create<Root, Leaf, { value: number }>(NS, {
  name: 'value',
  from: [Root],
  to: [Leaf],
  display: { name: 'Value' },
  params: () => ({ value: PD.Numeric(0) }) as any,
  apply: ({ params }) => (params.value < 0 ? (StateObject.Null as never) : new Leaf(params.value)),
  update: () => StateTransformer.UpdateResult.Recreate,
});

/** A node made from another. */
const OnLeaf = StateTransformer.create<Leaf, Leaf, { value: number }>(NS, {
  name: 'on-leaf',
  from: [Leaf],
  to: [Leaf],
  display: { name: 'On Leaf' },
  params: () => ({ value: PD.Numeric(0) }) as any,
  apply: ({ params }) => new Leaf(params.value),
  update: () => StateTransformer.UpdateResult.Recreate,
});

type Source = { ref: string; getValue?: () => number };
/** Reads what it names, or 0 where there is nothing, as a color theme draws its default. */
const readerOf = (name: string, params: (a: unknown) => PD.Params) =>
  StateTransformer.create<Root, Leaf, { of: Source; more: number }>(NS, {
    name,
    from: [Root],
    to: [Leaf],
    display: { name: 'Reader' },
    params: params as any,
    apply: ({ params }) => new Leaf(read(params)),
    update: ({ b, newParams }) => {
      b.data = read(newParams);
      return StateTransformer.UpdateResult.Updated;
    },
  });
function read({ of, more }: { of: Source; more: number }) {
  try {
    return of.getValue!() + more;
  } catch {
    return more;
  }
}
const schema = () => ({
  of: PD.ValueRef<number>(
    () => [],
    (ref, getData) => getData(ref),
  ),
  more: PD.Numeric(0),
});
const Readers = {
  'its params known by themselves': readerOf('reader', schema),
  // (as a representation's: `params` needs the plugin, so only the value itself tells)
  'its params known only when it is evaluated': readerOf('reader-late', (a) => {
    if (!a) throw new Error('no object');
    return schema();
  }),
};
const Given = StateTransformer.create<Root, Leaf, { of: string }>(NS, {
  name: 'given',
  from: [Root],
  to: [Leaf],
  display: { name: 'Given' },
  params: () => ({ of: PD.Text('') }) as any,
  getDependencies: ({ of }) => [of],
  apply: ({ params, dependencies }) => new Leaf((dependencies![params.of] as Leaf).data),
  update: () => StateTransformer.UpdateResult.Recreate,
});

function newState() {
  const state = State.create(new Root({}), { runTask: <T>(t: Task<T>) => t.run() });
  /** How often the tree was walked for its names. */
  const walks = { count: 0 };
  state.registerRefResolver(
    'tag',
    () => undefined,
    (tree) => {
      walks.count++;
      const named = [...tree.transforms.values()].flatMap((t) => (t.tags ?? []).map((tag) => [tag, t.ref] as const));
      return named.filter(([tag]) => tag.startsWith('name:')).map(([tag, ref]) => [tag.slice(5), ref] as const);
    },
  );
  const warned: string[] = [];
  state.events.log.subscribe((e) => void (e.type === 'warning' && warned.push(e.message)));
  const commit = (edit: (b: ReturnType<State['build']>) => void, options?: Partial<State.UpdateOptions>) => {
    const b = state.build();
    edit(b);
    return state.runTask(state.updateTree(b, options));
  };
  const make = (ref: string, value: number, name?: string) =>
    commit((b) => b.toRoot<Root>().apply(Value, { value }, { ref, tags: name ? [`name:${name}`] : [] }));
  const on = (ref = 'r') => state.cells.get(ref)!.dependencies.dependsOn.map((c) => c.transform.ref);
  const value = (ref = 'r') => (state.cells.get(ref)!.status === 'ok' ? state.cells.get(ref)!.obj?.data : 'error');
  return { state, commit, make, on, value, walks, warned };
}

describe.each(Object.entries(Readers))('a dependency by a name, %s', (_, Reader) => {
  const of = (ref: string, more = 0) => ({ of: { ref }, more }) as never;

  it('is there from the first evaluation, before what it names in the tree or not, and follows it', async () => {
    const { commit, make, on, value } = newState();
    await commit((b) => {
      b.toRoot<Root>().apply(Reader, of('n'), { ref: 'r' });
      b.toRoot<Root>().apply(Value, { value: 3 }, { ref: 'v', tags: ['name:n'] });
    });
    expect([on(), value()]).toEqual([['v'], 3]);
    await commit((b) => void b.to('v').update({ value: 4 }));
    expect(value()).toBe(4);
    await make('other', 1);
    expect(value()).toBe(4);
  });

  it('stays when its own params change, and those it was evaluated with come back (an animation frame)', async () => {
    const { state, commit, make, on, value } = newState();
    await make('v', 3, 'n');
    await commit((b) => b.toRoot<Root>().apply(Reader, of('n'), { ref: 'r' }));
    for (const more of [1, 2]) {
      const { of: evaluated } = state.tree.transforms.get('r').params as { of: Source };
      await commit((b) => void b.to('r').update({ of: evaluated, more } as never));
      expect([on(), value()]).toEqual([['v'], 3 + more]);
    }
  });

  it('a name nothing has: evaluated without it, and with it once there is one', async () => {
    const { commit, make, on, value } = newState();
    await commit((b) => b.toRoot<Root>().apply(Reader, of('n', 1), { ref: 'r' }));
    expect([on(), value()]).toEqual([[], 1]);
    await commit((b) => void b.to('r').update(of('n', 2)));
    expect([on(), value()]).toEqual([[], 2]);
    await make('v', 3, 'n');
    expect([on(), value()]).toEqual([['v'], 5]);
  });

  it('a name that is another node\u2019s: the dependency goes there, and back with Undo', async () => {
    const { state, commit, make, on, value } = newState();
    await make('v', 3, 'n');
    await commit((b) => b.toRoot<Root>().apply(Reader, of('n'), { ref: 'r' }));
    await commit(
      (b) => {
        b.delete('v');
        b.toRoot<Root>().apply(Value, { value: 7 }, { ref: 'w', tags: ['name:n'] });
      },
      { canUndo: true },
    );
    expect([on(), value()]).toEqual([['w'], 7]);
    await state.runTask(state.undo());
    expect([on(), value()]).toEqual([['v'], 3]);
    await commit((b) => void b.delete('v'));
    expect([on(), value()]).toEqual([[], 0]);
  });

  it('a state saved and opened', async () => {
    const { state, commit, make } = newState();
    await commit((b) => b.toRoot<Root>().apply(Reader, of('n'), { ref: 'r' }));
    await make('v', 3, 'n');
    const saved = JSON.parse(JSON.stringify(state.getSnapshot())) as State.Snapshot;
    const opened = newState();
    await opened.state.runTask(opened.state.setSnapshot(saved));
    expect([opened.on(), opened.value()]).toEqual([['v'], 3]);
  });

  it('what it names has no value: it is evaluated, after it', async () => {
    const mute = vi.spyOn(console, 'error').mockImplementation(() => {});
    const { commit, on, value } = newState();
    await commit((b) => {
      b.toRoot<Root>().apply(Reader, of('n', 1), { ref: 'r' });
      b.toRoot<Root>().apply(Given, { of: 'gone' }, { ref: 'v', tags: ['name:n'] });
      b.toRoot<Root>().apply(Value, { value: 1 }, { ref: 'gone' });
    });
    await commit((b) => void b.delete('gone'));
    expect([on(), value('v'), value()]).toEqual([['v'], 'error', 1]);
    mute.mockRestore();
  });
});

describe('a dependency the transformer gives', () => {
  it('may be a name; its object comes by that name', async () => {
    const { commit, make, on, value } = newState();
    await make('v', 3, 'n');
    await commit((b) => b.toRoot<Root>().apply(Given, { of: 'n' }, { ref: 'g' }));
    expect([on('g'), value('g')]).toEqual([['v'], 3]);
  });

  it('that is no node and no name fails the update, as it did', async () => {
    const { commit, value } = newState();
    await expect(
      commit((b) => b.toRoot<Root>().apply(Given, { of: 'n' }, { ref: 'g', dependsOn: ['later'] })),
    ).rejects.toThrow(/non-existent transform/);
    // nor the next one, for what the failed one left
    await commit((b) => b.toRoot<Root>().apply(Value, { value: 1 }, { ref: 'later' }));
    expect(value('later')).toBe(1);
  });
});

it('a value deep in the params (a theme in a layer of a theme) is found', () => {
  const theme = { name: 'volume', params: { of: { ref: 'v' }, more: { ref: 'x', other: 1 } } };
  const layers = [{ theme, selection: 'all' }];
  const t = StateTransform.create('p', Readers['its params known only when it is evaluated'], {
    colorTheme: { name: 'layers', params: { layers } },
  } as never);
  expect(StateTransform.getEffectiveDependsOn(t)).toEqual(['v']);
});

describe('a name that is no dependency', () => {
  const Reader = Readers['its params known only when it is evaluated'];
  const of = (ref: string, more = 0) => ({ of: { ref }, more }) as never;
  const settled = (state: State) => [...state.cells.values()].every((c) => c.status === 'ok');

  it('one nothing has is said once, whatever names it and however often it is evaluated; again when it is lost', async () => {
    const { state, commit, make, warned } = newState();
    await commit((b) => {
      b.toRoot<Root>().apply(Reader, of('n'), { ref: 'r' });
      b.toRoot<Root>().apply(Reader, of('n'), { ref: 'r2' });
    });
    for (const more of [1, 2]) await commit((b) => void b.to('r').update(of('n', more)));
    expect(warned).toEqual(["There is no 'n', which Leaf names: made without it"]);
    expect(
      state
        .unresolvedNames()
        .map((n) => [n.ref, n.name, n.why])
        .sort(),
    ).toEqual([
      ['r', 'n', 'none'],
      ['r2', 'n', 'none'],
    ]);
    await make('v', 3, 'n');
    expect(state.unresolvedNames()).toEqual([]);
    await commit((b) => void b.delete('v'));
    await make('other', 1);
    expect(warned).toHaveLength(2);
  });

  it('itself, or a node made from it: evaluated without it, the rest goes on', async () => {
    const { state, commit, value, warned } = newState();
    await commit((b) => {
      b.toRoot<Root>().apply(Reader, of('me', 1), { ref: 'r', tags: ['name:me'] });
      b.toRoot<Root>().apply(Reader, of('child', 2), { ref: 'p' });
      b.to('p').apply(OnLeaf as never, { value: 4 } as never, { ref: 'c', tags: ['name:child'] });
      b.toRoot<Root>().apply(Value, { value: 9 }, { ref: 'v' });
    });
    await commit((b) => void b.to('r').update(of('me', 5)));
    expect([value('r'), value('p'), value('c'), value('v')]).toEqual([5, 2, 4, 9]);
    expect(settled(state)).toBe(true);
    expect(warned).toEqual([
      "Leaf names 'me', which is itself: made without it",
      "Leaf names 'child', which is made from it: made without it",
    ]);
  });

  it('a cycle: one node is evaluated without it, until it is none', async () => {
    const { state, commit, make, value, warned } = newState();
    await commit((b) => {
      b.toRoot<Root>().apply(Reader, of('b', 1), { ref: 'ra', tags: ['name:a'] });
      b.toRoot<Root>().apply(Reader, of('a', 2), { ref: 'rb', tags: ['name:b'] });
      b.toRoot<Root>().apply(Value, { value: 9 }, { ref: 'v' });
    });
    expect([value('ra'), value('rb'), value('v'), settled(state)]).toEqual([1, 3, 9, true]);
    await make('w', 10, 'w');
    expect(warned).toEqual(["Leaf names 'b', which depends on it: made without it"]);
    // (the other is edited: what was refused is a dependency again, in the same update)
    await commit((b) => void b.to('rb').update(of('w', 2)));
    expect([value('ra'), value('rb')]).toEqual([13, 12]);
  });

  it('two that each name a node made from the other: one is evaluated without it, none is left pending', async () => {
    const { state, commit, warned } = newState();
    await commit((b) => {
      b.toRoot<Root>().apply(Reader, of('under-b', 1), { ref: 'ra' });
      b.toRoot<Root>().apply(Reader, of('under-a', 2), { ref: 'rb' });
      b.to('ra').apply(OnLeaf as never, { value: 4 } as never, { ref: 'ca', tags: ['name:under-a'] });
      b.to('rb').apply(OnLeaf as never, { value: 5 } as never, { ref: 'cb', tags: ['name:under-b'] });
    });
    expect(settled(state)).toBe(true);
    expect(warned).toEqual(['Reader and what it names wait for each other: made without it']);
  });

  it('the data is of the node it is linked to: a ref before a name', async () => {
    const { commit, on, value } = newState();
    await commit((b) => {
      b.toRoot<Root>().apply(Value, { value: 8 }, { ref: 'v', tags: ['name:x'] });
      b.toRoot<Root>().apply(Value, { value: -1 }, { ref: 'x' });
      b.toRoot<Root>().apply(Reader, of('x', 1), { ref: 'r' });
    });
    // (a node with no data)
    expect([on(), value()]).toEqual([['x'], 1]);
  });

  it('the tree is walked for names once a pass, and not where no node names anything', async () => {
    const { commit, make, walks } = newState();
    for (let i = 0; i < 20; i++) await make(`v${i}`, i, `n${i}`);
    expect(walks.count).toBe(0);
    await commit((b) => {
      for (let i = 0; i < 20; i++) b.toRoot<Root>().apply(Reader, of(i % 2 ? `n${i}` : 'none'), { ref: `r${i}` });
    });
    expect(walks.count).toBe(1);
    await make('w', 1);
    await commit((b) => void b.to('v3').update({ value: 7 }));
    expect(walks.count).toBe(3);
  });
});
