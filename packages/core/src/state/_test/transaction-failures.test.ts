/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a transaction is reverted for (state/_spec/reconcile.md §1): a cell that failed in it, never one in error before.

import { beforeEach, describe, expect, it, vi } from 'vitest';
import { Task } from '@molstar/core/task';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { State, StateObject, StateTransformer } from '../index.js';

const Create = StateObject.factory<{ name: string; typeClass: 'Root' | 'Data' }>();
class Root extends Create({ name: 'Root', typeClass: 'Root' }) {}
class Value extends Create<{ value: number }>({ name: 'Value', typeClass: 'Data' }) {}

/** A value; a negative one throws. */
const Leaf = StateTransformer.create<Root, Value, { value: number }>('transaction-failures', {
  name: 'leaf',
  from: [Root],
  to: [Value],
  display: { name: 'Leaf' },
  params: () => ({ value: PD.Numeric(0) }),
  apply: ({ params }) => {
    if (params.value < 0) throw new Error(`no ${params.value}`);
    return new Value({ value: params.value }, { label: `Value ${params.value}` });
  },
});

/** The same under a value. */
const Under = StateTransformer.create<Value, Value, { value: number }>('transaction-failures', {
  name: 'under',
  from: [Value],
  to: [Value],
  display: { name: 'Under' },
  params: () => ({ value: PD.Numeric(0) }),
  apply: ({ params }) => {
    throw new Error(`no ${params.value}`);
  },
});

/** A value made in a task, which `stop` stops at a value above 1. */
const Slow = StateTransformer.create<Root, Value, { value: number }>('transaction-failures', {
  name: 'slow',
  from: [Root],
  to: [Value],
  display: { name: 'Slow' },
  params: () => ({ value: PD.Numeric(0) }),
  apply: ({ params }) =>
    Task.create('Slow', async (ctx) => {
      await ctx.update('Making');
      if (params.value > 1) stop?.();
      await ctx.update('Made');
      return new Value({ value: params.value }, { label: `Slow ${params.value}` });
    }),
});
let stop: (() => void) | undefined;

/** Fails once it is let go. */
const Held = StateTransformer.create<Root, Value, { held: Promise<void> | undefined }>('transaction-failures', {
  name: 'held',
  from: [Root],
  to: [Value],
  display: { name: 'Held' },
  params: () => ({ held: PD.Value<Promise<void> | undefined>(undefined) }),
  apply: ({ params }) =>
    Task.create('Held', async () => {
      await params.held;
      throw new Error('held');
    }),
});

let state: State;
const set = (ref: string, value: number, options?: Partial<State.UpdateOptions>) => {
  const b = state.build();
  if (state.cells.has(ref)) b.to(ref).update(Leaf, () => ({ value }));
  else b.toRoot<Root>().apply(Leaf, { value }, { ref });
  return state.runTask(state.updateTree(b, options));
};
const inOne = async (edits: () => Promise<unknown>) => {
  const told: State.FailedCell[][] = [];
  await state.runTask(
    state.transaction(async () => void (await edits()), {
      rethrowErrors: true,
      onReverted: (failed) => told.push([...failed]),
    }),
  );
  return told;
};
const valueOf = (ref: string) => (state.cells.get(ref)?.obj as Value | undefined)?.data.value;

describe('a transaction', () => {
  beforeEach(async () => {
    vi.spyOn(console, 'error').mockImplementation(() => {});
    state = State.create(new Root({}), { runTask: <T>(t: Task<T>) => t.run() });
    await set('a', 1);
  });

  it('is reverted for a cell that failed in it, and says which', async () => {
    const told = await inOne(async () => {
      await set('b', 2);
      await set('a', -1);
      await set('c', 3);
    });
    expect(told).toEqual([[{ ref: 'a', label: 'Value 1', errorText: 'Error: no -1' }]]);
    expect([valueOf('a'), state.cells.has('b'), state.cells.has('c')]).toEqual([1, false, false]);
  });

  it('is not for one in error before it, made again and failing again included', async () => {
    await set('bad', -1);
    const told = await inOne(async () => {
      await set('a', 5);
      await set('bad', -2);
    });
    expect(told).toEqual([]);
    expect([valueOf('a'), state.cells.get('bad')!.status]).toEqual([5, 'error']);
  });

  it('is not for one mended or removed since, nor for one whose error is kept', async () => {
    const told = await inOne(async () => {
      await set('a', -1);
      await set('a', 4);
      await set('b', -1);
      await state.runTask(state.updateTree(state.build().delete('b')));
      await set('kept', -1, { keepErrors: true });
    });
    expect(told).toEqual([]);
    expect([valueOf('a'), state.cells.get('kept')!.status]).toEqual([4, 'error']);
  });

  it('is not for one inside it that threw or was reverted, and whoever ran that knows', async () => {
    const told = await inOne(async () => {
      await set('b', 2);
      expect(await inOne(() => set('a', -1))).toHaveLength(1);
      const thrown = inOne(async () => {
        await set('a', -2);
        throw new Error('stop');
      });
      await expect(thrown).rejects.toThrow('stop');
      await set('c', 3);
    });
    expect(told).toEqual([]);
    expect([valueOf('a'), valueOf('b'), valueOf('c')]).toEqual([1, 2, 3]);
  });

  it('is with one inside it that was with nobody told, by the same cell', async () => {
    const told = await inOne(async () => {
      await set('b', 2);
      await state.runTask(state.transaction(async () => void (await set('a', -1))));
      await set('c', 3);
    });
    expect(told).toEqual([[{ ref: 'a', label: 'Value 1', errorText: 'Error: no -1' }]]);
    expect([valueOf('a'), state.cells.has('b')]).toEqual([1, false]);
  });

  it('one that began in another and ends after it still answers for its own', async () => {
    let go!: () => void;
    const held = new Promise<void>((r) => {
      go = r;
    });
    let second!: Promise<State.FailedCell[][]>;
    const first = await inOne(async () => {
      second = inOne(async () => {
        await held;
        await set('a', -1);
      });
      await set('b', 2);
    });
    go();
    expect(first).toEqual([]);
    expect((await second)[0]?.map((c) => c.ref)).toEqual(['a']);
    expect(valueOf('a')).toBe(1);
  });

  it('is not for a cell that failed in the one around it, nor is that one for a cell mended after', async () => {
    let inner: State.FailedCell[][] | undefined;
    const told = await inOne(async () => {
      await set('a', -1);
      inner = await inOne(() => set('b', 2));
      await state.runTask(state.transaction(async () => void (await set('c', 3))));
      await set('a', 7);
    });
    expect([inner, told]).toEqual([[], []]);
    expect([valueOf('a'), valueOf('b'), valueOf('c')]).toEqual([7, 2, 3]);
  });

  it('is not for what one before it in the same one was reverted for with nobody told: the one around is', async () => {
    let inner: State.FailedCell[][] | undefined;
    const told = await inOne(async () => {
      await state.runTask(state.transaction(async () => void (await set('a', -1))));
      inner = await inOne(() => set('b', 2));
    });
    expect(inner).toEqual([]);
    expect(told.map((cells) => cells.map((c) => c.ref))).toEqual([['a']]);
    expect(state.cells.has('b')).toBe(false);
  });

  it('is not for a cell that failed outside before it, while another was open', async () => {
    let end!: () => void;
    const held = new Promise<void>((r) => {
      end = r;
    });
    let open!: Promise<State.FailedCell[][]>;
    await inOne(async () => {
      open = inOne(() => held);
    });
    await set('bad', -1);
    expect(await inOne(() => set('b', 2))).toEqual([]);
    expect(valueOf('b')).toBe(2);
    end();
    await open;
  });

  it('is not for a cell that an update begun before it failed, edited in it and failing again included', async () => {
    let go!: () => void;
    const held = new Promise<void>((r) => {
      go = r;
    });
    const before = state.updateTree(state.build().toRoot<Root>().apply(Held, { held }, { ref: 'bad' })).run();
    const told = await inOne(async () => {
      go();
      await before;
      await state.runTask(
        state.updateTree(
          state
            .build()
            .to('bad')
            .update(Held, () => ({ held })),
        ),
      );
      await set('b', 2);
    });
    expect(told).toEqual([]);
    expect([state.cells.get('bad')!.status, valueOf('b')]).toEqual(['error', 2]);
  });

  it('is not for a cell whose failure is kept after one that was not', async () => {
    const told = await inOne(async () => {
      await set('kept', -1);
      await set('kept', -2, { keepErrors: true });
      await set('b', 2);
    });
    expect(told).toEqual([]);
    expect([state.cells.get('kept')!.errorText, valueOf('b')]).toEqual(['Error: no -2', 2]);
  });

  it('is not for a cell kept in it, made again and failing again by an edit of its parent or a revert inside', async () => {
    const under = (value: number) =>
      state.runTask(
        state.updateTree(state.build().to('a').apply(Under, { value }, { ref: 'kept' }), { keepErrors: true }),
      );
    let inner: State.FailedCell[][] | undefined;
    const told = await inOne(async () => {
      await under(-1);
      await set('a', 5);
      const thrown = inOne(async () => {
        await set('a', 6);
        throw new Error('stop');
      });
      await expect(thrown).rejects.toThrow('stop');
      inner = await inOne(async () => {
        await set('a', 7);
        await set('b', -1);
      });
    });
    expect(inner?.map((cells) => cells.map((c) => c.ref))).toEqual([['b']]);
    expect(told).toEqual([]);
    expect([valueOf('a'), state.cells.get('kept')!.status, state.cells.has('b')]).toEqual([5, 'error', false]);
  });

  it('stopped, leaves every cell as before it, none stopped', async () => {
    const slow = (value: number) => {
      const b = state.build();
      if (state.cells.has('slow')) b.to('slow').update(Slow, () => ({ value }));
      else b.toRoot<Root>().apply(Slow, { value }, { ref: 'slow' });
      return state.updateTree(b);
    };
    await slow(1).run();
    let abort: ((reason?: string) => void) | undefined;
    stop = () => abort?.('stop');
    const task = state.transaction(
      (ctx) =>
        slow(2)
          .runInContext(ctx)
          .then(() => {}),
      { rethrowErrors: true },
    );
    await expect(task.run((p) => (abort = p.requestAbort), 0)).rejects.toMatchObject({ isAborted: true });
    stop = undefined;
    const cell = state.cells.get('slow')!;
    expect([cell.status, cell.errorText, valueOf('slow')]).toEqual(['ok', undefined, 1]);
    expect(state.behaviors.isUpdating.value).toBe(false);
  });

  it('an update with `revertOnError` stopped leaves them the same', async () => {
    await state.runTask(state.updateTree(state.build().toRoot<Root>().apply(Slow, { value: 1 }, { ref: 'slow' })));
    let abort: ((reason?: string) => void) | undefined;
    stop = () => abort?.('stop');
    const b = state
      .build()
      .to('slow')
      .update(Slow, () => ({ value: 2 }));
    const task = state.updateTree(b, { revertOnError: true });
    await expect(task.run((p) => (abort = p.requestAbort), 0)).rejects.toMatchObject({ isAborted: true });
    stop = undefined;
    expect([state.cells.get('slow')!.status, valueOf('slow')]).toEqual(['ok', 1]);
  });

  it('that made nothing leaves no undo step, and those before it', async () => {
    const inUndo = (edits: () => Promise<unknown>, canUndo: string) =>
      state.runTask(state.transaction(async () => void (await edits()), { canUndo }));
    await inUndo(() => set('a', 5), 'First');
    await inUndo(async () => {
      await set('b', -1);
      await state.runTask(state.updateTree(state.build().delete('b')));
    }, 'Nothing');
    expect(state.latestUndoLabel).toBe('First');
    await state.runTask(state.undo());
    expect([valueOf('a'), state.canUndo]).toEqual([1, false]);
  });
});
