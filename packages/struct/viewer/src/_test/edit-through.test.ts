/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import { restingEdit } from '../views/edit-through.js';
import { defaultPlugin, load1cbs } from './fixture.js';

// A value that waits for its rest (viewer › Scene, the curve of a volume), ended from outside its own field.

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
  await load1cbs(plugin);
});
afterAll(async () => {
  await plugin?.dispose();
});

const Long = 60_000;
function edit(sent: number[]) {
  const value = new State<number>(0);
  return restingEdit<number>(
    plugin.commands.transactions,
    {
      key: 'test:resting',
      read: value.asReadonly,
      label: 'Test',
      send: async (v) => {
        sent.push(v);
        value.set(v);
        return { ok: true };
      },
    },
    Long,
  );
}

describe('restingEdit', () => {
  it('Undo during the rest runs at once: the waiting value is dropped, the step before undone', async () => {
    const sent: number[] = [];
    const tx = edit(sent);
    tx.update(1);
    const steps = plugin.models.history.steps.value.length;
    const r = await plugin.commands.run('history.undo', {});
    expect(r.ok).toBe(true);
    expect((await tx.outcome).ok).toBe(false);
    expect(sent).toEqual([]);
    expect(plugin.models.history.steps.value.length).toBe(steps - 1);
    await plugin.commands.run('history.redo', {});
  });

  it('another edit of the key begun during the rest: the value is sent, at once', async () => {
    const sent: number[] = [];
    const first = edit(sent);
    first.update(1);
    const next = edit(sent);
    expect((await first.outcome).ok).toBe(true);
    expect(sent).toEqual([1]);
    next.update(2);
    await next.commit();
    expect(sent).toEqual([1, 2]);
  });
});
