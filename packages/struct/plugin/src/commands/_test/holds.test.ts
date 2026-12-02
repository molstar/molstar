/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import type { StructCommand } from '../types.js';
import type { StructFeature } from '../../spec.js';
import type { StructPlugin } from '../../plugin.js';
import { testStructPlugin } from '../../testing.js';

// Whether a task holds the app is the task's (plugin › Reporting › Tasks; v5's `useOverlay`): a command's `holds`, a
// run's `holds` over it either way, a host task's option.

const waiting: StructCommand = {
  id: 'test.wait',
  title: 'Wait',
  category: 'Test',
  effect: 'view',
  holds: true,
  run: (_args, _ctx, signal) =>
    new Promise((_, reject) => signal.addEventListener('abort', () => reject(new Error('aborted')))),
};
const plain: StructCommand = { ...waiting, id: 'test.wait-plain', title: 'Wait plainly', holds: undefined };
const Waits: StructFeature = { id: 'test-waits', title: 'Waits', commands: () => [waiting, plain] };

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await testStructPlugin({ features: [Waits] });
});
afterAll(() => plugin.dispose());

/** The task a run lists while it runs: its `holds`; then the run cancelled. */
async function heldBy(id: string, options: { holds?: boolean } = {}) {
  const ctl = new AbortController();
  const run = plugin.commands.run(id as never, {} as never, { signal: ctl.signal, ...options });
  await vi.waitFor(
    () => {
      if (plugin.models.tasks.list.value.length === 0) throw new Error('not yet');
    },
    { timeout: 10_000, interval: 0 },
  );
  const task = plugin.models.tasks.list.value[0];
  ctl.abort();
  await run;
  await plugin.settle();
  return task?.holds ?? false;
}

describe('a task that holds the app', () => {
  it("is its command's choice, and a run's `holds` overrides it either way", async () => {
    expect(await heldBy('test.wait')).toBe(true);
    expect(await heldBy('test.wait', { holds: false })).toBe(false);
    expect(await heldBy('test.wait-plain')).toBe(false);
    expect(await heldBy('test.wait-plain', { holds: true })).toBe(true);
  });

  it("is a host task's option (runTask), default not", async () => {
    let seen: boolean[] = [];
    const sub = plugin.models.tasks.list.subscribe((l) => {
      seen = [...seen, ...l.map((t) => !!t.holds)];
    });
    await plugin.runTask('Aligning', async () => 0, { holds: true });
    await plugin.runTask('Counting', async () => 0);
    sub.unsubscribe();
    expect(seen).toEqual([true, false]);
  });
});
