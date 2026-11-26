/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import type { StructPluginInternals } from '../../../plugin.js';
import { testStructPlugin } from '../../../testing.js';
import type { SnapshotEvent } from '../index.js';

// The `snapshot` occurrence (plugin › Behaviors › Events): a step shown, once whichever path showed it.
let p: StructPluginInternals;
const heard: SnapshotEvent[] = [];
beforeAll(async () => {
  p = (await testStructPlugin()) as StructPluginInternals;
  p.events.snapshot.subscribe((e) => heard.push(e));
  for (const title of ['one', 'two']) await p.commands.run('snapshot.add', { title });
});
afterAll(() => p.dispose());

describe('the snapshot occurrence', () => {
  it('apply, next and the same step again: once each', async () => {
    heard.length = 0;
    await p.commands.run('snapshot.apply', { key: 'one' });
    await p.commands.run('snapshot.next', {});
    await p.commands.run('snapshot.apply', { key: 'two' });
    await p.settle({ frames: false });
    expect(heard).toEqual([
      { kind: 'applied', key: 'one' },
      { kind: 'applied', key: 'two' },
      { kind: 'applied', key: 'two' },
    ]);
  });

  it("a step the engine shows on its own: once, when its list's current moves", async () => {
    heard.length = 0;
    await p.host.engine.managers.snapshot.applyKey('one');
    await p.settle({ frames: false });
    expect(heard).toEqual([{ kind: 'applied', key: 'one' }]);
  });
});
