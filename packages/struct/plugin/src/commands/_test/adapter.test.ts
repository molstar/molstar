/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The adapter's target rule (plugin › Commands, The adapter): a `TargetInput` param reads as the `target` format, and
// such a command is blocked while nothing is loaded (EC-6).

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { DefaultStructPluginSpec } from '../../default.js';
import type { StructPlugin } from '../../plugin.js';
import { testStructPlugin } from '../../testing.js';

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true });
});
afterAll(() => plugin.dispose());

describe('a target param', () => {
  it('reads as the target format in the sentence', () => {
    expect(plugin.commands.get('representation.set')?.fields?.target).toEqual({ format: 'target' });
  });

  it('EC-6: nothing loaded, the command is blocked with "Nothing is loaded." for the menu, a key and a host', async () => {
    expect(plugin.commands.describe('representation.set')).toMatchObject({
      available: false,
      reason: 'Nothing is loaded.',
    });
    expect(await plugin.commands.run('representation.set', { target: 'all', type: 'cartoon' })).toMatchObject({
      ok: false,
      code: 'blocked',
      detail: { code: 'struct.command.nothing-loaded' },
    });
    // a command without a target is not
    expect(plugin.commands.describe('camera.reset')?.available).not.toBe(undefined);
    expect(plugin.commands.describe('data.load-entry')).toMatchObject({ available: true });
  });
});
