/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterEach, describe, expect, it } from 'vitest';
import { Asset } from '@molstar/core/util/assets';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { Task } from '@molstar/core/task';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { statusBridge } from '../index.js';
import { microtasks } from './fixture.js';

// A download's pill shows its progress (viewer › Stage › Status): the bytes a read reports reach the task list as the
// engine's task and its parts, and the pill shows them. The read is a recording one (no network): it reports bytes
// the way a fetch does, then waits for the test.

const cif = readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif'), 'utf8');

/**
 * A read of `fixture:` URLs that reports what the test tells it and waits for `release` before it answers: `report`
 * says bytes against a length, `says` a message with no length (a compressed body), as `readResponseBody` does.
 */
function slowReads() {
  const gate = {
    release: () => undefined as void,
    report: async (_current: number, _max: number) => undefined as void,
    says: async (_message: string) => undefined as void,
  };
  class SlowAssetManager extends DefaultAssetManager {
    override resolve(asset: Asset, type: never): never {
      const file = Asset.File(new File([cif], 'big.cif'));
      const done = super.resolve(file, type);
      return Task.create('Download', async (ctx) => {
        const wait = new Promise<void>((r) => (gate.release = r));
        gate.report = async (current, max) =>
          void (await ctx.update({ message: 'Downloading...', isIndeterminate: false, current, max }));
        gate.says = async (message) => void (await ctx.update({ message, isIndeterminate: true }));
        await ctx.update({ message: 'Waiting for server...', isIndeterminate: true });
        await wait;
        return done.runAsChild(ctx);
      }) as never;
    }
  }
  return { gate, provider: () => ({ manager: new SlowAssetManager() }) };
}

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

/** A load running on a read the test steers; the bridge's timers run at once (the wait is not the subject). */
async function downloading() {
  const reads = slowReads();
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    assets: reads.provider as never,
  });
  const b = statusBridge(plugin, { timers: { setTimeout: (fn) => (fn(), 0), clearTimeout: () => undefined } });
  const load = plugin.api.data.loadUrl({ url: 'fixture:big.cif', format: 'mmcif' } as never);
  const tasks = plugin.models.tasks;
  for (let i = 0; i < 400 && !tasks.list.value.some((t) => t.id.startsWith('engine:')); i++)
    await new Promise((r) => setTimeout(r, 1));
  const engine = () => tasks.list.value.find((t) => t.id.startsWith('engine:'));
  const settled = async () => microtasks(8);
  return {
    b,
    plugin,
    engine,
    settled,
    gate: reads.gate,
    async finish() {
      reads.gate.release();
      await load;
      b.dispose();
    },
  };
}

describe('a download in the task list', () => {
  it('its bytes reach the list as the engine task, a determinate read as its progress, an unsized one as its message', async () => {
    const d = await downloading();
    await d.gate.report(1_200_000, 3_400_000);
    await d.settled();
    expect(d.engine()).toMatchObject({ progress: { current: 1_200_000, max: 3_400_000 } });
    await d.gate.says('Downloading... 1.20 MB');
    await d.settled();
    expect(d.engine()).toMatchObject({ progress: 'indeterminate', message: 'Downloading... 1.20 MB' });
    await d.finish();
  });
});
