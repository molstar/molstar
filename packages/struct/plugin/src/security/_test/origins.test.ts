/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Asset, type AssetManager } from '@molstar/core/util/assets';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import type { StructCommand } from '../../commands/types.js';
import { Security } from '../../features/security/index.js';
import { createSettings, Settings } from '../../features/settings/index.js';
import { MemoryStorageArea, memoryStorage } from '../../persistence/storage.js';
import { StructStores } from '../../persistence/stores.js';
import { createStructPlugin, type StructPluginInternals } from '../../plugin.js';
import type { StructFeature } from '../../spec.js';
import { Core } from '../../features/core/index.js';
import { testStructPlugin } from '../../testing.js';

// A run's origin travels with the run, not the lane (plugin › Commands › Runner; plugin › Security › Origins), and the
// read policy is always the outermost seam, built in, and leaves nothing claimed when creation fails.

/** A private address: read by a person (the fixture adapter then says it is no fixture), refused for a link. */
const Private = 'https://10.0.0.1/x.cif';

/** What a read through the run's own assets came to: `refused` by the policy, `read` past it. */
async function probe(assets: AssetManager | undefined): Promise<'refused' | 'read'> {
  try {
    await assets!.resolve(Asset.Url(Private), 'string').run();
    return 'read';
  } catch (e) {
    return (e as { code?: string }).code === 'struct.security.location-refused' ? 'refused' : 'read';
  }
}

let release: () => void = () => {};
let gated: () => void = () => {};
let lane: Promise<void> = Promise.resolve();
let plugin: StructPluginInternals;

const probes: StructFeature = {
  id: 'probes',
  title: 'Probes',
  commands: (): StructCommand<any, any>[] => [
    {
      id: 'probe.read',
      title: 'Read',
      category: 'Probe',
      effect: 'read',
      safe: true,
      run: async (_a, ctx) => ({ data: await probe(ctx.assets), changed: false }),
    },
    {
      id: 'probe.nest',
      title: 'Nest',
      category: 'Probe',
      effect: 'read',
      safe: true,
      // a run it makes with its own signal is part of it
      run: async (_a, _ctx, signal) => {
        const r = await plugin.commands.run('probe.read', {}, { signal });
        return { data: r.ok ? r.value : r.code, changed: false };
      },
    },
    {
      id: 'probe.hold',
      title: 'Hold',
      category: 'Probe',
      effect: 'commit',
      safe: true,
      run: async (_a, ctx) => {
        const lane = plugin.runner.scope()?.origin;
        const read = await probe(ctx.assets);
        await new Promise<void>((r) => {
          release = r;
          gated();
        });
        return { data: { lane, read }, changed: false };
      },
    },
  ],
};

beforeAll(async () => {
  // the app's policy: a person may read the private network, a link may not
  plugin = (await testStructPlugin({
    features: [probes],
    config: { security: { host: 'app' } },
  })) as StructPluginInternals;
});
afterAll(() => plugin.dispose());

/** A lane run held until `release()`: resolves once it holds the lane. */
async function holding(origin: 'link' | 'person') {
  const holds = new Promise<void>((r) => {
    gated = r;
  });
  const held = plugin.commands.run('probe.hold', {}, { origin });
  const first = await Promise.race([holds.then(() => undefined), held]);
  if (first) throw new Error(`the hold ended at once: ${JSON.stringify(first)}`);
  lane = held.then(() => {});
  return { held };
}

describe("F-SEC-1: a run's origin travels with the run, not the lane", () => {
  it("a person's run while a link's commit run is in flight is judged as person", async () => {
    const { held } = await holding('link');
    expect(plugin.runner.scope()?.origin).toBe('link');
    expect(await plugin.commands.run('probe.read', {}, { origin: 'person' })).toMatchObject({
      ok: true,
      value: 'read',
    });
    release();
    expect(await held).toMatchObject({ ok: true, value: { lane: 'link', read: 'refused' } });
  });

  it('a link view run while a person holds the lane is judged as link, and a run it makes stays link', async () => {
    const { held } = await holding('person');
    expect(await plugin.commands.run('probe.read', {}, { origin: 'link' })).toMatchObject({ value: 'refused' });
    expect(await plugin.commands.run('probe.nest', {}, { origin: 'link' })).toMatchObject({ value: 'refused' });
    expect(await plugin.commands.run('probe.nest', {}, { origin: 'person' })).toMatchObject({ value: 'read' });
    release();
    expect(await held).toMatchObject({ value: { lane: 'person', read: 'read' } });
    await lane;
  });

  it('a group started by a link keeps link for its inner runs and its engine reads', async () => {
    let inner: unknown;
    let scope: unknown;
    await plugin.commands.group(
      'Linked',
      async ({ run }) => {
        scope = plugin.runner.scope()?.origin;
        inner = await run('probe.read');
      },
      undefined,
      { origin: 'link' },
    );
    expect(scope).toBe('link');
    expect(inner).toMatchObject({ value: 'refused' });
    // and an unsafe command inside it is refused as a link's
    const r = await plugin.commands.group(
      'Linked',
      async ({ run }) => void (await run('settings.set', { area: 'layout', values: {} })),
      undefined,
      {
        origin: 'link',
      },
    );
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.security.link-refused' } });
  });
});

describe('the read policy in the composition', () => {
  const seam = (id: string): StructFeature => ({ id, title: id, assets: () => (m) => m });

  it('is the outermost seam whatever the order: a seam before it in the list is wrapped by it', async () => {
    const p = (await testStructPlugin({
      features: [Core, seam('cache'), Security, Settings],
      replace: true,
    })) as StructPluginInternals;
    const manager = p.host.engine.managers.asset as AssetManager & { check?: unknown };
    expect(typeof manager.check).toBe('function');
    await p.dispose();
  });

  it('a seam listed after it fails creation: it would read around the policy', async () => {
    await expect(
      testStructPlugin({ features: [Core, Security, Settings, seam('cache')], replace: true }),
    ).rejects.toMatchObject({ code: 'struct.compose.assets-outside-policy' });
  });

  it('as an extension, or lazy, it fails creation: never a part that reads unjudged', async () => {
    await expect(
      testStructPlugin({ features: [Core, Settings], extensions: [Security], replace: true }),
    ).rejects.toMatchObject({ code: 'struct.compose.policy-not-built-in' });
    const stub = { id: 'security', title: 'Security', stub: {}, load: async () => Security };
    await expect(
      testStructPlugin({ features: [Core, Settings], extensions: [stub], replace: true }),
    ).rejects.toMatchObject({ code: 'struct.compose.policy-not-built-in' });
  });
});

describe('a failed creation leaves nothing claimed', () => {
  it('a feature failing after the settings: the persist key is free for the next creation', async () => {
    const boom: StructFeature = {
      id: 'boom',
      title: 'Boom',
      init: () => {
        throw new Error('no');
      },
    };
    const options = { storage: memoryStorage({ area: new MemoryStorageArea() }), persistKey: 'claim-test' };
    await expect(createStructPlugin({ features: [Core, Security, Settings, boom] }, options)).rejects.toMatchObject({
      code: 'struct.compose.feature-failed',
    });
    const again = await createStructPlugin({ features: [Core, Security, Settings] }, options);
    expect(again.models.settings.ids).toEqual(['layout', 'behaviors']);
    await again.dispose();
  });

  it('a load that throws lets go of the key before creation fails', async () => {
    const part = createSettings({ storage: memoryStorage(), persistKey: 'claim-test-2' });
    part.settings.load = () => Promise.reject(new Error('unreadable'));
    await expect(part.load()).rejects.toThrow('unreadable');
    const next = new StructStores({ persistKey: 'claim-test-2' });
    expect(() => next.claim()).not.toThrow();
    await next.dispose();
  });
});
