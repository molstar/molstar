/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { Asset } from '@molstar/core/util/assets';
import { CustomPropertyDescriptor } from '@molstar/model/model/custom-property';
import { CustomStructureProperty } from '@molstar/model/props/common/custom-structure-property';
import { definitionOf } from '../../../commands/adapter.js';
import { load1cbs } from '../../../models/_test/scene-fixture.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { testStructPlugin } from '../../../testing.js';

// `structure.compute-properties` reads a fetching provider through the run's own assets, so the policy judges it by the
// run's origin (plugin › Security › Origins): a link's is refused a private host, a person's is not. The command is not
// safe, so no link runs it today; the test flags it for the run to pin the scope the day one does.

const Private = 'https://10.0.0.1/x.cif';

let plugin: StructPluginInternals;
let outcome: 'refused' | 'read' | undefined;
let structure: string;
beforeEach(async () => {
  outcome = undefined;
  // the app's policy: a person may read the private network, a link may not
  plugin = (await testStructPlugin({ config: { security: { host: 'app' } } })) as StructPluginInternals;
  structure = (await load1cbs(plugin.host.engine)).structure;
  await plugin.settle({ frames: false });
  const provider = CustomStructureProperty.createProvider({
    label: 'Fetching',
    descriptor: CustomPropertyDescriptor({ name: 'test-fetching' }),
    type: 'local',
    defaultParams: {},
    getParams: () => ({}),
    isApplicable: () => true,
    obtain: async (ctx) => {
      try {
        await ctx.assetManager.resolve(Asset.Url(Private), 'string').run();
        outcome = 'read';
      } catch (e) {
        outcome = (e as { code?: string }).code === 'struct.security.location-refused' ? 'refused' : 'read';
      }
      return { value: 1 };
    },
  });
  plugin.host.engine.customStructureProperties.register(provider, false);
});
afterEach(() => plugin.dispose());

describe('structure.compute-properties reads through the run’s scope', () => {
  it('a link run’s fetching provider is refused a private host', async () => {
    const def = plugin.commands.commands.value.find((c) => c.id === 'structure.compute-properties')!;
    const command = definitionOf(def) as { safe?: boolean };
    const was = command.safe;
    command.safe = true;
    let r;
    try {
      r = await plugin.commands.run(
        'structure.compute-properties',
        { structure, properties: ['test-fetching'] },
        { origin: 'link' },
      );
    } finally {
      command.safe = was;
    }
    expect(r.ok).toBe(true);
    expect(outcome).toBe('refused');
  });

  it('a person run’s is not', async () => {
    const r = await plugin.commands.run(
      'structure.compute-properties',
      { structure, properties: ['test-fetching'] },
      { origin: 'person' },
    );
    expect(r.ok).toBe(true);
    expect(outcome).toBe('read');
  });
});
