/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import type { StructPluginInternals } from '../../plugin.js';
import { testSecurityDefaults } from '../../security/policy.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { ccp4Map, testStructPlugin } from '../../testing.js';

// Whatever loads a file, its server is asked once (plugin › Loading › A load under way).

const example = (name: string) => readFileSync(new URL(`../../../../../../data/examples/${name}`, import.meta.url));
const Png = Buffer.from(
  'iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVR42mNk+M9QDwADhgGAWjR9awAAAABJRU5ErkJggg==',
  'base64',
);
const Files: Readonly<Record<string, () => BodyInit>> = {
  '/map.ccp4': () => ccp4Map('map').bytes as BodyInit,
  '/1crn.cif': () => example('1crn.cif'),
  '/protein.pdb': () => example('trajectory/protein.pdb'),
  '/protein.dcd': () => example('trajectory/protein.dcd'),
  '/a.png': () => Png,
};
const at = (name: string) => `https://a.test/${name}`;

let asked: string[];
let p: StructPluginInternals;
beforeEach(async () => {
  asked = [];
  vi.stubGlobal('fetch', async (input: string | URL | Request) => {
    const path = new URL(input instanceof Request ? input.url : input).pathname;
    asked.push(path);
    return new Response(Files[path]());
  });
  p = (await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    config: { security: { test: testSecurityDefaults({ hosts: ['a.test'] }) } },
    assets: () => ({ manager: new DefaultAssetManager() }),
  })) as StructPluginInternals;
});
afterEach(() => p.dispose());

const mvs = JSON.stringify({
  metadata: { version: '1', timestamp: '' },
  root: {
    kind: 'root',
    children: [1, 2].map(() => ({
      kind: 'download',
      params: { url: at('1crn.cif') },
      children: [
        { kind: 'parse', params: { format: 'mmcif' }, children: [{ kind: 'structure', params: { type: 'model' } }] },
      ],
    })),
  },
});

it.each<[string, string, object, string[]]>([
  ['a map', 'data.load-url', { url: at('map.ccp4') }, ['/map.ccp4']],
  ['a map, its format given', 'data.load-url', { url: at('map.ccp4'), format: 'ccp4' }, ['/map.ccp4']],
  ['a map', 'data.load-volume', { url: at('map.ccp4') }, ['/map.ccp4']],
  ['a map of any size', 'data.load-volume', { url: at('map.ccp4'), mode: 'whole' }, ['/map.ccp4']],
  ['a structure', 'data.load-url', { url: at('1crn.cif') }, ['/1crn.cif']],
  ['a structure, its format given', 'data.load-url', { url: at('1crn.cif'), format: 'mmcif' }, ['/1crn.cif']],
  ['a document with it twice', 'data.load-mvs', { data: mvs }, ['/1crn.cif']],
  [
    'a trajectory',
    'data.load-trajectory',
    { model: { url: at('protein.pdb') }, coordinates: { url: at('protein.dcd') } },
    ['/protein.dcd', '/protein.pdb'],
  ],
])('%s by %s is read once', async (_, id, args, files) => {
  for (const origin of ['person', 'host']) {
    const r = await p.commands.run(id as 'data.load-url', args as never, { origin } as never);
    expect(r).toMatchObject({ ok: true });
    await p.settle();
    expect([...asked].sort()).toEqual(files);
    await p.commands.run('session.clear', { confirm: true } as never);
    asked = [];
    p.commands.history?.clear?.();
  }
});

it('a picture of a text is read once', async () => {
  await p.models.snapshots.picture(at('a.png'));
  expect(asked).toEqual(['/a.png']);
});
