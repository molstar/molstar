/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { DefaultAssetManager } from '@molstar/core/util/assets';
import { afterEach, expect, it, vi } from 'vitest';
import type { StructPluginInternals } from '../../plugin.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { testStructPlugin } from '../../testing.js';
import { testSecurityDefaults } from '../policy.js';

// What a document names, as the request says it (plugin › Security › The manager): whose page reads it is not told, no
// cookie goes, no redirect is followed. A structure, a picture, a sound: one reader for all.

const Drawing = '<?xml version="1.0"?><svg xmlns="http://www.w3.org/2000/svg" width="4" height="3"><path/></svg>';
const Heavy = `<svg xmlns="http://www.w3.org/2000/svg">${[0, 1, 2, 3, 4, 5, 6]
  .map((i) => `<g id="l${i}">${(i ? `<use href="#l${i - 1}"/>` : '<path/>').repeat(10)}</g>`)
  .join('')}</svg>`;

let p: StructPluginInternals | undefined;
afterEach(() => p?.dispose());

const player = { play: async () => {}, pause() {}, onState: () => () => {}, dispose() {} };

it('a structure, a picture and a sound a document names are asked for with no referrer, cookies or redirect', async () => {
  const asked: [string, RequestInit][] = [];
  vi.stubGlobal('fetch', async (url: string, init: RequestInit) => {
    asked.push([url, init]);
    // (a drawing by an address and a type that do not say so)
    const body = url.endsWith('/drawing') ? Drawing : url.endsWith('/heavy.png') ? Heavy : 'data_x\n';
    return new Response(body, { headers: { 'content-type': 'image/png' } });
  });
  p = (await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    config: { security: { test: testSecurityDefaults({ hosts: ['a.test'] }) } },
    assets: () => ({ manager: new DefaultAssetManager() }),
    media: { open: () => player },
  })) as StructPluginInternals;
  const parse = { kind: 'parse', params: { format: 'mmcif' } };
  const root = {
    kind: 'root',
    children: [{ kind: 'download', params: { url: 'https://a.test/s.cif' }, children: [parse] }],
  };
  const data = JSON.stringify({ metadata: { version: '1', timestamp: '' }, root });
  await p.commands.run('data.load-mvs', { data } as never);
  const { snapshots } = p.models;
  expect((await snapshots.picture('https://a.test/drawing')!).blob.type).toBe('image/svg+xml');
  await expect(snapshots.picture('https://a.test/heavy.png')!).rejects.toThrow('It draws more than this viewer shows');
  await p.commands.run('audio.play', { src: 'https://a.test/s.mp3' } as never);
  await p.settle();
  expect([...new Set(asked.map(([url]) => url))].sort()).toEqual([
    'https://a.test/drawing',
    'https://a.test/heavy.png',
    'https://a.test/s.cif',
    'https://a.test/s.mp3',
  ]);
  for (const [url, init] of asked)
    expect(init, url).toMatchObject({ referrerPolicy: 'no-referrer', credentials: 'omit', redirect: 'error' });
});
