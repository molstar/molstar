/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { StructPluginInternals } from '../../plugin.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { testStructPlugin } from '../../testing.js';
import { testSecurityDefaults } from '../policy.js';

// One file with another only when read the same way (plugin › Security › A held asset): the server answers cookies with
// 1CBS, a read without them with 1CRN.

const file = (name: string) => readFileSync(new URL(`../../../../../../data/examples/${name}`, import.meta.url));
const Url = 'https://a.test/x.cif';
let asked: (string | undefined)[];
let isAway: boolean;
let isPublic: boolean;
let p: StructPluginInternals;

beforeEach(async () => {
  asked = [];
  isAway = false;
  isPublic = true;
  vi.stubGlobal('fetch', async (_: unknown, init?: RequestInit) => {
    asked.push(init?.credentials);
    if (isAway) return new Response('', { status: 404 });
    if (init?.credentials === 'include') return new Response(file('1cbs_updated.cif'));
    return isPublic ? new Response(file('1crn.cif')) : new Response('', { status: 403 });
  });
  const test = testSecurityDefaults({ hosts: ['a.test'] });
  p = (await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    config: { security: { test: { ...test, host: { ...test.host, credentials: 'include' } } } },
    assets: () => ({ manager: new DefaultAssetManager() }),
  })) as StructPluginInternals;
});
afterEach(() => p.dispose());

const run = async (id: string, args: object = {}, origin = 'person') => {
  const r = await p.commands.run(id as 'history.undo', args as never, { origin } as never);
  await p.settle();
  return r;
};
const document = JSON.stringify({
  metadata: { version: '1', timestamp: '' },
  root: {
    kind: 'root',
    children: [
      {
        kind: 'download',
        params: { url: Url },
        children: [
          { kind: 'parse', params: { format: 'mmcif' }, children: [{ kind: 'structure', params: { type: 'model' } }] },
        ],
      },
    ],
  },
});
const byHost = () => run('data.load-url', { url: Url, copy: true }, 'host');
const byDocument = () => run('data.load-mvs', { data: document, document: 'd' }, 'file');
const names = () => p.models.scene.roots.value.map((n) => n.label).sort();

describe('a file the host read with cookies', () => {
  it("is not a document's: it makes its own read", async () => {
    await byHost();
    expect(await byDocument()).toMatchObject({ ok: true });
    expect(names()).toEqual(['1CBS', '1CRN']);
    expect(asked).toEqual(['include', 'omit']);
  });

  it('nor when its own read is refused', async () => {
    isPublic = false;
    await byHost();
    expect(await byDocument()).toMatchObject({ message: expect.stringMatching(/Not shown: .*403/) });
    // the document's own row is there, and holds nothing of the host's
    expect(names()).toEqual(['1CBS', 'Structure']);
  });

  it("nor the document's the host's", async () => {
    await byDocument();
    await byHost();
    expect(names()).toEqual(['1CBS', '1CRN']);
  });

  it.each([
    ['the host first', [byHost, byDocument]],
    ['the document first', [byDocument, byHost]],
  ] as const)('Undo brings each its own, with the server away: %s', async (_, loads) => {
    for (const load of loads) await load();
    await run('session.clear', { confirm: true });
    isAway = true;
    for (const id of ['history.undo', 'history.redo', 'history.undo']) {
      const r = await run(id);
      expect(r).toMatchObject({ ok: true, message: expect.not.stringMatching(/brought|Read again/) });
    }
    expect(names()).toEqual(['1CBS', '1CRN']);
    expect(asked).toHaveLength(2);
  });
});

it('read the same way it is read once', async () => {
  await byHost();
  await byHost();
  expect(names()).toHaveLength(2);
  expect(asked).toEqual(['include']);
});
