/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */
// @vitest-environment node

import { DefaultAssetManager } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StateTransformer } from '@molstar/core/state';
import { beforeEach, describe, expect, it, vi } from 'vitest';
import { sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import { testSecurityDefaults } from '../../security/policy.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { languageOf, plainUrls } from '../io.js';
import { sessionPartOf } from '../index.js';

// A stranger's session asks for no address the policy refuses (plugin › Security › Policy): every kind of the default
// composition with an address in its params, the late ones too, opened with one. What reads by itself, past the asset
// manager, calls the page's `fetch` here.

type Values = Record<string, unknown>;

/** `params`' defaults with `address` wherever one may be (a URL, a source that may be one); none has: undefined. */
function addressed(params: PD.Params, address: string): Values | undefined {
  const out: Values = {};
  for (const [name, p] of Object.entries(params)) {
    if (p.type === 'url' || (p.type === 'text' && ['url', 'uri', 'serverUrl'].includes(name))) out[name] = address;
    else if (p.type === 'mapped' && p.select.options.some(([o]) => o === 'url'))
      out[name] = { name: 'url', params: address };
    else if (p.type === 'group') {
      const inner = addressed(p.params as PD.Params, address);
      if (inner) out[name] = inner;
    } else if (p.type === 'object-list') {
      const inner = addressed(p.element as PD.Params, address);
      if (inner) out[name] = [inner];
    }
  }
  return Object.keys(out).length ? { ...PD.getDefaultValues(params), ...out } : undefined;
}

const fetched = vi.fn(async (_url: string, _init?: RequestInit) => new Response('', { status: 404 }));
beforeEach(() => {
  fetched.mockClear();
  vi.stubGlobal('fetch', fetched);
});

const make = async (hosts: readonly string[]) => {
  let ctx: StructFeatureContext | undefined;
  const features = DefaultStructPluginSpec().features as StructFeature[];
  const spy: StructFeature = { id: 'test-context', title: 'Test', init: (c) => void (ctx = c) };
  const p = await sceneTestPlugin({
    features: [...features, spy],
    config: { security: { test: testSecurityDefaults({ hosts }) } },
    // the page's own manager: it fetches
    assets: () => ({ manager: new DefaultAssetManager() }),
  });
  for (const f of features) await f.session?.late?.load(ctx!);
  const { transformers } = languageOf(sessionPartOf(ctx!.config)!);
  const defs = [...transformers].map(([kind, t]) => {
    const { params } = (t as StateTransformer).definition;
    try {
      return [kind, (typeof params === 'function' ? params(undefined as never, p.engine) : params) ?? {}] as const;
    } catch {
      return [kind, {}] as const;
    }
  });
  /** The session tree of one cell of `kind` that names `address`. */
  const tree = (kind: string, address: string) => ({
    kind: 'session',
    params: { version: '1.0.0' },
    children: [
      {
        kind: 'data',
        children: [
          { kind: 'create-group', id: 'g', params: { label: 'A' } },
          { kind, id: 'k', params: addressed(defs.find(([k]) => k === kind)![1] as PD.Params, address)! as never },
        ],
      },
    ],
  });
  const kinds = defs.filter(([, d]) => addressed(d as PD.Params, 'x')).map(([k]) => k);
  const open = (kind: string, address: string) =>
    p.plugin.commands.run('session.open', { data: JSON.stringify(tree(kind, address)) });
  return { p, kinds, tree, open };
};

describe('an address in a session', () => {
  it('is told to the opener, and never asked for at a host the policy refuses, whatever kind names it', async () => {
    const { p, kinds, tree, open } = await make(['files.test']);
    expect(kinds).toEqual(
      expect.arrayContaining([
        'download',
        'download-blob',
        'particle-list-from-pack-stream',
        'particle-tile-set-from-pack',
      ]),
    );
    const said: Record<string, string> = {};
    for (const kind of kinds)
      for (const address of ['https://evil.example/x.mspk', 'https://127.0.0.1:9/x.mspk']) {
        expect([kind, plainUrls(tree(kind, address))]).toEqual([kind, [address]]);
        said[`${kind} ${address}`] = JSON.stringify(await open(kind, address));
      }
    await p.settle();
    expect(fetched.mock.calls.map(([url]) => url)).toEqual([]);
    for (const kind of ['particle-list-from-pack-stream', 'particle-tile-set-from-pack']) {
      expect(said[`${kind} https://evil.example/x.mspk`]).toContain('evil.example');
      expect(said[`${kind} https://127.0.0.1:9/x.mspk`]).toContain('127.0.0.1:9 is on the private network');
    }
    await p.dispose();
  });

  it("a density stream's server, a skybox's faces and the panorama of a light are told too", () => {
    const at = (n: string) => `https://evil.example/${n}`;
    const faces = Object.fromEntries(['nx', 'ny', 'nz', 'px', 'py', 'pz'].map((f) => [f, at(f)]));
    const params = {
      serverUrl: at('ds'),
      props: { variant: { name: 'skybox', params: { faces: { name: 'urls', params: faces } } } },
      environment: { name: 'image', params: { source: { name: 'url', params: at('room') } } },
    };
    expect(plainUrls({ kind: 'session', params } as never)).toEqual([at('ds'), ...Object.values(faces), at('room')]);
  });

  it('a pack at an allowed host is asked for with what the policy grants', async () => {
    const { p, open } = await make(['files.test']);
    for (const kind of ['particle-list-from-pack-stream', 'particle-tile-set-from-pack']) {
      fetched.mockClear();
      await open(kind, 'https://files.test/x.mspk');
      expect(fetched).toHaveBeenCalledTimes(1);
      const [url, init] = fetched.mock.calls[0];
      expect(url).toBe('https://files.test/x.mspk');
      expect(init).toMatchObject({ headers: { Range: 'bytes=0-63' }, credentials: 'omit', redirect: 'error' });
    }
    await p.dispose();
  });
});
