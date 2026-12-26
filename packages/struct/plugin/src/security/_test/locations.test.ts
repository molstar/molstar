/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Task } from '@molstar/core/task';
import { Asset, type AssetManager } from '@molstar/core/util/assets';
import { describe, expect, it } from 'vitest';
import { policyAssetManager } from '../assets.js';
import { checkLinkCommand, checkSafeFlag } from '../links.js';
import {
  appSecurityDefaults,
  embeddedSecurityDefaults,
  isPrivateNetwork,
  judgeRead,
  nodeSecurityDefaults,
  readPolicy,
} from '../policy.js';
import { redactLocation } from '../text.js';

// What is judged is what is read: a location as the URL parser reads it (controls dropped, tabs and newlines removed
// anywhere), the manager's requests and errors, redaction of what a parser would read.

/** A manager that serves every URL from memory, holds what it read, and records each request: never the network. */
function holdingManager() {
  const calls: { url: string; options: AssetManager.ResolveOptions }[] = [];
  const held = new Map<string, AssetManager.ResolveOptions>();
  const manager = {
    assets: [],
    tryFindUrl: () => undefined,
    tryFindFilename: () => undefined,
    set: () => {},
    get: () => undefined,
    delete: () => false,
    has: (a: Asset) => held.has(a.id),
    release: () => {},
    clearTag: () => {},
    clear: () => {},
    dispose: () => {},
    resolve(asset: Asset, type: string, store?: boolean | AssetManager.ResolveOptions) {
      return Task.create('read', async () => {
        const o = typeof store === 'object' ? store : {};
        const h = held.get(asset.id);
        // the core manager's rule: held bytes are not served to a read with other net options
        if (h && (h.credentials !== o.credentials || h.redirect !== o.redirect))
          throw new Error(`${(asset as Asset.Url).url} is held from a read with other credentials or redirect rule`);
        calls.push({ url: (asset as Asset.Url).url, options: o });
        if (o.store !== false) held.set(asset.id, o);
        const text = 'data';
        return { data: type === 'string' ? text : new TextEncoder().encode(text), dispose: () => {} } as any;
      });
    },
  } as unknown as AssetManager;
  return { manager, calls };
}

const app = appSecurityDefaults();
const embedded = embeddedSecurityDefaults({ page: 'https://lab.example.org/' });
const node = nodeSecurityDefaults({ hosts: ['files.rcsb.org'] });
const base = { base: 'https://lab.example.org/' };

describe('F-SEC-1: a location is judged as the parser reads it', () => {
  it('a control character before the scheme does not make a location relative (app, embedded, Node)', () => {
    for (const d of [app, embedded, node]) {
      expect(judgeRead('\u0001https://192.168.0.1/', 'file', d).allowed).toBe(false);
      expect(judgeRead('\u0001https://192.168.0.1/', 'file', d, base).allowed).toBe(false);
    }
  });

  it('a tab inside the scheme (ht\\ttps:) is read as https and judged so', () => {
    for (const d of [embedded, node]) expect(judgeRead('ht\ttps://evil.org/', 'file', d, base).allowed).toBe(false);
    expect(judgeRead('ht\ttps://10.0.0.1/', 'file', app, base).allowed).toBe(false);
  });

  it('a newline inside data: does not pass dataUrlMaxBytes; a control before blob: does not pass the blob check', () => {
    const big = `da\nta:text/plain;base64,${'A'.repeat(100)}`;
    expect(judgeRead(big, 'file', app, { dataUrlMaxBytes: 10 })).toMatchObject({
      code: 'struct.security.bound-exceeded',
    });
    expect(judgeRead('\u0001blob:https://lab.example.org/1', 'file', app).allowed).toBe(false);
    const blob = 'blob:https://lab.example.org/1';
    expect(judgeRead(`\u0001${blob}`, 'file', app, {}, { blobs: new Set([blob]) }).allowed).toBe(true);
  });

  it('EC-281: a trailing dot, NAT64, 6to4, benchmarking, multicast and reserved addresses are the private network', () => {
    for (const h of [
      'localhost.',
      'printer.local.',
      '[64:ff9b::c0a8:1]',
      '[2002:a00:1::]',
      '198.18.0.1',
      '224.0.0.1',
      '240.0.0.1',
      '[::]',
    ])
      expect(isPrivateNetwork(new URL(`https://${h}/`))).toBe(true);
    expect(isPrivateNetwork(new URL('https://[64:ff9b::808:808]/'))).toBe(false);
    expect(isPrivateNetwork(new URL('https://[2002:808:808::]/'))).toBe(false);
    expect(judgeRead('https://localhost./a', 'file', app).allowed).toBe(false);
  });
});

describe('F-SEC-1: the manager', () => {
  it("the inner manager's errors are redacted, the original kept as their cause", async () => {
    const failing = {
      ...holdingManager().manager,
      resolve: () =>
        Task.create('read', async () => {
          throw new Error('Download of https://x.org/a?token=SECRET failed (403)');
        }),
    } as unknown as AssetManager;
    const assets = policyAssetManager(failing, readPolicy(app), { scope: () => ({ origin: 'host' }) });
    const e = await assets
      .resolve(Asset.Url('https://x.org/a?token=SECRET'), 'string')
      .run()
      .catch((x) => x);
    expect(e.message).toBe('Download of https://x.org/a?… failed (403)');
    expect(e.cause.message).toContain('SECRET');
  });

  it('a cell loaded by the person and re-run with no scope is judged as file and served by its own read', async () => {
    const { manager, calls } = holdingManager();
    let scope: { origin: 'person' } | undefined = { origin: 'person' };
    const assets = policyAssetManager(manager, readPolicy(app), { scope: () => scope });
    const cell = Asset.Url('https://files.rcsb.org/1cbs.cif');
    await assets.resolve(cell, 'string').run();
    expect(calls[0].options.redirect).toBe('follow');
    scope = undefined;
    expect((await assets.resolve(cell, 'string').run()).data).toBe('data');
    // judged by its origin all the same: with no scope a private location is refused
    await expect(assets.resolve(Asset.Url('https://127.0.0.1/x'), 'string').run()).rejects.toMatchObject({
      code: 'struct.security.location-refused',
    });
  });

  it('a file, a URL parameter or a link cannot send a body or headers; the person and the host can', async () => {
    const { manager, calls } = holdingManager();
    const assets = policyAssetManager(manager, readPolicy(app));
    const post = Asset.Url('https://files.rcsb.org/api', { body: '{"delete":true}' });
    const auth = Asset.Url('https://files.rcsb.org/api', { headers: { Authorization: 'x' } });
    for (const origin of ['file', 'url', 'link'] as const)
      for (const a of [post, auth])
        await expect(assets.forScope({ origin }).resolve(a, 'string').run()).rejects.toMatchObject({
          code: 'struct.security.location-refused',
        });
    // no scope is a file's
    await expect(assets.resolve(post, 'string').run()).rejects.toMatchObject({
      code: 'struct.security.location-refused',
    });
    expect(calls).toHaveLength(0);
    await assets.forScope({ origin: 'host' }).resolve(post, 'string').run();
    expect(calls).toHaveLength(1);
  });

  it('EC-285: an image an untrusted description names is read as file: an unlisted or private host is not read', async () => {
    const { manager, calls } = holdingManager();
    const listed = readPolicy({ ...app, file: { ...app.file, hosts: ['files.rcsb.org'], unknownHosts: 'refuse' } });
    const assets = policyAssetManager(manager, listed);
    for (const img of ['https://tracker.example.org/pixel.png', 'https://192.168.0.1/cam.jpg'])
      await expect(assets.resolve(Asset.Url(img), 'binary').run()).rejects.toMatchObject({
        code: 'struct.security.location-refused',
      });
    expect(calls).toHaveLength(0);
    await assets.resolve(Asset.Url('https://files.rcsb.org/fig.png'), 'binary').run();
    expect(calls).toHaveLength(1);
  });
});

describe('F-SEC-6: redaction of what a parser would read', () => {
  it('a protocol-relative location and one behind a control character lose their credentials', () => {
    expect(redactLocation('//user:pw@h.org/p?sig=1')).toBe('//h.org/p?…');
    expect(redactLocation('\u0001https://user:pw@h.org/p')).toBe('https://h.org/p');
    expect(redactLocation('ht\ttps://user:pw@h.org/p')).toBe('https://h.org/p');
    expect(redactLocation('mailto:someone@example.org?subject=x')).toBe('mailto:…');
  });
});

describe('F-SEC-4: settings and storage are never safe', () => {
  it('even flagged safe, a settings or storage command is refused for links and by the flag rule', () => {
    const set = { id: 'settings.set', effect: 'view' as const, safe: true };
    expect(checkSafeFlag(set)).toContain('changes what the person keeps');
    expect(checkSafeFlag({ id: 'storage.forget', effect: 'view', safe: true })).toBeDefined();
    expect(checkLinkCommand('settings.set', set)).toMatchObject({ allowed: false });
    expect(checkSafeFlag({ id: 'x.toggle', effect: 'commit', safe: true }, true)).toBeUndefined();
  });
});
