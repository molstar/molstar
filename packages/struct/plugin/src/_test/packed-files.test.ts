// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { Asset } from '@molstar/core/util/assets';
import { files, PackedAssets, packedAssets, PackedBase, type PackedFiles } from '../packed-files.js';
import { SecurityConfigDefaults, securityInForce } from '../security/config.js';
import { readPolicy } from '../security/policy.js';
import { policyAssetManager } from '../security/assets.js';

// The files a page has with it (plugin › Security › Packed files): read by their addresses with no network, the policy
// still first, nothing else let in.

const base64 = (text: string) => Buffer.from(text).toString('base64');
const Far = 'https://files.example.org/1abc.cif';
const Table: PackedFiles = { [Far]: { base64: base64('far') }, './data/my.cif': { base64: base64('mine') } };

const noNetwork = () => {
  const fetch = vi.fn(async (_: unknown) => {
    throw new Error('no network');
  });
  vi.stubGlobal('fetch', fetch);
  return fetch;
};
const read = async (manager: Pick<PackedAssets, 'resolve'>, url: string) =>
  (await manager.resolve(Asset.Url(url), 'string').run()).data;

afterEach(() => {
  delete (globalThis as { molstarPacked?: unknown }).molstarPacked;
  vi.unstubAllGlobals();
});

describe('PackedAssets', () => {
  it('reads a packed file by its address, however it is spelled, and asks the network for another', async () => {
    const fetch = noNetwork();
    const manager = new PackedAssets(Table, 'https://lab.example.org/app/index.html');
    expect(await read(manager, Far)).toBe('far');
    expect(await read(manager, 'https://FILES.example.org:443/x/../1abc.cif')).toBe('far');
    expect(await read(manager, 'https://lab.example.org/app/data/my.cif')).toBe('mine');
    expect(fetch).not.toHaveBeenCalled();
    await expect(read(manager, 'https://files.example.org/2abc.cif')).rejects.toThrow();
    expect(fetch).toHaveBeenCalledTimes(1);
  });

  it('holds a file while somebody has it, and lets go of it with the last; one over the bound is never held', async () => {
    noNetwork();
    const manager = new PackedAssets(Table);
    const asset = Asset.Url(Far);
    const [a, b] = await Promise.all([manager.resolve(asset, 'string').run(), manager.resolve(asset, 'binary').run()]);
    a.dispose();
    expect(manager.has(asset)).toBe(true);
    b.dispose();
    expect(manager.has(asset)).toBe(false);
    await expect(manager.resolve(asset, 'binary', { maxBytes: 2 }).run()).rejects.toMatchObject({
      name: 'SizeLimitExceeded',
    });
    expect(manager.has(asset)).toBe(false);
  });

  it('reads by ranges, and a file beside the page', async () => {
    const fetch = vi.fn(async (_: unknown) => new Response('beside'));
    vi.stubGlobal('fetch', fetch);
    const manager = new PackedAssets({ ...Table, 'https://a.org/b': { file: 'data/b' } });
    const reader = await manager.openRange(Asset.Url(Far)).run();
    expect(reader.size).toBe(3);
    expect(await read(manager, 'https://a.org/b')).toBe('beside');
    expect(fetch.mock.calls.map((c) => c[0])).toEqual(['data/b']);
  });

  it('a page from a disk: a file it has not says so, by its name, and is not looked for', async () => {
    const fetch = noNetwork();
    const manager = new PackedAssets(Table, PackedBase);
    await expect(read(manager, `${PackedBase}other.cif`)).rejects.toThrow('./other.cif is not packed');
    expect(fetch).not.toHaveBeenCalled();
  });
});

describe('a page with a table', () => {
  const policy = () => {
    const { defaults, context } = securityInForce(SecurityConfigDefaults().security);
    return readPolicy(defaults, context);
  };

  it('from a disk its relative addresses are read, by the policy, from the table alone', async () => {
    noNetwork();
    vi.stubGlobal('origin', 'null');
    expect(policy().check('./data/my.cif', 'host')).toMatchObject({ allowed: false });
    (globalThis as { molstarPacked?: unknown }).molstarPacked = Table;
    expect(policy().check('./data/my.cif', 'host')).toEqual({ allowed: true });
    // a file's own words are judged as before: no disk, no private host
    expect(policy().check('file:///etc/passwd', 'host')).toMatchObject({ allowed: false });
    expect(policy().check('http://localhost/x', 'file')).toMatchObject({ allowed: false });
    const inner = new PackedAssets(Table, PackedBase);
    const manager = policyAssetManager(inner, policy(), { scope: () => ({ origin: 'host' }) });
    expect(await read(manager as never, './data/my.cif')).toBe('mine');
  });

  it('its plugin reads by the table; with none, by its own', () => {
    expect(packedAssets()).toBeUndefined();
    (globalThis as { molstarPacked?: unknown }).molstarPacked = Table;
    expect(packedAssets()!().manager).toBeInstanceOf(PackedAssets);
  });

  it('files.get: one line for the app as it is made and as it is packed', async () => {
    const fetch = vi.fn(async (_: unknown) => new Response('from the server'));
    vi.stubGlobal('fetch', fetch);
    expect(await (await files.get('./data/my.cif')).text()).toBe('from the server');
    (globalThis as { molstarPacked?: unknown }).molstarPacked = Table;
    expect(await (await files.get('./data/my.cif')).text()).toBe('mine');
    expect(fetch).toHaveBeenCalledTimes(1);
  });
});
