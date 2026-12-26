/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { DefaultAssetManager, NetworkError, SizeLimitExceeded } from '../assets.js';
import type { AssetManager } from '../assets.js';
import { Task } from '../../task/index.js';
import { utf8ByteCount } from '../utf8.js';
import { describe, expect, it, vi } from 'vitest';
import {
  AssetRefused,
  BrowserAssetPolicy,
  bounded,
  checkLocation,
  HeadlessAssetPolicy,
  policyAssets,
} from '../assets-policy.js';

// The asset policy over the manager (`_spec/assets.md` §11): the location rules, the size and time bounds, the options
// every read passes to the manager.

const noSignal = new AbortController().signal;

function fakeManager(text: string, urls: string[] = []) {
  const dispose = vi.fn();
  const manager = {
    resolve: (asset: { url: string }) => {
      urls.push(asset.url);
      return Task.create('read', async () => ({ data: text, dispose: () => {} }));
    },
    dispose,
  } as unknown as AssetManager;
  return { manager, dispose };
}

describe('asset policy', () => {
  const base = 'https://example.org/app/page.html';

  it('reads nothing by default, relative locations under the base and https hosts by the browser policy', () => {
    expect(checkLocation('a.seq', HeadlessAssetPolicy)).toHaveProperty('refused');
    expect(checkLocation('https://x.org/a', HeadlessAssetPolicy)).toHaveProperty('refused');
    const p = { ...BrowserAssetPolicy, base };
    expect(checkLocation('data/a.seq', p)).toEqual({ url: 'https://example.org/app/data/a.seq', relative: true });
    expect(checkLocation('https://x.org/a', p)).toEqual({ url: 'https://x.org/a', relative: false });
    expect(checkLocation('http://x.org/a', p)).toHaveProperty('refused');
    expect(checkLocation('file:///etc/passwd', p)).toHaveProperty('refused');
    expect(checkLocation('javascript:alert(1)', p)).toHaveProperty('refused');
  });

  it('confines relative locations to the base folder and absolute ones to the listed hosts', () => {
    const p = { ...BrowserAssetPolicy, base, hosts: ['x.org'] };
    expect(checkLocation('../secret', p)).toEqual({ refused: 'outside the base folder' });
    expect(checkLocation('//evil.org/a', p)).toHaveProperty('refused');
    expect(checkLocation('https://evil.org/a', p)).toHaveProperty('refused');
    expect(checkLocation('../ok', { ...p, confine: false })).toEqual({ url: 'https://example.org/ok', relative: true });
  });

  it('classifies a location by the URL it resolves to: no spelling of another host or folder gets through', () => {
    const p = { ...HeadlessAssetPolicy, relative: true, base: 'https://example.org/app/page.html', confine: true };
    const spellings = [
      ' //evil.com/a',
      '\\\\evil.com/a',
      '/\\evil.com/a',
      '\t//evil.com/a',
      '\n/\t/evil.com/a',
      '/etc/passwd',
      '/app/../x',
      '%2e%2e/secret',
      '.%2e/secret',
      '..%2fsecret',
      'a/../../secret',
      '\thttp://evil.com/',
      ' https://evil.com/',
      'file:///etc/passwd',
      'data:text/plain,hi',
      'blob:https://example.org/abc',
      'javascript:alert(1)',
    ];
    for (const u of spellings) expect(checkLocation(u, p), JSON.stringify(u)).toHaveProperty('refused');
    // with the browser's schemes and a host list the same spellings reach no other host either
    const listed = { ...BrowserAssetPolicy, base: p.base, hosts: ['x.org'] };
    for (const u of [' //evil.com/a', '\\\\evil.com/a', '/\\evil.com/a', '\thttps://evil.com/', 'data:text/plain,hi'])
      expect(checkLocation(u, listed), JSON.stringify(u)).toHaveProperty('refused');
    // what is allowed stays allowed, spelled with the parser's own forgiveness
    expect(checkLocation(' d/a.seq\n', p)).toEqual({ url: 'https://example.org/app/d/a.seq', relative: true });
    expect(checkLocation('d/./b/../a.seq', p)).toEqual({ url: 'https://example.org/app/d/a.seq', relative: true });
  });

  it('a file base: relative locations stay in its folder, another host is refused', () => {
    const p = { ...HeadlessAssetPolicy, relative: true, base: 'file:///pkg/fixtures/', confine: true };
    expect(checkLocation('p53/a.seq', p)).toEqual({ url: 'file:///pkg/fixtures/p53/a.seq', relative: true });
    for (const u of ['../package.json', '//host/share/a', '/etc/passwd', 'file:///etc/passwd', '%2e%2e/x'])
      expect(checkLocation(u, p), u).toHaveProperty('refused');
  });

  it('a refused read rejects before the manager is asked; a read under the policy goes through', async () => {
    const urls: string[] = [];
    const { manager } = fakeManager('hello', urls);
    const reader = policyAssets(manager, { ...BrowserAssetPolicy, base });
    await expect(reader.readText('http://x.org/a', noSignal)).rejects.toBeInstanceOf(AssetRefused);
    expect(urls).toEqual([]);
    expect(await reader.readText('d.seq', noSignal)).toBe('hello');
    expect(urls).toEqual(['https://example.org/app/d.seq']);
  });

  it('refuses an asset over the size limit and a read that takes longer than its limit', async () => {
    const { manager } = fakeManager('x'.repeat(100));
    const small = policyAssets(manager, { ...BrowserAssetPolicy, base, maxBytes: 10 });
    await expect(small.readText('d.seq', noSignal)).rejects.toThrow('larger than the limit');
    // bytes, not characters: 4 letters of 3 bytes are over a limit of 10
    const wide = policyAssets(fakeManager('\u20ac\u20ac\u20ac\u20ac').manager, {
      ...BrowserAssetPolicy,
      base,
      maxBytes: 10,
    });
    await expect(wide.readText('d.seq', noSignal)).rejects.toThrow('larger than the limit');
    expect(utf8ByteCount('a\u00e9\u20ac\ud83d\ude00')).toBe(1 + 2 + 3 + 4);
    // a lone surrogate counts 3, as it was counted before the policy used core's count
    expect(utf8ByteCount('\ud83d')).toBe(3);
    vi.useFakeTimers();
    try {
      const slow = {
        resolve: () => Task.create('slow', () => new Promise<never>(() => {})),
      } as unknown as AssetManager;
      const reader = policyAssets(slow, { ...BrowserAssetPolicy, base, timeoutMs: 50 });
      const read = expect(reader.readText('d.seq', noSignal)).rejects.toThrow('took too long');
      await vi.advanceTimersByTimeAsync(60);
      await read;
    } finally {
      vi.useRealTimers();
    }
  });

  it('passes its choices to the manager on every read (the four options)', async () => {
    const seen: any[] = [];
    const manager = {
      resolve: (_: unknown, __: unknown, options: unknown) => {
        seen.push(options);
        return Task.create('read', async () => ({ data: 'hello', dispose: () => {} }));
      },
    } as unknown as AssetManager;
    const c = new AbortController();
    await policyAssets(manager, { ...BrowserAssetPolicy, base }).readText('d.seq', c.signal);
    expect(seen[0]).toMatchObject({ credentials: 'omit', redirect: 'error', maxBytes: BrowserAssetPolicy.maxBytes });
    expect(seen[0].signal).toBeInstanceOf(AbortSignal);
    // the composition's credentials, and no bound when the policy has none
    await policyAssets(manager, { ...HeadlessAssetPolicy, schemes: ['https:'], credentials: 'include' }).readText(
      'https://x.org/a',
      c.signal,
    );
    expect(seen[1].credentials).toBe('include');
    expect(seen[1].redirect).toBe('error');
    expect('maxBytes' in seen[1]).toBe(false);
  });

  it('the caller’s abort and the timeout reach the manager as its signal', async () => {
    let managerSignal: AbortSignal | undefined;
    const hang = {
      resolve: (_: unknown, __: unknown, options: { signal: AbortSignal }) => {
        managerSignal = options.signal;
        return Task.create('slow', () => new Promise<never>(() => {}));
      },
    } as unknown as AssetManager;
    const c = new AbortController();
    const read = expect(
      policyAssets(hang, { ...BrowserAssetPolicy, base }).readText('d.seq', c.signal),
    ).rejects.toThrow('stop');
    await Promise.resolve();
    expect(managerSignal!.aborted).toBe(false);
    c.abort(new Error('stop'));
    await read;
    expect(managerSignal!.aborted).toBe(true);

    vi.useFakeTimers();
    try {
      const timed = expect(
        policyAssets(hang, { ...BrowserAssetPolicy, base, timeoutMs: 50 }).readText('d.seq', noSignal),
      ).rejects.toThrow('took too long');
      await vi.advanceTimersByTimeAsync(60);
      await timed;
      expect(managerSignal!.aborted).toBe(true);
    } finally {
      vi.useRealTimers();
    }
  });

  it('a body over the limit that the manager stopped is a refused read', async () => {
    const full = {
      resolve: () =>
        Task.create('read', async () => {
          throw new SizeLimitExceeded(10);
        }),
    } as unknown as AssetManager;
    await expect(
      policyAssets(full, { ...BrowserAssetPolicy, base, maxBytes: 10 }).readText('d.seq', noSignal),
    ).rejects.toBeInstanceOf(AssetRefused);
  });

  it('a refused redirect is told from a failed download where the platform says, and follow is a policy option', async () => {
    const failing = (message: string) =>
      ({
        resolve: () =>
          Task.create('read', async () => {
            throw new TypeError('fetch failed', { cause: new Error(message) });
          }),
      }) as unknown as AssetManager;
    const refused = policyAssets(failing('unexpected redirect'), { ...BrowserAssetPolicy, base });
    await expect(refused.readText('d.seq', noSignal)).rejects.toBeInstanceOf(AssetRefused);
    await expect(refused.readText('d.seq', noSignal)).rejects.toThrow('a redirect is not followed');
    // as a download fails with it, and once more wrapped by a manager of the composition's own
    const wrapped = {
      resolve: () =>
        Task.create('read', async () => {
          const cause = new TypeError('fetch failed', { cause: new Error('unexpected redirect') });
          throw new Error('the read failed', { cause: new NetworkError('fetch failed', 'd.seq', { cause }) });
        }),
    } as unknown as AssetManager;
    await expect(
      policyAssets(wrapped, { ...BrowserAssetPolicy, base }).readText('d.seq', noSignal),
    ).rejects.toBeInstanceOf(AssetRefused);
    // a network failure is not a redirect
    const down = policyAssets(failing('ECONNREFUSED'), { ...BrowserAssetPolicy, base });
    await expect(down.readText('d.seq', noSignal)).rejects.toBeInstanceOf(TypeError);
    // a size error of another copy of the class is the same refusal
    const copy = {
      resolve: () =>
        Task.create('read', async () => {
          throw Object.assign(new Error('big'), { name: 'SizeLimitExceeded' });
        }),
    } as unknown as AssetManager;
    await expect(
      policyAssets(copy, { ...BrowserAssetPolicy, base }).readText('d.seq', noSignal),
    ).rejects.toBeInstanceOf(AssetRefused);
    const seen: any[] = [];
    const recording = {
      resolve: (_: unknown, __: unknown, options: unknown) => {
        seen.push(options);
        return Task.create('read', async () => ({ data: 'x', dispose: () => {} }));
      },
    } as unknown as AssetManager;
    await policyAssets(recording, { ...BrowserAssetPolicy, base, redirect: 'follow' }).readText('d.seq', noSignal);
    expect(seen[0].redirect).toBe('follow');
  });

  it('on the default manager: no redirect is followed, no credentials are sent, a long body is cut off', async () => {
    const requests: RequestInit[] = [];
    const original = globalThis.fetch;
    globalThis.fetch = (async (input: RequestInfo | URL, init: RequestInit = {}) => {
      requests.push(init);
      if (String(input).endsWith('/moved') && init.redirect === 'error') throw new TypeError('redirect');
      return new Response('x'.repeat(100), { headers: { 'Content-Length': '100' } });
    }) as typeof fetch;
    try {
      const reader = policyAssets(new DefaultAssetManager(), { ...BrowserAssetPolicy, base, maxBytes: 50 });
      await expect(reader.readText('moved', noSignal)).rejects.toThrow('redirect');
      await expect(reader.readText('d.seq', noSignal)).rejects.toThrow('larger than the limit');
      expect(requests.every((r) => r.credentials === 'omit' && r.redirect === 'error')).toBe(true);
    } finally {
      globalThis.fetch = original;
    }
  });

  it('an aborted read rejects with the signal’s reason', async () => {
    const c = new AbortController();
    const slow = { resolve: () => Task.create('slow', () => new Promise<never>(() => {})) } as unknown as AssetManager;
    const reader = policyAssets(slow, { ...BrowserAssetPolicy, base });
    const read = expect(reader.readText('d.seq', c.signal)).rejects.toThrow('stop');
    c.abort(new Error('stop'));
    await read;
  });
});

describe('classification and bounds a layer above reuses', () => {
  const p = { ...BrowserAssetPolicy, base: 'https://example.org/app/' };

  it('a location is classified after its controls are dropped: relative is the parsed result, not the raw text', () => {
    expect(checkLocation('\u0001https://x.org/a', p)).toEqual({ url: 'https://x.org/a', relative: false });
    expect(checkLocation('ht\ttps://x.org/a', p)).toEqual({ url: 'https://x.org/a', relative: false });
    expect(checkLocation('\u0001d/a.seq', p)).toEqual({ url: 'https://example.org/app/d/a.seq', relative: true });
  });

  it('bounded: past its time it refuses even when the work ignores its signal, and lets the late result go', async () => {
    const dispose = vi.fn();
    let resolve!: (v: { dispose(): void }) => void;
    const work = new Promise<{ dispose(): void }>((r) => (resolve = r));
    await expect(bounded('u', undefined, () => work, { timeoutMs: 1 })).rejects.toBeInstanceOf(AssetRefused);
    resolve({ dispose });
    await work;
    await Promise.resolve();
    expect(dispose).toHaveBeenCalledOnce();
  });

  it('bounded: an abort ends it at once though the work is deaf to it, and lets the late result go', async () => {
    const dispose = vi.fn();
    let resolve!: (v: { dispose(): void }) => void;
    const work = new Promise<{ dispose(): void }>((r) => (resolve = r));
    const stop = new AbortController();
    const read = bounded('u', stop.signal, () => work, { timeoutMs: 60_000 });
    const why = new Error('Stopped');
    stop.abort(why);
    await expect(read).rejects.toBe(why);
    resolve({ dispose });
    await work;
    await Promise.resolve();
    expect(dispose).toHaveBeenCalledOnce();
  });

  it('bounded: an abort in the turn its result came does not let the result go', async () => {
    const dispose = vi.fn();
    const stop = new AbortController();
    const read = bounded('u', stop.signal, async () => ({ dispose }));
    void read.then(() => stop.abort());
    expect(await read).toEqual({ dispose });
    await Promise.resolve();
    expect(dispose).not.toHaveBeenCalled();
  });

  it('bounded: work that throws at once leaves no timer to reject later, heard by nobody', async () => {
    vi.useFakeTimers();
    try {
      const work = () => {
        throw new Error('no such reader');
      };
      await expect(bounded('u', undefined, work, { timeoutMs: 60_000 })).rejects.toThrow('no such reader');
      expect(vi.getTimerCount()).toBe(0);
    } finally {
      vi.useRealTimers();
    }
  });

  it('bounded: a size limit maps to the given refusal', async () => {
    const refuse = (why: string) => new Error(`coded: ${why}`);
    await expect(
      bounded(
        'u',
        undefined,
        async () => {
          throw new SizeLimitExceeded(5, 'u');
        },
        { refuse },
      ),
    ).rejects.toThrow('coded: larger than the limit');
  });
});
