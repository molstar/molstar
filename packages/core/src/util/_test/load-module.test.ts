/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { GoneModuleError, loadModule, PerhapsGoneModuleError } from '../load-module.js';

const Url = 'https://example.org/app/chunks/panel-AB12.js';
const Chrome = `Failed to fetch dynamically imported module: ${Url}`;
const Firefox = `error loading dynamically imported module: ${Url}`;
const Safari = 'Importing a module script failed.';

const answers = (status: number, type = 'text/html') =>
  vi.fn(async (_url: string, _init?: RequestInit) => new Response(null, { status, headers: { 'content-type': type } }));
const failed = async (message: string, fetch: (...args: any[]) => Promise<Response>) => {
  vi.stubGlobal('fetch', fetch);
  return loadModule(() => Promise.reject(new TypeError(message))).catch((e: unknown) => e);
};

describe('a lazy module that did not come', () => {
  afterEach(() => vi.unstubAllGlobals());

  it('is gone where the server has none of its name, and says to reload', async () => {
    for (const message of [Chrome, Firefox]) {
      const fetch = answers(404);
      const e = await failed(message, fetch);
      expect(e).toBeInstanceOf(GoneModuleError);
      expect((e as Error).message).toBe('the page was updated since it was opened; reload it');
      expect(((e as Error).cause as Error).message).toBe(message);
      expect(fetch.mock.calls[0][0]).toBe(Url);
    }
    // a server that answers a page for whatever it has not
    expect(await failed(Chrome, answers(200))).toBeInstanceOf(GoneModuleError);
  });

  it('is a failure like another where the network failed, the server is ill, or it is there after all', async () => {
    const offline = () => Promise.reject(new TypeError('Failed to fetch'));
    for (const fetch of [offline, answers(503), answers(200, 'text/javascript')])
      expect(((await failed(Chrome, fetch)) as Error).message).toBe(Chrome);
  });

  it('with no address in the message (Safari) is perhaps gone where the page itself still answers', async () => {
    vi.stubGlobal('location', { href: 'https://example.org/app/' });
    const e = await failed(Safari, answers(200));
    expect(e).toBeInstanceOf(PerhapsGoneModuleError);
    expect((e as Error).message).toBe(Safari);
    expect(((await failed(Safari, () => Promise.reject(new Error('offline')))) as Error).message).toBe(Safari);
  });

  it('is perhaps gone where the server does not tell, or another origin lets no page ask', async () => {
    for (const status of [403, 405])
      expect(await failed(Chrome, answers(status))).toBeInstanceOf(PerhapsGoneModuleError);
    const refused = () => Promise.reject(new TypeError('Failed to fetch'));
    vi.stubGlobal('location', { href: 'https://host.example/page' });
    expect(await failed(Chrome, refused)).toBeInstanceOf(PerhapsGoneModuleError);
    // without a network there is nothing to reload; of the page's own origin the network failed
    vi.stubGlobal('navigator', { onLine: false });
    expect(((await failed(Chrome, refused)) as Error).message).toBe(Chrome);
    vi.unstubAllGlobals();
    vi.stubGlobal('location', { href: 'https://example.org/app/' });
    expect(await failed(Chrome, refused)).not.toBeInstanceOf(PerhapsGoneModuleError);
  });

  it('asks nothing for an error of the module itself, nor for one that came', async () => {
    const fetch = answers(404);
    expect(((await failed('x is not a function', fetch)) as Error).message).toBe('x is not a function');
    expect(await loadModule(async () => 1)).toBe(1);
    expect(fetch).not.toHaveBeenCalled();
  });
});
