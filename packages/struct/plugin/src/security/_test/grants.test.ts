/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { StateObject, type StateObjectCell } from '@molstar/core/state';
import { Task } from '@molstar/core/task';
import { Asset, type AssetManager, DefaultAssetManager } from '@molstar/core/util/assets';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { policyAssetManager, type Reader } from '../assets.js';
import { ReadGrants } from '../grants.js';
import { appSecurityDefaults, type HostSecurityDefaults, readPolicy, type ReadScope } from '../policy.js';

// What a cell may read again outside any run (security.md › Reads again): what it was let read, as whom, no more.

const A = 'https://a.test/x.cif';
const B = 'https://b.test/x.cif';
const Private = 'https://127.0.0.1/x.cif';
const app = appSecurityDefaults();
/** A file reads no host unless it is asked for. */
const asking: HostSecurityDefaults = { ...app, file: { ...app.file, hosts: [], unknownHosts: 'refuse' } };

function make(defaults = asking) {
  const seen: { url: string; options: AssetManager.ResolveOptions }[] = [];
  const inner = {
    has: () => false,
    resolve: (asset: Asset.Url, _: unknown, options: AssetManager.ResolveOptions) => {
      seen.push({ url: asset.url, options });
      return Task.create('read', async () => ({ data: 'x', dispose() {} }));
    },
  } as unknown as AssetManager;
  const grants = new ReadGrants();
  const at: { scope?: ReadScope; params?: object } = {};
  const manager = policyAssetManager(inner, readPolicy(defaults), {
    scope: () => at.scope,
    grants: { of: grants, reader: () => at.params && ({ transform: { params: at.params } } as Reader) },
  });
  /** `params`' cell reads `url`: in a run of `scope`, or in none. */
  const read = (params: object | undefined, url: string | Asset.Url, scope?: ReadScope) => {
    at.params = params;
    at.scope = scope;
    return manager
      .resolve(typeof url === 'string' ? Asset.Url(url) : url, 'string')
      .run()
      .then(
        () => 'read',
        (e) => String(e.code),
      );
  };
  return { read, seen, grants, manager };
}
const person: ReadScope = { origin: 'person' };
const Refused = 'struct.security.location-refused';

describe('a cell read again outside a run', () => {
  it('reads what a run let it read, as that run, and nothing without a record', async () => {
    const { read } = make();
    const params = {};
    expect(await read(params, A)).not.toBe('read');
    expect(await read(params, A, person)).toBe('read');
    expect(await read(params, A)).toBe('read');
    expect(await read({}, A)).not.toBe('read');
    expect(await read(undefined, A)).not.toBe('read');
  });

  it('another address is not granted: a manifest’s, an attached file’s, params changed in place', async () => {
    const { read } = make();
    const params = { url: A };
    await read(params, A, person);
    params.url = Private;
    expect(await read(params, params.url)).toBe(Refused);
    expect(await read(params, B)).not.toBe('read');
    // nor the same one with a body or a header
    expect(await read(params, Asset.Url(A, { body: '{}' }))).not.toBe('read');
    expect(await read(params, Asset.Url(A, { headers: { 'X-A': '1' } }))).not.toBe('read');
  });

  it('a run is judged by itself: a file that names a granted address, under the same params too', async () => {
    const { read } = make();
    const params = {};
    await read(params, Private, person);
    expect(await read(params, Private, { origin: 'file' })).toBe(Refused);
    expect(await read({ ...params }, Private, { origin: 'file' })).toBe(Refused);
    // and leaves the record as it was
    expect(await read(params, Private)).toBe('read');
  });

  it('the first scope counts: a person’s later run gives a file’s cell nothing', async () => {
    const { read } = make();
    const params = {};
    const hosts = new Set(['a.test']);
    expect(await read(params, A, { origin: 'file', allowedHosts: hosts })).toBe('read');
    await read(params, A, person);
    hosts.delete('a.test');
    expect(await read(params, A)).not.toBe('read');
  });

  it('a host taken from the scope since is refused, one added since is not granted', async () => {
    const { read, grants } = make();
    const params = {};
    const hosts = new Set(['a.test']);
    await read(params, A, { origin: 'file', allowedHosts: hosts });
    expect(await read(params, A)).toBe('read');
    hosts.add('b.test');
    expect([...grants.scopeOf(params, Asset.Url(A))!.allowedHosts!]).toEqual(['a.test']);
    hosts.delete('a.test');
    expect(await read(params, A)).not.toBe('read');
  });

  it('a redirect is followed only where the one who asked could follow it', async () => {
    const { read, seen } = make();
    const own = {};
    const files = {};
    await read(own, A, person);
    await read(files, A, { origin: 'file', allowedHosts: new Set(['a.test']) });
    seen.length = 0;
    await read(own, A);
    await read(files, A);
    expect(seen.map((s) => s.options.redirect)).toEqual(['follow', 'error']);
  });

  it('new params over the object that stayed take its record; over a new one, nothing', async () => {
    const { read, grants } = make();
    const cell = (params: object, obj: object) =>
      grants.evaluated({ status: 'ok', obj, transform: { params } } as unknown as StateObjectCell);
    const first = { label: 'a' };
    const made = {};
    await read(first, A, person);
    cell(first, made);
    const renamed = { label: 'b' };
    cell(renamed, made);
    expect(await read(renamed, A)).toBe('read');
    expect(await read(renamed, B)).not.toBe('read');
    const parsed = { label: 'b' };
    cell(parsed, {});
    expect(await read(parsed, A)).not.toBe('read');
  });

  it('two cells whose read may fail share the object that says so, and no grant', async () => {
    const { read, grants } = make();
    const failed = (params: object) =>
      grants.evaluated({ status: 'ok', obj: StateObject.Null, transform: { params } } as unknown as StateObjectCell);
    const own = {};
    await read(own, Private, person);
    failed(own);
    const theirs = {};
    failed(theirs);
    expect(await read(theirs, Private)).toBe(Refused);
  });

  it('in a document’s writing, a cell that is not as it says reads by its own grants, never the run’s', async () => {
    const { read, manager } = make();
    const said = {};
    const theirs = {};
    const seen = await manager.whileSaid(
      (c) => c.transform.params === said,
      async () => [await read(said, Private, person), await read(theirs, Private, person)],
    );
    expect(seen).toEqual(['read', Refused]);
    // and leaves no grant
    expect(await read(theirs, Private)).toBe(Refused);
    expect(await read(theirs, Private, person)).toBe('read');
  });
});

describe('what ends a read', () => {
  afterEach(() => vi.unstubAllGlobals());

  it('one of two who wait for a download stops: the other gets it', async () => {
    let served = 0;
    vi.stubGlobal('fetch', (_: string, init: RequestInit) => {
      served++;
      return new Promise((resolve, reject) => {
        init.signal!.addEventListener('abort', () => reject(new Error('stopped')));
        setTimeout(() => resolve(new Response('data')), 20);
      });
    });
    const runs = [new AbortController(), new AbortController()];
    let now = 0;
    const manager = policyAssetManager(new DefaultAssetManager(), readPolicy(app), {
      scope: () => person,
      signals: () => [runs[now].signal],
    });
    const read = (i: number) => {
      now = i;
      return manager.resolve(Asset.Url(A), 'string').run();
    };
    // the one that downloads stops, then the one that waits
    for (const stopped of [0, 1]) {
      runs[0] = new AbortController();
      runs[1] = new AbortController();
      const reads = [read(0), read(1)];
      const stop = expect(reads[stopped]).rejects.toMatchObject({ isAborted: true });
      runs[stopped].abort(new Error('Stop'));
      await stop;
      const got = await reads[1 - stopped];
      expect(got.data).toBe('data');
      got.dispose();
    }
    expect(served).toBeLessThanOrEqual(3);
  });
});
