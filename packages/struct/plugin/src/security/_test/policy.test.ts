/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Asset, type AssetManager } from '@molstar/core/util/assets';
import { Task } from '@molstar/core/task';
import { describe, expect, it, vi } from 'vitest';
import { policyAssetManager, policyReader } from '../assets.js';
import { readOriginOf } from '../codes.js';
import {
  appSecurityDefaults,
  checkRedirect,
  embeddedSecurityDefaults,
  isPrivateNetwork,
  judgeRead,
  nodeSecurityDefaults,
  type ReadScope,
  readPolicy,
  testSecurityDefaults,
} from '../policy.js';

/** A manager that serves every URL from memory and records what it was asked: never the network. */
function memoryManager(bodies: Record<string, string> = {}) {
  const calls: { url: string; options: AssetManager.ResolveOptions }[] = [];
  const manager = {
    assets: [],
    tryFindUrl: () => undefined,
    tryFindFilename: () => undefined,
    set: () => {},
    get: () => undefined,
    delete: () => false,
    has: () => false,
    release: () => {},
    clearTag: () => {},
    clear: () => {},
    dispose: () => {},
    resolve(asset: Asset, type: string, store?: boolean | AssetManager.ResolveOptions) {
      return Task.create('read', async () => {
        const url = Asset.isUrl(asset) ? asset.url : asset.name;
        calls.push({ url, options: typeof store === 'object' ? store : {} });
        const text = bodies[url] ?? 'data';
        return { data: type === 'string' ? text : new TextEncoder().encode(text), dispose: () => {} } as any;
      });
    },
  } as unknown as AssetManager;
  return { manager, calls };
}

const app = appSecurityDefaults();

describe('F-SEC-1: every read has an origin', () => {
  it('a read with no scope is judged as file, the strictest; script reads as person', () => {
    expect(readOriginOf(undefined)).toBe('file');
    expect(readOriginOf('script')).toBe('person');
    expect(readOriginOf('url')).toBe('url');
  });

  it('a location a file names is judged as the file, not as the person who opened it (EC-281)', () => {
    expect(
      judgeRead('http://192.168.0.1/x.cif', 'person', { ...app, person: { ...app.person, schemes: ['http:'] } }),
    ).toMatchObject({ allowed: true });
    const j = judgeRead('https://192.168.0.1/x.cif', 'file', app);
    expect(j).toMatchObject({ allowed: false, code: 'struct.security.location-refused' });
  });
});

describe('F-SEC-1: the app defaults', () => {
  it('any public host for every origin over https', () => {
    for (const origin of ['person', 'host', 'url', 'file', 'link'] as const)
      expect(judgeRead('https://files.rcsb.org/download/1cbs.cif', origin, app)).toMatchObject({
        allowed: true,
        credentials: 'omit',
      });
  });

  it('EC-281: private network refused for url, file and link, allowed for person and host', () => {
    for (const loc of ['https://localhost/a', 'https://127.0.0.1/a', 'https://10.0.0.2/a', 'https://[::1]/a']) {
      for (const origin of ['url', 'file', 'link'] as const)
        expect(judgeRead(loc, origin, app)).toMatchObject({ allowed: false, code: 'struct.security.location-refused' });
      for (const origin of ['person', 'host'] as const) expect(judgeRead(loc, origin, app).allowed).toBe(true);
    }
  });

  it('EC-281: file: and http: are refused in the app', () => {
    expect(judgeRead('file:///etc/passwd', 'file', app)).toMatchObject({ allowed: false });
    expect(judgeRead('file:///etc/passwd', 'person', app)).toMatchObject({ allowed: false });
    expect(judgeRead('http://example.org/a', 'file', app)).toMatchObject({ allowed: false });
  });

  it('EC-288: a location with credentials is refused with credentials-refused', () => {
    expect(judgeRead('https://user:pass@example.org/a', 'person', app)).toMatchObject({
      allowed: false,
      code: 'struct.security.credentials-refused',
    });
  });

  it('relative locations resolve under the page and stay in its folder', () => {
    const ctx = { base: 'https://viewer.example.org/app/' };
    expect(judgeRead('data/1cbs.cif', 'file', app, ctx)).toMatchObject({
      allowed: true,
      url: 'https://viewer.example.org/app/data/1cbs.cif',
    });
    expect(judgeRead('../secret', 'file', app, ctx)).toMatchObject({ allowed: false });
    expect(judgeRead('//evil.example/x', 'file', app, ctx)).toMatchObject({ allowed: false });
    expect(judgeRead('data/1cbs.cif', 'file', app)).toMatchObject({ allowed: false });
  });

  describe("the page's own server (plugin › Security › Policy, The page's own)", () => {
    const at = (page: string) => ({ page: () => page });
    const ctx = at('http://lab.example.org:8080/view/index.html');
    const judge = (location: string, origin: Parameters<typeof judgeRead>[1], context = ctx) =>
      judgeRead(location, origin, embeddedSecurityDefaults(), context);
    const reads = (location: string, origin: Parameters<typeof judgeRead>[1], context = ctx) => {
      const j = judge(location, origin, context);
      return j.allowed ? j.url : j.code;
    };
    const refused = 'struct.security.location-refused';

    it('the person and the host read all of it, over http: too, as the relative location it equals', () => {
      for (const origin of ['person', 'host'] as const) {
        expect(reads('x.cif', origin)).toBe('http://lab.example.org:8080/view/x.cif');
        expect(reads('/files/x.cif?v=2', origin)).toBe('http://lab.example.org:8080/files/x.cif?v=2');
        expect(reads('../files/x.cif', origin)).toBe('http://lab.example.org:8080/files/x.cif');
        expect(reads('http://lab.example.org:8080/files/x.cif', origin)).toBe(
          'http://lab.example.org:8080/files/x.cif',
        );
      }
      // the address is the page's now
      let page = 'http://lab.example.org/a/';
      const moving = { page: () => page };
      expect(reads('x.cif', 'host', moving)).toBe('http://lab.example.org/a/x.cif');
      page = 'http://lab.example.org/b/';
      expect(reads('x.cif', 'host', moving)).toBe('http://lab.example.org/b/x.cif');
    });

    it("a link, the page's markup and a scene file read the page's folder only", () => {
      for (const origin of ['url', 'link', 'file'] as const) {
        expect(reads('data/x.cif', origin)).toBe('http://lab.example.org:8080/view/data/x.cif');
        expect(reads('http://lab.example.org:8080/view/data/x.cif', origin)).toBe(
          'http://lab.example.org:8080/view/data/x.cif',
        );
        for (const outside of ['/files/x.cif', '../files/x.cif', 'http://lab.example.org:8080/files/x.cif'])
          expect(reads(outside, origin)).toBe(refused);
      }
    });

    it('nothing else gains: another host, port or scheme, //host, credentials, a redirect, a file served by a private host', () => {
      for (const origin of ['person', 'host', 'url', 'link', 'file'] as const) {
        for (const other of [
          // (what the host names itself is read)
          ...(origin === 'host'
            ? []
            : [
                'http://other.example.org/x.cif',
                'http://lab.example.org/view/x.cif',
                'http://lab.example.org:8081/view/x.cif',
                '//other.example.org/x.cif',
                'http://lab.example.org:8080//other.example.org/x.cif',
              ]),
          'ftp://lab.example.org:8080/view/x.cif',
          'file:///view/x.cif',
        ])
          expect(judge(other, origin).allowed, `${origin} ${other}`).toBe(false);
        expect(judge('http://me:pw@lab.example.org:8080/view/x.cif', origin).allowed).toBe(false);
        expect(
          checkRedirect('http://lab.example.org:8080/view/x.cif', origin, embeddedSecurityDefaults(), ctx).allowed,
        ).toBe(origin === 'host');
      }
      // a scene file on a private host names its neighbours by its own address: no page's
      expect(judge('https://192.168.0.7/scene/x.cif', 'file').allowed).toBe(false);
    });

    it("a folder the host names is the page's own too: under it only, on its host and port, no hop", () => {
      const more = { ...at('http://localhost:8080/lesson/1'), folders: ['http://localhost:8080/data/story.mvsj'] };
      expect(reads('http://localhost:8080/data/a.cif', 'file')).toBe(refused);
      expect(reads('http://localhost:8080/data/a.cif', 'file', more)).toBe('http://localhost:8080/data/a.cif');
      expect(reads('http://localhost:8080/data/sub/a.cif?x=1', 'file', more)).toBe(
        'http://localhost:8080/data/sub/a.cif?x=1',
      );
      // as the parser reads it: `..` within it, an encoded dot, the host's case; nothing sent with it
      expect(reads('HTTP://LOCALHOST:8080/data/x/%2e%2e/a.cif', 'file', more)).toBe('http://localhost:8080/data/a.cif');
      expect(judge('http://localhost:8080/data/a.cif', 'file', more)).toMatchObject({ credentials: 'omit' });
      // the page's as before, and a relative location is the page's
      expect(reads('a.cif', 'file', more)).toBe('http://localhost:8080/lesson/a.cif');
      for (const other of [
        'http://localhost:8080/a.cif',
        'http://localhost:8080/data/../a.cif',
        'http://localhost:8080/data2/a.cif',
        'http://localhost:8080/data',
        'http://localhost:8080/data/%2e%2e/a.cif',
        'http://localhost:8080/data/..%2fa.cif',
        'http://localhost:8080/data/..%5ca.cif',
        'http://localhost:8080/data/../secret?x=/data/',
        'http://localhost:8080//data/a.cif',
        'http://localhost.:8080/data/a.cif',
        'http://127.0.0.1:8080/data/a.cif',
        'http://localhost:8081/data/a.cif',
        'http://me:pw@localhost:8080/data/a.cif',
        'https://localhost:8080/data/a.cif',
      ])
        expect(judge(other, 'file', more).allowed, other).toBe(false);
      expect(checkRedirect('http://localhost:8080/data/a.cif', 'file', embeddedSecurityDefaults(), more).allowed).toBe(
        false,
      );
      // what is no folder of a server gives nothing
      for (const folder of ['', '/data/', 'file:///data/', 'data:,x', 'blob:null/x', 'http://', 'nonsense'])
        for (const location of ['http://localhost:8080/data/a.cif', 'file:///data/a.cif', 'blob:null/y'])
          expect(judge(location, 'file', { ...more, folders: [folder] }).allowed, `${folder} ${location}`).toBe(false);
    });

    it('what was read before still is: a public https page beyond its folder; a base given is as it was', () => {
      const page = at('https://viewer.example.org/app/');
      expect(judgeRead('https://viewer.example.org/files/x.cif', 'file', app, page).allowed).toBe(true);
      const base = { base: 'http://lab.example.org/app/', page: () => 'http://lab.example.org/app/' };
      expect(judge('../x.cif', 'host', base as never).allowed).toBe(false);
      expect(judge('http://lab.example.org/app/x.cif', 'person', base as never).allowed).toBe(false);
    });
  });

  it("the host's own word is read: a blob: of its page, http:; nobody else's, and not in Node", () => {
    const blob = 'blob:https://viewer.example.org/0f0c';
    for (const location of [blob, 'http://images.example.org/bg.png'])
      for (const defaults of [appSecurityDefaults(), embeddedSecurityDefaults({ hosts: ['a.example.org'] })]) {
        expect(judgeRead(location, 'host', defaults).allowed).toBe(true);
        for (const origin of ['person', 'url', 'link', 'file'] as const)
          expect(judgeRead(location, origin, defaults).allowed, `${origin} ${location}`).toBe(false);
        expect(judgeRead(location, 'host', nodeSecurityDefaults({ hosts: ['images.example.org'] })).allowed).toBe(
          false,
        );
      }
  });

  it('data: locations are bounded by dataUrlMaxBytes; blob: only for blobs the plugin made', () => {
    const small = `data:text/plain;base64,${'A'.repeat(16)}`;
    expect(judgeRead(small, 'file', app, { dataUrlMaxBytes: 12 }).allowed).toBe(true);
    expect(judgeRead(small, 'file', app, { dataUrlMaxBytes: 11 })).toMatchObject({
      code: 'struct.security.bound-exceeded',
    });
    const blob = 'blob:https://viewer.example.org/0f0c';
    expect(judgeRead(blob, 'person', app).allowed).toBe(false);
    expect(judgeRead(blob, 'person', app, {}, { blobs: new Set([blob]) }).allowed).toBe(true);
  });

  it('the IPv4 spellings the URL parser normalizes are caught (0x7f.1, a decimal address)', () => {
    expect(isPrivateNetwork(new URL('https://0x7f.1/'))).toBe(true);
    expect(isPrivateNetwork(new URL('https://2130706433/'))).toBe(true);
    expect(isPrivateNetwork(new URL('https://[::ffff:192.168.0.1]/'))).toBe(true);
    expect(isPrivateNetwork(new URL('https://[fd00::1]/'))).toBe(true);
    expect(isPrivateNetwork(new URL('https://[fe80::1]/'))).toBe(true);
    expect(isPrivateNetwork(new URL('https://printer.local/'))).toBe(true);
    expect(isPrivateNetwork(new URL('https://172.32.0.1/'))).toBe(false);
    expect(isPrivateNetwork(new URL('https://[2001:db8::1]/'))).toBe(false);
    expect(isPrivateNetwork(new URL('https://www.ebi.ac.uk/'))).toBe(false);
  });

  it('private names, by name only (never resolved): a single label, .internal, .home.arpa, .lan', () => {
    for (const host of ['intranet', 'printer.', 'db.internal', 'nas.home.arpa', 'router.lan', 'x.y.LAN'])
      expect(isPrivateNetwork(new URL(`https://${host}/`)), host).toBe(true);
    for (const host of ['www.ebi.ac.uk', 'lan.example.org', 'internal.example.org', 'home.arpa.example.org'])
      expect(isPrivateNetwork(new URL(`https://${host}/`)), host).toBe(false);
    expect(judgeRead('https://intranet/x.cif', 'file', appSecurityDefaults()).allowed).toBe(false);
  });
});

describe('F-SEC-1: the embedded and Node defaults', () => {
  it('the browser defaults, app and embedded, read any public host for every origin; the private network from person and host only', () => {
    const origins = ['person', 'host', 'url', 'file', 'link'] as const;
    // in a page (a `document`): outside one, an embedding with no list keeps none (Node)
    vi.stubGlobal('document', {});
    const embeddedInPage = embeddedSecurityDefaults();
    vi.unstubAllGlobals();
    for (const [name, d] of [
      ['app', appSecurityDefaults()],
      ['embedded', embeddedInPage],
    ] as const) {
      for (const o of origins) {
        expect(
          judgeRead('https://www.ebi.ac.uk/pdbe/densities/x-ray/1tqn/cell?detail=3', o, d).allowed,
          `${name} ${o}`,
        ).toBe(true);
        expect(d[o].credentials, `${name} ${o}`).toBe('omit');
        const local = judgeRead('https://192.168.0.1/x.cif', o, d).allowed;
        expect(local, `${name} ${o} private`).toBe(o === 'person' || o === 'host');
      }
    }
    // the bounds kept: the app's 1 GB and 10 min, an embedding's 512 MB and 5 min
    expect(appSecurityDefaults().file).toMatchObject({ maxBytes: 1024 ** 3, timeoutMs: 600_000 });
    expect(embeddedSecurityDefaults().file).toMatchObject({ maxBytes: 512 * 1024 ** 2, timeoutMs: 300_000 });
    // Node stays strict: nothing over the network unless listed
    for (const o of origins)
      expect(judgeRead('https://www.ebi.ac.uk/x.cif', o, nodeSecurityDefaults()).allowed).toBe(false);
  });

  it('outside a page, an embedding given no list or page keeps none for url, file and link (request forgery)', () => {
    const d = embeddedSecurityDefaults();
    for (const o of ['url', 'file', 'link'] as const)
      expect(judgeRead('https://www.ebi.ac.uk/x.cif', o, d).allowed, o).toBe(false);
    expect(judgeRead('https://www.ebi.ac.uk/x.cif', 'person', d).allowed).toBe(true);
  });

  it('an embedding that wants a list: url, file and link origins read it (or the page host) only; nothing asked', () => {
    const listed = embeddedSecurityDefaults({ hosts: ['files.rcsb.org'] });
    expect(judgeRead('https://files.rcsb.org/1cbs.cif', 'url', listed).allowed).toBe(true);
    expect(judgeRead('https://www.ebi.ac.uk/1cbs.cif', 'url', listed).allowed).toBe(false);
    expect(judgeRead('https://www.ebi.ac.uk/1cbs.cif', 'person', listed).allowed).toBe(true);
    const d = embeddedSecurityDefaults({ page: 'https://lab.example.org/page.html' });
    expect(judgeRead('https://lab.example.org/1cbs.cif', 'file', d).allowed).toBe(true);
    expect(judgeRead('https://files.rcsb.org/1cbs.cif', 'file', d)).toMatchObject({
      code: 'struct.security.location-refused',
    });
    expect(judgeRead('https://files.rcsb.org/1cbs.cif', 'host', d).allowed).toBe(true);
    expect(d.file.maxBytes).toBe(512 * 1024 * 1024);
  });

  it('Node: files under the root and the listed hosts only (no server-side request forgery)', () => {
    const d = nodeSecurityDefaults({ hosts: ['files.rcsb.org'] });
    const ctx = { root: '/srv/data' };
    expect(judgeRead('file:///srv/data/1cbs.cif', 'file', d, ctx).allowed).toBe(true);
    expect(judgeRead('1cbs.cif', 'file', d, ctx)).toMatchObject({ allowed: true, url: 'file:///srv/data/1cbs.cif' });
    expect(judgeRead('file:///etc/passwd', 'file', d, ctx)).toMatchObject({ allowed: false });
    expect(judgeRead('https://files.rcsb.org/1cbs.cif', 'host', d, ctx).allowed).toBe(true);
    expect(judgeRead('https://example.org/1cbs.cif', 'host', d, ctx).allowed).toBe(false);
    expect(judgeRead('https://files.rcsb.org/1cbs.cif', 'file', d, ctx)).toMatchObject({ redirect: 'error' });
  });

  it('Node: a listed private host is read; an unlisted one is not', () => {
    const d = nodeSecurityDefaults({ hosts: ['10.0.0.5'] });
    expect(judgeRead('https://10.0.0.5/a', 'file', d).allowed).toBe(true);
    expect(judgeRead('https://10.0.0.6/a', 'file', d).allowed).toBe(false);
  });

  it('tests: fixture: reads; a public host only when the test names it; private and file: refused', () => {
    const t = testSecurityDefaults();
    expect(judgeRead('fixture:1cbs.bcif', 'file', t).allowed).toBe(true);
    expect(judgeRead('https://files.rcsb.org/1cbs.cif', 'host', t).allowed).toBe(false);
    const named = testSecurityDefaults({ hosts: ['files.rcsb.org'] });
    expect(judgeRead('https://files.rcsb.org/1cbs.cif', 'host', named)).toMatchObject({
      allowed: true,
      redirect: 'error',
    });
    expect(judgeRead('https://127.0.0.1/a', 'file', t).allowed).toBe(false);
    expect(judgeRead('file:///etc/passwd', 'host', t).allowed).toBe(false);
  });
});

describe('F-SEC-2: unknown hosts of a file', () => {
  const listed = { ...app, file: { ...app.file, hosts: ['files.rcsb.org'] } };

  it('EC-282: a file naming a host outside the list asks (host-unconfirmed, naming the host)', () => {
    expect(judgeRead('https://files.example.org/a.map', 'file', listed)).toEqual({
      allowed: false,
      code: 'struct.security.host-unconfirmed',
      reason: 'the host files.example.org is not confirmed',
      host: 'files.example.org',
    });
  });

  it('EC-282: once the person allows the host for this open, its reads pass', () => {
    const j = judgeRead(
      'https://files.example.org/a.map',
      'file',
      listed,
      {},
      {
        allowedHosts: new Set(['files.example.org']),
      },
    );
    expect(j.allowed).toBe(true);
  });

  it('EC-282: refuse and allow as configured', () => {
    const refuse = { ...listed, file: { ...listed.file, unknownHosts: 'refuse' as const } };
    const allow = { ...listed, file: { ...listed.file, unknownHosts: 'allow' as const } };
    expect(judgeRead('https://files.example.org/a', 'file', refuse)).toMatchObject({
      code: 'struct.security.location-refused',
    });
    expect(judgeRead('https://files.example.org/a', 'file', allow).allowed).toBe(true);
  });
});

describe('F-SEC-1: redirects', () => {
  it('EC-283: a redirect is judged again as a new read by the same origin', () => {
    expect(checkRedirect('https://files.rcsb.org/b', 'file', app).allowed).toBe(true);
    expect(checkRedirect('https://192.168.0.1/b', 'file', app)).toMatchObject({
      allowed: false,
      code: 'struct.security.redirect-refused',
    });
    expect(checkRedirect('file:///etc/passwd', 'file', app)).toMatchObject({
      code: 'struct.security.redirect-refused',
    });
  });

  it('EC-283: the manager follows redirects only where no hop could reach what the policy refuses', () => {
    expect(judgeRead('https://files.rcsb.org/a', 'person', app)).toMatchObject({ redirect: 'follow' });
    expect(judgeRead('https://files.rcsb.org/a', 'file', app)).toMatchObject({ redirect: 'error' });
  });
});

describe('F-SEC-1: the policy-checking manager', () => {
  it('check answers before a press without reading', () => {
    const { manager, calls } = memoryManager();
    const assets = policyAssetManager(manager, readPolicy(app));
    expect(assets.check('https://files.rcsb.org/a', 'file')).toEqual({ allowed: true });
    expect(assets.check('https://localhost/a', 'link')).toMatchObject({
      allowed: false,
      code: 'struct.security.location-refused',
    });
    expect(calls).toHaveLength(0);
  });

  it('the engine resolve is judged by the runner scope; none is file', async () => {
    const { manager, calls } = memoryManager();
    let scope: ReadScope | undefined;
    const refused: string[] = [];
    const assets = policyAssetManager(manager, readPolicy(app), {
      scope: () => scope,
      onRefused: (r) => refused.push(r.code),
    });
    const loc = Asset.Url('https://127.0.0.1/1cbs.cif');
    await expect(assets.resolve(loc, 'string').run()).rejects.toMatchObject({
      code: 'struct.security.location-refused',
    });
    scope = { origin: 'person' };
    const w = await assets.resolve(loc, 'string').run();
    expect(w.data).toBe('data');
    expect(calls).toHaveLength(1);
    expect(refused).toEqual(['struct.security.location-refused']);
  });

  it('a refusal names the location redacted; the whole location is its detail', async () => {
    const { manager } = memoryManager();
    const assets = policyAssetManager(manager, readPolicy(app));
    const loc = 'https://localhost/a?token=secret#x';
    const e = await assets
      .resolve(Asset.Url(loc), 'string')
      .run()
      .catch((x) => x);
    expect(e.message).toMatch(/^https:\/\/localhost\/a\?…: localhost is on the private network \(allowed by listing/);
    expect(e.message).not.toContain('secret');
    expect(e.detail).toBe(loc);
  });

  it('the inner manager is told the credentials, redirect rule and size of the grant', async () => {
    const { manager, calls } = memoryManager();
    const assets = policyAssetManager(manager, readPolicy(app));
    await assets
      .forScope({ origin: 'file' })
      .resolve(Asset.Url('https://files.rcsb.org/a'), 'string', {
        credentials: 'include',
        maxBytes: 2 * 1024 ** 3,
      })
      .run();
    expect(calls[0].options).toMatchObject({ credentials: 'omit', redirect: 'error', maxBytes: 1024 ** 3 });
    // what a document names is not told whose page reads it; a read of the person's or the host's is the browser's own
    expect(calls[0].options).toMatchObject({ referrerPolicy: 'no-referrer' });
    await assets.forScope({ origin: 'person' }).resolve(Asset.Url('https://files.rcsb.org/b'), 'string').run();
    expect(calls[1].options).not.toHaveProperty('referrerPolicy');
  });

  it('files the person picked pass unjudged', async () => {
    const { manager, calls } = memoryManager();
    const assets = policyAssetManager(manager, readPolicy(testSecurityDefaults()));
    const file = { kind: 'file', id: 'x', name: 'a.cif' } as Asset.File;
    await assets.resolve(file, 'string').run();
    expect(calls).toEqual([{ url: 'a.cif', options: {} }]);
  });

  it('a read past its time rejects bound-exceeded', async () => {
    const never = {
      ...memoryManager().manager,
      resolve: () => Task.create('read', () => new Promise(() => {})),
    } as unknown as AssetManager;
    const d = { ...app, host: { ...app.host, timeoutMs: 5 } };
    const assets = policyAssetManager(never, readPolicy(d), { scope: () => ({ origin: 'host' }) });
    await expect(assets.resolve(Asset.Url('https://files.rcsb.org/a'), 'string').run()).rejects.toMatchObject({
      code: 'struct.security.bound-exceeded',
    });
  });

  it('what a read stopped at is kept for its URL until the next read of it: a 404 or a success clears it', async () => {
    const outcomes: ('too-big' | 'missing' | 'ok')[] = ['too-big', 'missing', 'too-big', 'ok'];
    const manager = {
      ...memoryManager().manager,
      resolve: () =>
        Task.create('read', async () => {
          const o = outcomes.shift();
          if (o === 'too-big') throw Object.assign(new Error('too big'), { name: 'SizeLimitExceeded' });
          if (o === 'missing') throw new Error('404');
          return { data: 'data', dispose: () => {} } as any;
        }),
    } as unknown as AssetManager;
    const assets = policyAssetManager(manager, readPolicy(app), { scope: () => ({ origin: 'person' }) });
    const url = 'https://files.rcsb.org/a?x=1';
    const read = () => assets.resolve(Asset.Url(url), 'string').run();
    await expect(read()).rejects.toMatchObject({ code: 'struct.security.bound-exceeded' });
    expect(assets.refusalOf(url)?.message).toMatch(/larger than the .* this viewer reads/);
    // another failure of the same URL: the old reason is gone
    await expect(read()).rejects.toThrow('404');
    expect(assets.refusalOf(url)).toBeUndefined();
    await expect(read()).rejects.toMatchObject({ code: 'struct.security.bound-exceeded' });
    expect(assets.refusalOf(url)).toBeDefined();
    // a success clears it; the lookup is by the URL as the parser writes it
    expect(assets.refusalOf('https://FILES.rcsb.org/a?x=1')).toBeDefined();
    await read();
    expect(assets.refusalOf(url)).toBeUndefined();
  });

  it("the plugin's own readers sit on the same manager, judged as their scope", async () => {
    const { manager } = memoryManager({ 'https://files.rcsb.org/a.json': '{"a":1}' });
    const assets = policyAssetManager(manager, readPolicy(app));
    const signal = new AbortController().signal;
    expect(await policyReader(assets, { origin: 'file' }).readText('https://files.rcsb.org/a.json', signal)).toBe(
      '{"a":1}',
    );
    await expect(
      policyReader(assets, { origin: 'file' }).readText('https://192.168.1.1/a.json', signal),
    ).rejects.toMatchObject({ code: 'struct.security.location-refused' });
  });
});

describe('a refusal names the option that would allow it', () => {
  const context = { policyPath: 'config.security.embedded' };
  it("a host outside the list: the origin's hosts; a file's unknownHosts too", () => {
    const d = embeddedSecurityDefaults({ hosts: ['files.rcsb.org'] });
    expect(judgeRead('https://www.ebi.ac.uk/1tqn.ccp4', 'url', d, context)).toMatchObject({
      reason:
        "the host www.ebi.ac.uk is not allowed (allowed by listing www.ebi.ac.uk in config.security.embedded.url.hosts, or config.security.embedded.url.hosts: 'any')",
    });
    expect(judgeRead('https://www.ebi.ac.uk/1tqn.ccp4', 'file', d, context)).toMatchObject({
      reason: expect.stringContaining("config.security.embedded.file.unknownHosts: 'allow'"),
    });
  });

  it('the private network: the hosts list or privateNetwork', () => {
    expect(judgeRead('https://10.0.0.1/x.cif', 'file', embeddedSecurityDefaults(), context)).toMatchObject({
      reason:
        "10.0.0.1 is on the private network (allowed by listing 10.0.0.1 in config.security.embedded.file.hosts, or config.security.embedded.file.privateNetwork: 'allow')",
    });
  });
});
