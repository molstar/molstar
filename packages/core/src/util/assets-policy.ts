/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { utf8ByteCount } from './utf8.js';
import { Asset, type AssetManager, type AssetRangeReader, openRanges, SizeLimitExceeded } from './assets.js';

/** The asset port as a runtime sees it: text or bytes by location, never the network in tests. */
export interface AssetReader {
  readText(uri: string, signal: AbortSignal): Promise<string>;
  /** The bytes as stored (a MessagePack file; a text read whole whose size is bounded before it is parsed). */
  readBytes(uri: string, signal: AbortSignal): Promise<Uint8Array>;
  /**
   * Byte ranges of the asset (core's `AssetRangeReader`): an indexed format (bigWig) reads a header, an index and a few
   * blocks. Optional: a format reads the file whole through `readBytes` when the host has none.
   */
  openRange?(uri: string, signal: AbortSignal): Promise<AssetRangeReader>;
}

// The asset policy (`_spec/assets.md` §11): the application's `AssetManager` behind the rules of what may be read
// (schemes, hosts, relative locations under a base), how large one asset may be and how long a read may take, adapted
// to an `AssetReader`. A read the policy refuses rejects with `AssetRefused`; a source's opening turns that into an
// issue on the source, never a throw to the caller.
//
// What the policy enforces is a decision on the location, made on the URL it resolves to (never on the string it came
// in as), and four choices it passes to the manager on every read (`AssetManager.ResolveOptions`, §8; a manager honors
// each or refuses the read): `credentials` (`'omit'` unless the policy says otherwise), `redirect` (`'error'` unless
// the policy says `'follow'`: the location checked is the location read), the read's signal (the caller's, and the
// timeout's) and `maxBytes`, enforced while the body streams. The policy also checks the size once the body is read,
// and abandons a read the manager did not end in time, for a manager that falls short.

export interface AssetPolicy {
  /** Absolute locations may use these schemes (`https:`); none by default. */
  readonly schemes?: readonly string[];
  /** Absolute locations may reach these hosts only; any host of an allowed scheme when absent. */
  readonly hosts?: readonly string[];
  /** Relative locations are read, resolved against `base` (true by default when there is a base). */
  readonly relative?: boolean;
  /** The location relative ones resolve against: a page, a folder (`https://x/y/`). Relative reads need it. */
  readonly base?: string;
  /**
   * The folder `file:` locations may be read under (a `file:` URL, ending in `/`: `headlessAssetPolicy` makes it): a
   * `file:` location outside it, with a host, or when there is no root is refused, whatever `schemes` says. A policy
   * with no root whose `base` is a `file:` folder still reads relative locations under that folder (the Node fixtures'
   * adapter, a test's); the headless host's policy always has a root, as the security rule is files under a root only.
   */
  readonly root?: string;
  /** A relative location may not leave the folder of `base` (`../`, an absolute path): true by default. */
  readonly confine?: boolean;
  /** The largest asset, in bytes: enforced by the manager while the body streams, and checked once it is read. */
  readonly maxBytes?: number;
  /** A read that takes longer is abandoned, ms: the manager is told by the read's signal, which stops the download. */
  readonly timeoutMs?: number;
  /**
   * Whether cookies and HTTP authentication go with a read (`fetch`'s `credentials`): `'omit'` by default, so a
   * composition that needs a login (a lab's server) says `'include'` or `'same-origin'`.
   */
  readonly credentials?: 'omit' | 'same-origin' | 'include';
  /**
   * What a redirect does: `'error'` by default (the location checked is the location read); `'follow'` for a
   * composition whose server redirects (a host it trusts). A browser does not say why `fetch` failed, so a refused
   * redirect there is the generic download failure; Node.js says, and the read is then `AssetRefused`.
   */
  readonly redirect?: 'follow' | 'error';
}

/** The browser's: `https:` and relative locations under the page, 256 MB an asset, 30 s a read. */
export const BrowserAssetPolicy: AssetPolicy = {
  schemes: ['https:'],
  relative: true,
  confine: true,
  maxBytes: 256 * 1024 * 1024,
  timeoutMs: 30_000,
};

/** The headless default: nothing may be read (a caller names what may: `headlessAssetPolicy`). */
export const HeadlessAssetPolicy: AssetPolicy = { schemes: [], relative: false };

/** A host as the URL parser reads it (lower case, punycode, default port dropped), or undefined when it is none. */
export function normalHost(h: string): string | undefined {
  try {
    const u = new URL(`https://${h}`);
    return u.username || u.password || u.pathname !== '/' || u.search || u.hash ? undefined : u.host;
  } catch {
    return undefined;
  }
}

/** The `file:` URL of a root folder, with its trailing `/`: an absolute path, a Windows drive path or a `file:` URL. */
export function rootUrl(root: string): string {
  let url: URL;
  const escape = (p: string) => encodeURI(p).replace(/#/g, '%23').replace(/\?/g, '%3F');
  if (/^file:/i.test(root)) url = new URL(root);
  else if (root.startsWith('/')) url = new URL(`file://${escape(root)}`);
  else if (/^[A-Za-z]:[\\/]/.test(root)) url = new URL(`file:///${escape(root.replace(/\\/g, '/'))}`);
  else throw new Error('The root of a headless policy is an absolute path or a file: URL');
  if (url.host !== '') throw new Error('The root of a headless policy is a folder of this machine');
  if (!url.pathname.endsWith('/')) url.pathname += '/';
  return url.href;
}

/**
 * The headless host's policy (a render CLI, a server): files under `root` (relative locations resolve against it and
 * stay under it) and `https:` locations of the listed `hosts`; nothing else, and no network when no host is listed (a
 * spec's `uri` is untrusted input: this closes server-side request forgery). No credentials, redirects refused, the
 * browser's size and time bounds unless `over` changes them. The root is a decision on the location; a link in the
 * folder that leads out of it is the reader's to refuse.
 */
export function headlessAssetPolicy(
  options: { readonly root?: string; readonly hosts?: readonly string[] },
  over: Partial<AssetPolicy> = {},
): AssetPolicy {
  // a root that is no location refuses every file (the policy never throws at composition: a CLI's flag may be wrong)
  let root: string | undefined;
  if (options.root !== undefined) {
    try {
      root = rootUrl(options.root);
    } catch {
      root = undefined;
    }
  }
  const hosts = (options.hosts ?? []).flatMap((h) => {
    const host = normalHost(h);
    return host === undefined ? [] : [host];
  });
  return {
    schemes: [...(root ? ['file:'] : []), ...(hosts.length ? ['https:'] : [])],
    hosts,
    relative: root !== undefined,
    ...(root ? { base: root, root } : {}),
    confine: true,
    maxBytes: BrowserAssetPolicy.maxBytes,
    timeoutMs: BrowserAssetPolicy.timeoutMs,
    ...over,
  };
}

/** A location the policy refuses, or a read it abandoned. */
export class AssetRefused extends Error {
  constructor(
    readonly uri: string,
    why: string,
  ) {
    super(`The location is not read: ${uri} (${why})`);
    this.name = 'AssetRefused';
  }
}

/** What the URL parser drops before it reads a location: leading and trailing C0 controls and spaces, tabs, newlines. */
const cleaned = (uri: string) => uri.replace(/^[\u0000-\u0020]+|[\u0000-\u0020]+$/g, '').replace(/[\t\n\r]/g, '');
const HasScheme = /^[a-z][a-z0-9+.-]*:/i;
const WindowsDrivePath = /^[A-Za-z]:[\\/]/;
/** A pathname with a Windows drive's letter upper case (`/c:/data` is `/C:/data`: the same folder, by any case) */
const driveCase = (pathname: string) =>
  /^\/[a-z]:/.test(pathname) ? `/${pathname[1].toUpperCase()}${pathname.slice(2)}` : pathname;

/**
 * The URL a location resolves to under the policy, or why it is refused. A location is classified by what it resolves
 * to: one that has a scheme is absolute (its scheme and host are the policy's to allow); one that has none is relative
 * and must resolve to the base's own scheme and host (so `//host`, `\\host` and `/\host`, which the URL parser reads as
 * another host, are refused), and with `confine` stay under the base's folder (`..`, `%2e%2e` and a rooted path
 * resolve out of it; an encoded separator is refused).
 */
export function checkLocation(
  uri: string,
  policy: AssetPolicy,
): { url: string; relative: boolean } | { refused: string } {
  let raw = cleaned(uri);
  // under a `file:` base a Windows drive path (`C:\data\a.fa`) is a path, rooted as `/data/a.fa` is, not a location
  // of the scheme `c:`
  if (WindowsDrivePath.test(raw) && policy.base !== undefined && /^file:/i.test(policy.base))
    raw = `/${raw.replace(/\\/g, '/')}`;
  const relative = !HasScheme.test(raw);
  let url: URL;
  try {
    url = new URL(raw, relative ? policy.base : undefined);
  } catch {
    return { refused: relative && policy.base === undefined ? 'relative locations are not read' : 'not a location' };
  }
  if (relative) {
    if (url.username !== '' || url.password !== '') return { refused: 'credentials in the location' };
    if (policy.relative === false || policy.base === undefined) return { refused: 'relative locations are not read' };
    const base = new URL(policy.base);
    if (url.protocol !== base.protocol || url.host !== base.host) return { refused: 'another host than the base' };
    // a server may decode an encoded separator into the traversal the parser did not see
    if (/%2f|%5c/i.test(url.pathname)) return { refused: 'an encoded path separator' };
    if (policy.confine !== false && !driveCase(url.pathname).startsWith(driveCase(new URL('./', base).pathname)))
      return { refused: 'outside the base folder' };
    if (url.protocol === 'file:' && policy.root !== undefined) {
      const f = checkFile(url, policy);
      return 'refused' in f ? f : { url: f.url, relative: true };
    }
    return { url: url.href, relative: true };
  }
  if (!(policy.schemes ?? []).includes(url.protocol)) return { refused: `the scheme ${url.protocol} is not allowed` };
  if (url.protocol === 'file:') {
    const f = checkFile(url, policy);
    return 'refused' in f ? f : { url: f.url, relative: false };
  }
  if (url.username !== '' || url.password !== '') return { refused: 'credentials in the location' };
  if (policy.hosts && !policy.hosts.some((h) => normalHost(h) === url.host))
    return { refused: `the host ${url.host} is not allowed` };
  return { url: url.href, relative: false };
}

/**
 * A `file:` location is read under the policy's root only (`..` and `%2e%2e` are resolved by the parser already), and
 * without a query or fragment.
 */
function checkFile(url: URL, policy: AssetPolicy): { url: string } | { refused: string } {
  if (policy.root === undefined) return { refused: 'files are read under a root only' };
  if (url.host !== '') return { refused: 'a file of another machine' };
  if (/%2f|%5c/i.test(url.pathname)) return { refused: 'an encoded path separator' };
  // a file has no query or fragment: a reader that took them for part of the path would climb past the check
  if (url.search !== '' || url.hash !== '') return { refused: 'a query or fragment in a file location' };
  if (!driveCase(url.pathname).startsWith(driveCase(new URL(policy.root).pathname)))
    return { refused: 'outside the root' };
  return { url: url.href };
}

/** By name as well as class: a second copy of the core (a bundle, a duplicate install) has another class. */
export function isSizeLimit(e: unknown) {
  return e instanceof SizeLimitExceeded || (e as { name?: string } | undefined)?.name === 'SizeLimitExceeded';
}

/** Whether `fetch` failed on a redirect it was told to refuse: Node.js says so (in a cause of the `NetworkError`), a browser does not. */
export function isRefusedRedirect(e: unknown) {
  for (let x: any = e, i = 0; x && i < 4; x = x.cause, i++)
    if (/unexpected redirect|^redirect/i.test(String(x.message ?? ''))) return true;
  return false;
}

/**
 * The manager's reads under the policy, as a reader: text and bytes alike (`_spec/assets.md` §11). It sets no header of its own.
 */
export function policyAssets(manager: AssetManager, policy: AssetPolicy): AssetReader {
  async function readAs<T extends 'string' | 'binary'>(uri: string, signal: AbortSignal, type: T) {
    const checked = checkLocation(uri, policy);
    if ('refused' in checked) throw new AssetRefused(uri, checked.refused);
    if (signal.aborted) throw signal.reason ?? new Error('aborted');
    // the manager's signal: the caller's or the timeout's, whichever comes first
    const stop = new AbortController();
    const read = manager
      .resolve(Asset.Url(checked.url), type, {
        store: false,
        credentials: policy.credentials ?? 'omit',
        redirect: policy.redirect ?? 'error',
        signal: stop.signal,
        ...(policy.maxBytes !== undefined ? { maxBytes: policy.maxBytes } : {}),
      })
      .run();
    let timer: ReturnType<typeof setTimeout> | undefined;
    let onAbort: (() => void) | undefined;
    const limits = new Promise<never>((_, reject) => {
      onAbort = () => {
        stop.abort(signal.reason);
        reject(signal.reason ?? new Error('aborted'));
      };
      signal.addEventListener('abort', onAbort, { once: true });
      if (policy.timeoutMs !== undefined)
        timer = setTimeout(() => {
          const refused = new AssetRefused(uri, 'the read took too long');
          stop.abort(refused);
          reject(refused);
        }, policy.timeoutMs);
    });
    let wrapper: Awaited<typeof read>;
    try {
      wrapper = await Promise.race([read, limits]);
    } catch (e) {
      // a read that lost the race still finishes (a manager that ignores the signal): its result is let go
      read.then(
        (w) => w.dispose(),
        () => {},
      );
      if (isSizeLimit(e)) throw new AssetRefused(uri, 'larger than the limit');
      if ((policy.redirect ?? 'error') === 'error' && isRefusedRedirect(e))
        throw new AssetRefused(uri, 'a redirect is not followed');
      throw e;
    } finally {
      if (timer !== undefined) clearTimeout(timer);
      if (onAbort) signal.removeEventListener('abort', onAbort);
    }
    try {
      const data = wrapper.data as string | Uint8Array;
      const size = typeof data === 'string' ? utf8ByteCount(data) : data.byteLength;
      if (policy.maxBytes !== undefined && size > policy.maxBytes) throw new AssetRefused(uri, 'larger than the limit');
      return data as T extends 'string' ? string : Uint8Array;
    } finally {
      wrapper.dispose();
    }
  }
  const within = <T>(uri: string, signal: AbortSignal | undefined, f: (s: AbortSignal) => Promise<T>) =>
    bounded(uri, signal, f, {
      ...(policy.timeoutMs !== undefined ? { timeoutMs: policy.timeoutMs } : {}),
      redirect: policy.redirect ?? 'error',
    });

  /**
   * Range reads (core's `openRanges`, §10) under the same rules as `readBytes`: the location
   * checked, the policy's credentials and redirect rule on every request, `maxBytes` the asset's size, and each read
   * (the open, then every `read`) under the caller's signal and the policy's time.
   */
  async function openRange(uri: string, signal: AbortSignal): Promise<AssetRangeReader> {
    const checked = checkLocation(uri, policy);
    if ('refused' in checked) throw new AssetRefused(uri, checked.refused);
    const reader = await within(uri, signal, (s) =>
      openRanges(manager, Asset.Url(checked.url), {
        credentials: policy.credentials ?? 'omit',
        redirect: policy.redirect ?? 'error',
        signal: s,
        ...(policy.maxBytes !== undefined ? { maxBytes: policy.maxBytes } : {}),
      }).run(),
    );
    if (policy.maxBytes !== undefined && reader.size > policy.maxBytes) {
      reader.dispose();
      throw new AssetRefused(uri, 'larger than the limit');
    }
    return {
      size: reader.size,
      validators: reader.validators,
      read: (ranges, s) => within(uri, s, (b) => reader.read(ranges, b)),
      dispose: () => reader.dispose(),
    };
  }

  return {
    readText: (uri, signal) => readAs(uri, signal, 'string'),
    readBytes: (uri, signal) => readAs(uri, signal, 'binary'),
    openRange,
  };
}

/**
 * `f` under the caller's signal and a time (`timeoutMs`): the signal `f` is given stops at either, and a read past the
 * time rejects with `refuse('the read took too long')`, one aborted with the signal's reason, even when `f` does not
 * honor its signal (what it resolves to later is disposed, when it has `dispose`). A size limit maps to `refuse('larger than the limit')`, a refused
 * redirect (with `redirect: 'error'`) to `refuse('a redirect is not followed')`. `refuse` is `AssetRefused` by
 * default; a policy layer above core passes its own coded error.
 */
export async function bounded<T>(
  uri: string,
  signal: AbortSignal | undefined,
  f: (s: AbortSignal) => Promise<T>,
  options: { timeoutMs?: number; redirect?: 'follow' | 'error'; refuse?: (why: string) => Error } = {},
): Promise<T> {
  const refuse = options.refuse ?? ((why: string) => new AssetRefused(uri, why));
  if (signal?.aborted) throw signal.reason ?? new Error('aborted');
  const stop = new AbortController();
  let onAbort: (() => void) | undefined;
  let timer: ReturnType<typeof setTimeout> | undefined;
  let late: Error | undefined;
  const limit = new Promise<never>((_, reject) => {
    onAbort = () => {
      stop.abort(signal!.reason);
      reject(signal!.reason ?? new Error('aborted'));
    };
    signal?.addEventListener('abort', onAbort, { once: true });
    if (options.timeoutMs === undefined) return;
    timer = setTimeout(() => {
      late = refuse('the read took too long');
      stop.abort(late);
      reject(late);
    }, options.timeoutMs);
  });
  // (work that throws at once rejects like any other: else the timer stays, and rejects with nobody listening)
  const work = (async () => f(stop.signal))();
  let given = false;
  try {
    const result = await Promise.race([work, limit]);
    given = true;
    return result;
  } catch (e) {
    if (late) throw late;
    if (signal?.aborted) throw signal.reason ?? e;
    if (isSizeLimit(e)) throw refuse('larger than the limit');
    if ((options.redirect ?? 'error') === 'error' && isRefusedRedirect(e)) throw refuse('a redirect is not followed');
    throw e;
  } finally {
    if (timer !== undefined) clearTimeout(timer);
    signal?.removeEventListener('abort', onAbort!);
    // a read that lost the race (a manager that ignores the signal) still finishes: its result is let go
    if (!given)
      work.then(
        (w) => (w as { dispose?: () => void } | undefined)?.dispose?.(),
        () => {},
      );
  }
}
