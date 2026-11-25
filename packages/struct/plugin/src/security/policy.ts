/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The read policy (`_spec/README.md`, Security › Origins, Policy, Defaults): every read is judged by who asked, one
// policy per origin, over `@molstar/core`'s `checkLocation` (schemes, relative locations under a base, `file:` under a
// root, credentials in the location). The plugin adds what core has no notion of: origins, hosts any or listed, the
// private network, the unknown hosts of a file, `data:` and `blob:` bounds, and the coded refusal.

import { type AssetPolicy as CoreAssetPolicy, checkLocation, rootUrl } from '@molstar/core/util/assets-policy';
import { ReadOrigins, type ReadOrigin, type SecurityCode } from './codes.js';

/** One origin's policy. */
export interface StructSecurityPolicy {
  /** The schemes of absolute locations (`https:`, `file:`, `blob:`, `data:`). */
  readonly schemes: readonly string[];
  /** The hosts absolute locations may name: any, or these only. */
  readonly hosts: readonly string[] | 'any';
  /** localhost, loopback, link-local, RFC 1918, unique-local, `.local`: refused unless the host is listed. */
  readonly privateNetwork: 'refuse' | 'allow';
  readonly credentials: 'omit' | 'same-origin' | 'include';
  /** `follow`: each hop judged again (by the network port that follows it; see `redirectFor`). */
  readonly redirect: 'follow' | 'error';
  /** One read. */
  readonly maxBytes: number;
  readonly timeoutMs: number;
  /** A host not in `hosts`: asked once per file (`ask`), refused, or allowed. */
  readonly unknownHosts: 'ask' | 'refuse' | 'allow';
}

/** A host's defaults: one policy per origin. */
export type HostSecurityDefaults = Readonly<Record<ReadOrigin, StructSecurityPolicy>>;

/** Where relative and `file:` locations resolve: the page (or a folder), the Node root. */
export interface ReadContext {
  /** Relative locations resolve against it and stay under its folder; none: relative locations are refused. */
  readonly base?: string;
  /** `file:` locations are read under it only (an absolute path or a `file:` URL). */
  readonly root?: string;
  /** `config.security.dataUrlMaxBytes`: 16 MB. */
  readonly dataUrlMaxBytes?: number;
}

/** What a read is allowed with: the location resolved and what the manager is told on every read. */
export interface ReadGrant {
  readonly allowed: true;
  readonly url: string;
  readonly credentials: 'omit' | 'same-origin' | 'include';
  readonly redirect: 'follow' | 'error';
  readonly maxBytes: number;
  readonly timeoutMs: number;
}

export interface ReadRefusal {
  readonly allowed: false;
  readonly code: SecurityCode;
  readonly reason: string;
  /** A `file` origin's host the person may still allow (`unknownHosts: 'ask'`): the prompt's to ask. */
  readonly host?: string;
}

export type ReadJudgement = ReadGrant | ReadRefusal;

/** The plugin's read policy (`options.policy`): `check` answers before a press, without reading. */
export interface AssetPolicy {
  check(location: string, origin: ReadOrigin): { allowed: true } | ReadRefusal;
}

/** One read's scope: who asked, and the hosts the person allowed for this open (the prompt's Allow once). */
export interface ReadScope {
  readonly origin: ReadOrigin;
  readonly allowedHosts?: ReadonlySet<string>;
}

const GB = 1024 * 1024 * 1024;
const MB = 1024 * 1024;

function policy(over: Partial<StructSecurityPolicy>): StructSecurityPolicy {
  return {
    schemes: ['https:', 'blob:', 'data:'],
    hosts: 'any',
    privateNetwork: 'refuse',
    credentials: 'omit',
    redirect: 'follow',
    maxBytes: GB,
    timeoutMs: 600_000,
    unknownHosts: 'ask',
    ...over,
  };
}

function byOrigin(f: (origin: ReadOrigin) => StructSecurityPolicy): HostSecurityDefaults {
  return Object.fromEntries(ReadOrigins.map((o) => [o, f(o)])) as unknown as HostSecurityDefaults;
}

const trusted = (o: ReadOrigin) => o === 'person' || o === 'host';

/**
 * The app's (`config.security.app`): any public host for every origin (reading public data without credentials is what
 * the app is for), the private network only for what the person typed or the host asked, one prompt for a file's
 * unknown hosts, 1 GB and 10 min a read.
 */
export function appSecurityDefaults(): HostSecurityDefaults {
  return byOrigin((o) => policy({ privateNetwork: trusted(o) ? 'allow' : 'refuse' }));
}

/**
 * An embedding's (`config.security.embedded`): `url`, `file` and `link` origins read the host's list, else the page's
 * own host; nothing asked; 512 MB and 5 min a read.
 */
export function embeddedSecurityDefaults(
  options: { hosts?: readonly string[]; page?: string } = {},
): HostSecurityDefaults {
  let pageHost: string[] = [];
  if (options.page) {
    try {
      pageHost = [new URL(options.page).host];
    } catch {
      pageHost = [];
    }
  }
  const listed = options.hosts ?? pageHost;
  return byOrigin((o) =>
    policy({
      hosts: trusted(o) ? 'any' : listed,
      privateNetwork: trusted(o) ? 'allow' : 'refuse',
      unknownHosts: 'refuse',
      maxBytes: 512 * MB,
      timeoutMs: 300_000,
    }),
  );
}

/**
 * Node's (`config.security.node`): `file:` under the context's root and `https:` of the listed hosts only (a server
 * fetching what a file names is server-side request forgery), redirects refused, nothing asked.
 */
export function nodeSecurityDefaults(
  options: { hosts?: readonly string[]; root?: boolean } = {},
): HostSecurityDefaults {
  const hosts = options.hosts ?? [];
  const schemes = [...(options.root === false ? [] : ['file:']), ...(hosts.length ? ['https:'] : [])];
  return byOrigin(() => policy({ schemes, hosts, redirect: 'error', unknownHosts: 'refuse' }));
}

/** Tests': nothing is read through the policy (the fixture adapter serves what a test names). */
export function testSecurityDefaults(): HostSecurityDefaults {
  return byOrigin(() => policy({ schemes: [], hosts: [], redirect: 'error', unknownHosts: 'refuse' }));
}

/** A host as the URL parser reads it (lower case, punycode, default port dropped), or undefined when it is none. */
export function normalHost(host: string): string | undefined {
  try {
    const u = new URL(`https://${host}`);
    return u.username || u.password || u.pathname !== '/' || u.search || u.hash ? undefined : u.host;
  } catch {
    return undefined;
  }
}

/** The hostname of a URL host (`[::1]:8080` → `::1`, `example.org:443` → `example.org`). */
function hostname(url: URL): string {
  const h = url.hostname;
  return h.startsWith('[') && h.endsWith(']') ? h.slice(1, -1) : h;
}

function ipv4(h: string): number[] | undefined {
  const m = /^(\d{1,3})\.(\d{1,3})\.(\d{1,3})\.(\d{1,3})$/.exec(h);
  return m ? m.slice(1).map(Number) : undefined;
}

function privateIpv4([a, b]: number[]): boolean {
  return (
    a === 0 || // this network
    a === 10 ||
    a === 127 || // loopback
    (a === 100 && b >= 64 && b <= 127) || // shared address space
    (a === 169 && b === 254) || // link-local
    (a === 172 && b >= 16 && b <= 31) ||
    (a === 192 && b === 168)
  );
}

/**
 * Whether a URL's host is on the private network: localhost and `*.localhost`, `*.local`, loopback, link-local, RFC
 * 1918, shared and unique-local addresses, and IPv4 addresses mapped into IPv6. The URL parser has already turned
 * every IPv4 spelling (`0x7f.1`, `2130706433`) into its dotted form.
 */
export function isPrivateNetwork(url: URL): boolean {
  const h = hostname(url).toLowerCase();
  if (h === '' || h === 'localhost' || h.endsWith('.localhost') || h.endsWith('.local')) return true;
  const v4 = ipv4(h);
  if (v4) return privateIpv4(v4);
  if (!h.includes(':')) return false;
  // IPv6, as the parser writes it (compressed, lower case)
  if (h === '::' || h === '::1') return true;
  const mapped = /^::ffff:(\d+\.\d+\.\d+\.\d+)$/.exec(h);
  if (mapped) return privateIpv4(ipv4(mapped[1])!);
  const hex = /^::ffff:([0-9a-f]{1,4}):([0-9a-f]{1,4})$/.exec(h);
  if (hex) {
    const hi = parseInt(hex[1], 16);
    return privateIpv4([hi >> 8, hi & 255]);
  }
  const first = parseInt(h.split(':')[0] || '0', 16);
  return (first & 0xfe00) === 0xfc00 /* fc00::/7 */ || (first & 0xffc0) === 0xfe80 /* fe80::/10 */;
}

/** The base64 payload's decoded size, or the percent-decoded size, of a `data:` location: before it is decoded. */
function dataUrlBytes(location: string): number {
  const comma = location.indexOf(',');
  if (comma < 0) return 0;
  const head = location.slice(0, comma);
  const body = location.length - comma - 1;
  return /;base64$/i.test(head) ? Math.floor((body * 3) / 4) : body;
}

const refuse = (code: SecurityCode, reason: string, host?: string): ReadRefusal =>
  host === undefined ? { allowed: false, code, reason } : { allowed: false, code, reason, host };

/** The core policy one origin's rules map onto: the location checks core makes. */
function corePolicy(p: StructSecurityPolicy, context: ReadContext): CoreAssetPolicy {
  let root: string | undefined;
  if (context.root !== undefined) {
    try {
      root = rootUrl(context.root);
    } catch {
      root = undefined;
    }
  }
  return {
    schemes: p.schemes,
    relative: context.base !== undefined || root !== undefined,
    base: context.base ?? root,
    root,
    confine: true,
  };
}

/** What a redirect does for this origin: followed only when no hop could reach what the policy refuses. */
function redirectFor(p: StructSecurityPolicy): 'follow' | 'error' {
  // a hop is a new read, judged again: a manager that follows by itself cannot, so a redirect is followed only where
  // every public and private host is allowed anyway; elsewhere the network port follows hop by hop (`checkRedirect`)
  return p.redirect === 'follow' && p.hosts === 'any' && p.privateNetwork === 'allow' ? 'follow' : 'error';
}

/**
 * Judges one read: `location` read by `origin` under `defaults`. `blobs` are the `blob:` locations the plugin made (a
 * dropped file); `scope.allowedHosts` the hosts the person allowed for this open.
 */
export function judgeRead(
  location: string,
  origin: ReadOrigin,
  defaults: HostSecurityDefaults,
  context: ReadContext = {},
  options: { blobs?: ReadonlySet<string>; allowedHosts?: ReadonlySet<string> } = {},
): ReadJudgement {
  const p = defaults[origin];
  const grant = (url: string): ReadGrant => ({
    allowed: true,
    url,
    credentials: p.credentials,
    redirect: redirectFor(p),
    maxBytes: p.maxBytes,
    timeoutMs: p.timeoutMs,
  });
  const s = location.trim();
  if (/^data:/i.test(s)) {
    if (!p.schemes.includes('data:'))
      return refuse('struct.security.location-refused', 'the scheme data: is not allowed');
    const max = context.dataUrlMaxBytes ?? 16 * MB;
    const bytes = dataUrlBytes(s);
    if (bytes > max)
      return refuse('struct.security.bound-exceeded', `a data: location of ${bytes} bytes, more than ${max}`);
    return grant(s);
  }
  if (/^blob:/i.test(s)) {
    if (!p.schemes.includes('blob:'))
      return refuse('struct.security.location-refused', 'the scheme blob: is not allowed');
    if (!options.blobs?.has(s)) return refuse('struct.security.location-refused', 'a blob: the plugin did not make');
    return grant(s);
  }
  const checked = checkLocation(s, corePolicy(p, context));
  if ('refused' in checked) {
    const code = /credentials/.test(checked.refused)
      ? 'struct.security.credentials-refused'
      : 'struct.security.location-refused';
    return refuse(code, checked.refused);
  }
  const url = new URL(checked.url);
  if (url.protocol === 'file:') return grant(checked.url);
  const relative = !/^[a-z][a-z0-9+.-]*:/i.test(s);
  const listed = p.hosts !== 'any' && p.hosts.some((h) => normalHost(h) === url.host);
  // a relative location is the page's own: the base was chosen by the host. The private network first: it is never
  // the person's to allow from a file's prompt, only the host's to list
  if (!relative && !listed && p.privateNetwork === 'refuse' && isPrivateNetwork(url))
    return refuse('struct.security.location-refused', `${url.host} is on the private network`);
  if (!relative && p.hosts !== 'any' && !listed && !options.allowedHosts?.has(url.host)) {
    if (p.unknownHosts === 'ask' && origin === 'file')
      return refuse('struct.security.host-unconfirmed', `the host ${url.host} is not confirmed`, url.host);
    if (p.unknownHosts !== 'allow' || origin !== 'file')
      return refuse('struct.security.location-refused', `the host ${url.host} is not allowed`);
  }
  return grant(checked.url);
}

/** A redirect, judged as a new read by the same origin: for a network port that follows hop by hop. */
export function checkRedirect(
  to: string,
  origin: ReadOrigin,
  defaults: HostSecurityDefaults,
  context?: ReadContext,
  options?: { blobs?: ReadonlySet<string>; allowedHosts?: ReadonlySet<string> },
): ReadJudgement {
  const j = judgeRead(to, origin, defaults, context, options);
  if (j.allowed || j.code === 'struct.security.credentials-refused') return j;
  return refuse('struct.security.redirect-refused', `a redirect to a refused location: ${j.reason}`, j.host);
}

/** The plugin's read policy over a host's defaults: `check` answers without reading. */
export function readPolicy(
  defaults: HostSecurityDefaults,
  context: ReadContext = {},
  blobs?: ReadonlySet<string>,
): AssetPolicy & {
  judge(location: string, scope: ReadScope): ReadJudgement;
  readonly defaults: HostSecurityDefaults;
  readonly context: ReadContext;
} {
  return {
    defaults,
    context,
    check(location, origin) {
      const j = judgeRead(location, origin, defaults, context, { blobs });
      return j.allowed ? { allowed: true } : j;
    },
    judge(location, scope) {
      return judgeRead(location, scope.origin, defaults, context, { blobs, allowedHosts: scope.allowedHosts });
    },
  };
}
