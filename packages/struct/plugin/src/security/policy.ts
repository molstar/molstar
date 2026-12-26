/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The read policy (`_spec/security.md`, Security › Origins, Policy, Defaults): every read is judged by who asked, one
// policy per origin, over `@molstar/core`'s `checkLocation` (schemes, relative locations under a base, `file:` under a
// root, credentials in the location). The plugin adds what core has no notion of: origins, hosts any or listed, the
// private network, the unknown hosts of a file, `data:` and `blob:` bounds, and the coded refusal.

import {
  type AssetPolicy as CoreAssetPolicy,
  checkLocation,
  normalHost,
  rootUrl,
} from '@molstar/core/util/assets-policy';
import { ReadOrigins, type ReadOrigin, type SecurityCode } from './codes.js';

export type { ReadOrigin };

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
  /**
   * The page's address now, where no `base` is given (a page's plugin; read at each judgement, as the address and
   * `<base>` change): relative locations resolve against it, an absolute one on its origin is judged as the relative
   * one it equals, and what the person or the host names may be anywhere on that origin, not only under its folder.
   */
  readonly page?: () => string | undefined;
  /** More folders whose files are the page's own, each by an absolute address in it (`config.security.folders`). */
  readonly folders?: readonly string[];
  /** `file:` locations are read under it only (an absolute path or a `file:` URL). */
  readonly root?: string;
  /** `config.security.dataUrlMaxBytes`: 16 MB. */
  readonly dataUrlMaxBytes?: number;
  /** Where the defaults in force are configured (`config.security.app`): what a refusal names as the option. */
  readonly policyPath?: string;
}

/** What a read is allowed with: the location resolved and what the manager is told on every read. */
export interface ReadGrant {
  readonly allowed: true;
  readonly url: string;
  readonly credentials: 'omit' | 'same-origin' | 'include';
  readonly redirect: 'follow' | 'error';
  /** What a document names is not told whose page reads it. */
  readonly referrerPolicy?: 'no-referrer';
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

/** The host may name what its own page could: `http:` too (the browser has the last word), its page's `blob:`s. */
const schemesOf = (o: ReadOrigin) => ['https:', 'blob:', 'data:', ...(o === 'host' ? ['http:'] : [])];

function byOrigin(f: (origin: ReadOrigin) => StructSecurityPolicy): HostSecurityDefaults {
  return Object.fromEntries(ReadOrigins.map((o) => [o, f(o)])) as unknown as HostSecurityDefaults;
}

const trusted = (o: ReadOrigin) => o === 'person' || o === 'host';

/**
 * The app's (`config.security.app`): any public host for every origin (reading public data without credentials is what
 * the app is for), the private network only for what the person typed or the host asked, one prompt for a file's
 * unknown hosts (with a list), 1 GB and 10 min a read.
 */
export function appSecurityDefaults(): HostSecurityDefaults {
  return byOrigin((o) => policy({ schemes: schemesOf(o), privateNetwork: trusted(o) ? 'allow' : 'refuse' }));
}

/**
 * The hosts `url`, `file` and `link` origins read when an embedding wants a list: `hosts`, else the page's own host
 * (`page`); neither, any (undefined) in a page, none outside one (Node: request forgery).
 */
function embeddingList(options: { hosts?: readonly string[]; page?: string }): readonly string[] | undefined {
  if (options.hosts) return options.hosts;
  if (!options.page) return typeof document !== 'undefined' ? undefined : [];
  try {
    return [new URL(options.page).host];
  } catch {
    return [];
  }
}

/**
 * An embedding's (`config.security.embedded`): as the app's, any public host for every origin and the private network
 * only for `person` and `host`; an embedding that wants a list gives `hosts` (or `page`, its own host) and `url`,
 * `file` and `link` origins read those only; nothing asked; 512 MB and 5 min a read.
 */
export function embeddedSecurityDefaults(
  options: { hosts?: readonly string[]; page?: string } = {},
): HostSecurityDefaults {
  const listed = embeddingList(options);
  return byOrigin((o) =>
    policy({
      schemes: schemesOf(o),
      hosts: trusted(o) || !listed ? 'any' : listed,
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

/**
 * Tests': the fixture adapter serves what a test names and never reaches the network. `fixture:` locations (no host)
 * read; a public host only when a test lists it (`hosts`); the private network refused from untrusted origins; nothing
 * redirects, nothing is asked.
 */
export function testSecurityDefaults(options: { hosts?: readonly string[] } = {}): HostSecurityDefaults {
  return byOrigin((o) =>
    policy({
      schemes: ['https:', 'fixture:', 'blob:', 'data:'],
      hosts: options.hosts ?? [],
      privateNetwork: trusted(o) ? 'allow' : 'refuse',
      redirect: 'error',
      unknownHosts: 'refuse',
    }),
  );
}

/** The hostname of a URL host (`[::1]:8080` → `::1`), lower case, one trailing dot dropped (`localhost.`). */
function hostname(url: URL): string {
  let h = url.hostname.toLowerCase();
  if (h.startsWith('[') && h.endsWith(']')) h = h.slice(1, -1);
  return h.endsWith('.') ? h.slice(0, -1) : h;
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
    (a === 192 && b === 168) ||
    (a === 198 && (b === 18 || b === 19)) || // benchmarking
    a >= 224 // multicast (224/4), reserved (240/4), broadcast
  );
}

/** An IPv6 address as its eight groups, or undefined (the parser writes it compressed, IPv4 tails as hex). */
function ipv6Groups(h: string): number[] | undefined {
  const [head, tail] = h.includes('::') ? h.split('::') : [h, undefined];
  const parse = (part: string) => (part === '' ? [] : part.split(':').map((g) => parseInt(g, 16)));
  const hi = parse(head);
  const lo = tail === undefined ? [] : parse(tail);
  if (tail === undefined && hi.length !== 8) return undefined;
  const groups = [...hi, ...new Array<number>(Math.max(0, 8 - hi.length - lo.length)).fill(0), ...lo];
  return groups.length === 8 && groups.every((g) => g >= 0 && g <= 0xffff) ? groups : undefined;
}

const v4Of = (g1: number, g2: number) => [g1 >> 8, g1 & 255, g2 >> 8, g2 & 255];

/**
 * Whether a URL's host is on the private network, by its name only (a DNS name is never resolved): localhost, a
 * single-label name, `*.localhost`, `*.local`, `*.internal`, `*.home.arpa`, `*.lan` (a trailing dot dropped),
 * loopback, link-local, RFC 1918, shared, benchmarking, multicast and reserved IPv4, unique-local and link-local IPv6,
 * and IPv4 inside IPv6 (mapped `::ffff:0:0/96`, NAT64 `64:ff9b::/96`, 6to4 `2002::/16`). The URL parser has already
 * turned every IPv4 spelling (`0x7f.1`, `2130706433`) into its dotted form.
 */
/** The names reserved or used for local networks (RFC 6762, RFC 8375, ICANN's `.internal`, the common `.lan`). */
const PrivateSuffixes = ['.localhost', '.local', '.internal', '.home.arpa', '.lan'];

export function isPrivateNetwork(url: URL): boolean {
  const h = hostname(url);
  if (h === '' || h === 'localhost' || PrivateSuffixes.some((x) => h.endsWith(x))) return true;
  const v4 = ipv4(h);
  if (v4) return privateIpv4(v4);
  // a single-label name (`intranet`, `printer`) is the local network's: a public name has a dot
  if (!h.includes(':')) return !h.includes('.');
  const g = ipv6Groups(h);
  if (!g) return true; // not an address this reads: refused rather than guessed
  if (g.slice(0, 7).every((x) => x === 0) && g[7] <= 1) return true; // :: and ::1
  if (g.slice(0, 5).every((x) => x === 0) && g[5] === 0xffff) return privateIpv4(v4Of(g[6], g[7]));
  if (g[0] === 0x64 && g[1] === 0xff9b && g.slice(2, 6).every((x) => x === 0)) return privateIpv4(v4Of(g[6], g[7]));
  if (g[0] === 0x2002) return privateIpv4(v4Of(g[1], g[2]));
  return (g[0] & 0xfe00) === 0xfc00 /* fc00::/7 */ || (g[0] & 0xffc0) === 0xfe80 /* fe80::/10 */;
}

/** The base64 payload's decoded size, or the percent-decoded size, of a `data:` location: before it is decoded. */
function dataUrlBytes(location: string): number {
  const comma = location.indexOf(',');
  if (comma < 0) return 0;
  const head = location.slice(0, comma);
  const body = location.length - comma - 1;
  return /;base64$/i.test(head) ? Math.floor((body * 3) / 4) : body;
}

/** What a read is judged with besides its origin. */
export interface ReadOptions {
  readonly blobs?: ReadonlySet<string>;
  /** The `arcp:` archive ids the plugin opened. */
  readonly archives?: ReadonlySet<string>;
  readonly allowedHosts?: ReadonlySet<string>;
}

const refuse = (code: SecurityCode, reason: string, host?: string): ReadRefusal =>
  host === undefined ? { allowed: false, code, reason } : { allowed: false, code, reason, host };

/** The core policy one origin's rules map onto: the location checks core makes. */
function corePolicy(
  p: StructSecurityPolicy,
  context: ReadContext,
  page: { readonly base: string; readonly confine: boolean } | undefined,
  archives = false,
): CoreAssetPolicy {
  let root: string | undefined;
  if (context.root !== undefined) {
    try {
      root = rootUrl(context.root);
    } catch {
      root = undefined;
    }
  }
  return {
    // `arcp:` parsed so its archive is judged (only the plugin's own pass)
    schemes: archives ? [...p.schemes, 'arcp:'] : p.schemes,
    relative: context.base !== undefined || page !== undefined || root !== undefined,
    base: context.base ?? page?.base ?? root,
    root,
    confine: page?.confine ?? true,
  };
}

/**
 * An absolute location on the page's own origin, judged as the relative one it equals (plugin › Security › Policy, The
 * page's own). None when it is not the page's: another scheme, host or port, or credentials in it.
 */
function ownLocation(location: string, page: string, confine: boolean): ReturnType<typeof checkLocation> | undefined {
  const own = new URL(page);
  const absolute = checkLocation(location, { schemes: [own.protocol], relative: false });
  if ('refused' in absolute) return undefined;
  const url = new URL(absolute.url);
  // a path of `//host` would be another host's address once relative
  if (url.origin !== own.origin || url.pathname.startsWith('//')) return undefined;
  return checkLocation(url.pathname + url.search + url.hash, { relative: true, base: page, confine });
}

/** What a redirect does for this origin: followed only when no hop could reach what the policy refuses. */
function redirectFor(p: StructSecurityPolicy): 'follow' | 'error' {
  // a hop is a new read, judged again: a manager that follows by itself cannot, so a redirect is followed only where
  // every public and private host is allowed anyway; elsewhere the network port follows hop by hop (`checkRedirect`)
  return p.redirect === 'follow' && p.hosts === 'any' && p.privateNetwork === 'allow' ? 'follow' : 'error';
}

/** Why a file opened nothing with nobody to ask (plugin › Security › Files): its hosts, and how to allow them. */
export function unaskedWhy(hosts: readonly string[], context: ReadContext): string {
  const names = hosts.join(', ');
  return `Nothing opened: the file reads from ${names}, and nobody is here to ask${allowIt('file', names, 'host', context)}`;
}

/**
 * What would allow a refused host, named in the refusal (plugin › Security › Options): the origin's `hosts` listing
 * it, or `'any'`; a file's `unknownHosts: 'allow'`; the private network's `privateNetwork: 'allow'`.
 */
function allowIt(origin: ReadOrigin, host: string, why: 'host' | 'private', context: ReadContext): string {
  const at = `${context.policyPath ?? 'config.security.<defaults>'}.${origin}`;
  if (why === 'private') return ` (allowed by listing ${host} in ${at}.hosts, or ${at}.privateNetwork: 'allow')`;
  const unknown = origin === 'file' ? `, or ${at}.unknownHosts: 'allow'` : '';
  return ` (allowed by listing ${host} in ${at}.hosts, or ${at}.hosts: 'any'${unknown})`;
}

/**
 * Judges one read: `location` read by `origin` under `defaults`. `blobs` are the `blob:` locations the plugin made (a
 * dropped file); `archives` the `arcp:` archives the plugin opened (an `.mvsx`'s entries, read as the file's);
 * `scope.allowedHosts` the hosts the person allowed for this open.
 */
export function judgeRead(
  location: string,
  origin: ReadOrigin,
  defaults: HostSecurityDefaults,
  context: ReadContext = {},
  options: ReadOptions = {},
): ReadJudgement {
  const p = defaults[origin];
  const grant = (url: string): ReadGrant => ({
    allowed: true,
    url,
    credentials: p.credentials,
    redirect: redirectFor(p),
    ...(origin === 'file' ? { referrerPolicy: 'no-referrer' } : {}),
    maxBytes: p.maxBytes,
    timeoutMs: p.timeoutMs,
  });
  // what is judged is what core parses (controls dropped, tabs and newlines removed anywhere): the scheme, the
  // relative-ness and the branch come from its result, never from the raw text
  const base = context.base === undefined ? context.page?.() : undefined;
  // under the page's folder, or anywhere on its origin when the person or the host names it
  const page = base === undefined ? undefined : { base, confine: !trusted(origin) };
  let checked = checkLocation(location, corePolicy(p, context, page, !!options.archives));
  const own = page && ownLocation(location, page.base, page.confine);
  // refused as the page's own, the ordinary rules may still allow it (a public host); refused by both, its own reason
  if (own && (!('refused' in own) || 'refused' in checked)) checked = own;
  // under a folder the host named (absolute only: a relative location is the page's)
  if ('refused' in checked || !checked.relative)
    for (const folder of context.folders ?? []) {
      if (!/^https?:\/\/[^/]/i.test(folder) || !URL.canParse(folder)) continue;
      const there = ownLocation(location, folder, true);
      if (there && !('refused' in there)) checked = there;
    }
  if ('refused' in checked) {
    const code = /credentials/.test(checked.refused)
      ? 'struct.security.credentials-refused'
      : 'struct.security.location-refused';
    return refuse(code, checked.refused);
  }
  const url = new URL(checked.url);
  if (url.protocol === 'data:') {
    const max = context.dataUrlMaxBytes ?? 16 * MB;
    const bytes = dataUrlBytes(checked.url);
    if (bytes > max)
      return refuse('struct.security.bound-exceeded', `a data: location of ${bytes} bytes, more than ${max}`);
    return grant(checked.url);
  }
  if (url.protocol === 'blob:') {
    if (origin !== 'host' && !options.blobs?.has(checked.url))
      return refuse('struct.security.location-refused', 'a blob: the plugin did not make');
    return grant(checked.url);
  }
  if (url.protocol === 'arcp:') {
    // an archive's own entries (held bytes, no network): only an archive the plugin opened
    if (!options.archives?.has(url.host))
      return refuse('struct.security.location-refused', 'an arcp: archive the plugin did not open');
    return grant(checked.url);
  }
  if (url.protocol === 'file:') return grant(checked.url);
  // a scheme without hosts (the tests' `fixture:`) names no network place: no host to list or to find private
  const relative = checked.relative || url.host === '';
  const listed = p.hosts !== 'any' && p.hosts.some((h) => normalHost(h) === url.host);
  // a relative location is the page's own: the base was chosen by the host. The private network first: it is never
  // the person's to allow from a file's prompt, only the host's to list
  if (!relative && !listed && p.privateNetwork === 'refuse' && isPrivateNetwork(url))
    return refuse(
      'struct.security.location-refused',
      `${url.host} is on the private network${allowIt(origin, url.host, 'private', context)}`,
    );
  if (!relative && p.hosts !== 'any' && !listed && !options.allowedHosts?.has(url.host)) {
    if (p.unknownHosts === 'ask' && origin === 'file')
      return refuse('struct.security.host-unconfirmed', `the host ${url.host} is not confirmed`, url.host);
    if (p.unknownHosts !== 'allow' || origin !== 'file')
      return refuse(
        'struct.security.location-refused',
        `the host ${url.host} is not allowed${allowIt(origin, url.host, 'host', context)}`,
      );
  }
  return grant(checked.url);
}

/** A redirect, judged as a new read by the same origin: for a network port that follows hop by hop. */
export function checkRedirect(
  to: string,
  origin: ReadOrigin,
  defaults: HostSecurityDefaults,
  context?: ReadContext,
  options?: ReadOptions,
): ReadJudgement {
  // a hop to the page's own origin is not the page's asking: by the ordinary rules
  const j = judgeRead(to, origin, defaults, { ...context, page: undefined, folders: [] }, options);
  if (j.allowed || j.code === 'struct.security.credentials-refused') return j;
  return refuse('struct.security.redirect-refused', `a redirect to a refused location: ${j.reason}`, j.host);
}

/** The plugin's read policy over a host's defaults: `check` answers without reading. */
export function readPolicy(
  defaults: HostSecurityDefaults,
  context: ReadContext = {},
  blobs?: ReadonlySet<string>,
  archives?: ReadonlySet<string>,
): AssetPolicy & {
  judge(location: string, scope: ReadScope): ReadJudgement;
  readonly defaults: HostSecurityDefaults;
  readonly context: ReadContext;
} {
  return {
    defaults,
    context,
    check(location, origin) {
      const j = judgeRead(location, origin, defaults, context, { blobs, archives });
      return j.allowed ? { allowed: true } : j;
    },
    judge(location, scope) {
      return judgeRead(location, scope.origin, defaults, context, {
        blobs,
        archives,
        allowedHosts: scope.allowedHosts,
      });
    },
  };
}
