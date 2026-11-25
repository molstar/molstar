/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Every read judged by its origin through a policy on the assets port; the read is checked before a press. Follows
// the security design (with the composition design, Ports and options).

import type { AssetManager } from '@molstar/core/util/assets';

/** Who asked for a read (or a command run): the commands design's `StructRunOptions.origin`. */
export type StructOrigin = 'person' | 'host' | 'url' | 'file' | 'link' | 'script';

/** The origins a read is judged by; `script` reads as `person` (the person typed it). */
export type ReadOrigin = Exclude<StructOrigin, 'script'>;

/** One origin's policy. */
export interface StructSecurityPolicy {
  /** Absolute locations. */
  schemes: readonly string[];
  hosts: readonly string[] | 'any';
  /** localhost, loopback, link-local, RFC 1918, .local. */
  privateNetwork: 'refuse' | 'allow';
  credentials: 'omit' | 'same-origin' | 'include';
  redirect: 'follow' | 'error';
  /** One read. */
  maxBytes: number;
  timeoutMs: number;
  /** A `file` origin's host not in `hosts`. */
  unknownHosts: 'ask' | 'refuse' | 'allow';
}

/** A host's defaults (the security design, Defaults by host): one policy per origin. */
export type HostSecurityDefaults = Readonly<Record<ReadOrigin, StructSecurityPolicy>>;

/** A refused read: the code, why, and a `file` origin's host the person may still allow (the prompt's to ask). */
export interface ReadRefusal {
  allowed: false;
  code: SecurityCode;
  reason: string;
  host?: string;
}

/** One read's scope: who asked, and the hosts the person allowed for this open (the prompt's Allow once). */
export interface ReadScope {
  origin: ReadOrigin;
  allowedHosts?: ReadonlySet<string>;
}

/** `options.policy`: the read policy the plugin wraps the assets port's manager in. */
export interface AssetPolicy {
  check(location: string, origin: ReadOrigin): { allowed: true } | ReadRefusal;
}

/** The policy-checking manager: the engine's `resolve` judged by the origin of the command scope that runs it. */
export interface PolicyAssetManager extends AssetManager {
  /** Answers before a press, without reading: a view disables an action whose read would be refused. */
  check(location: string, origin: ReadOrigin): { allowed: true } | ReadRefusal;
  /** The same manager with every read judged as `scope` (a load that knows who asked). */
  forScope(scope: ReadScope): AssetManager;
}

export type SecurityCode =
  | 'struct.security.location-refused'
  | 'struct.security.host-unconfirmed'
  | 'struct.security.bound-exceeded'
  | 'struct.security.link-refused'
  | 'struct.security.redirect-refused'
  | 'struct.security.credentials-refused';
