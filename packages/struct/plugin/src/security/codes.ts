/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The security codes and their coded error (`_spec/README.md`, Errors › Security): a refusal is an issue on its
// source, never an exception to the person; inside a read it rejects with `SecurityRefusal`, which the load that
// started the read turns into that issue.

import { redactLocation } from './text.js';

export type SecurityCode =
  | 'struct.security.location-refused'
  | 'struct.security.host-unconfirmed'
  | 'struct.security.bound-exceeded'
  | 'struct.security.link-refused'
  | 'struct.security.redirect-refused'
  | 'struct.security.credentials-refused';

/** Who asked for a read or a run (the commands' `origin`). */
export type StructOrigin = 'person' | 'host' | 'url' | 'file' | 'link' | 'script';

/** The origins a read is judged by: `script` reads as `person` (the person typed it). */
export type ReadOrigin = Exclude<StructOrigin, 'script'>;

export const ReadOrigins: readonly ReadOrigin[] = ['person', 'host', 'url', 'file', 'link'];

/** The origin a read is judged by: none (an engine behavior fetching on its own) is `file`, the strictest. */
export function readOriginOf(origin: StructOrigin | undefined): ReadOrigin {
  if (origin === undefined) return 'file';
  return origin === 'script' ? 'person' : origin;
}

/** A refused read, link or size: `message` names the location redacted; `detail` holds it whole, for the host only. */
export class SecurityRefusal extends Error {
  readonly name = 'SecurityRefusal';
  constructor(
    readonly code: SecurityCode,
    /** Why, in a few words ("the host example.org is not allowed"). */
    readonly reason: string,
    /** The location (or what was sized), whole: in the issue's detail for the host, never shown or saved. */
    readonly detail?: string,
  ) {
    super(detail === undefined ? reason : `${redactLocation(detail)}: ${reason}`);
  }
}

/** By name as well as class: a second copy of the package has another class. */
export function isSecurityRefusal(e: unknown): e is SecurityRefusal {
  return e instanceof SecurityRefusal || (e as { name?: string } | undefined)?.name === 'SecurityRefusal';
}
