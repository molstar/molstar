/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The ref ↔ id map (plugin › Session › Data): an engine ref is written as a session id at the edge. A ref that is a
// valid id not starting with `r_` is its own id; any other is `r_` plus the ref with `_` and every character an id
// rejects escaped as `_<hex>_`. A bijection with no table: decoding strips `r_` and the escapes, so two refs never
// meet in one id, and ids are unique across the data level as refs are.

import { IdPattern } from '@molstar/core/repr/tree/id-pattern';

const Prefix = 'r_';
/** What an id keeps after its first character, `_` aside (escaped, being the escape's own mark). */
const Kept = /^[\p{L}\p{N}.+-]$/u;

/** The id a ref is written as. */
export function refToId(ref: string): string {
  if (IdPattern.test(ref) && !ref.startsWith(Prefix)) return ref;
  let out = Prefix;
  for (const c of ref) out += Kept.test(c) ? c : `_${c.codePointAt(0)!.toString(16)}_`;
  return out;
}

/** The ref an id was written from; undefined for an `r_` id that does not decode (a node another tool wrote). */
export function idToRef(id: string): string | undefined {
  if (!id.startsWith(Prefix)) return id;
  let out = '';
  for (let i = Prefix.length; i < id.length; ) {
    const c = id[i];
    if (c !== '_') {
      const cp = id.codePointAt(i)!;
      const ch = String.fromCodePoint(cp);
      if (!Kept.test(ch)) return undefined;
      out += ch;
      i += ch.length;
      continue;
    }
    const end = id.indexOf('_', i + 1);
    if (end < 0) return undefined;
    const hex = id.slice(i + 1, end);
    if (!/^[0-9a-f]{1,6}$/.test(hex)) return undefined;
    const cp = Number.parseInt(hex, 16);
    if (cp > 0x10ffff) return undefined;
    const ch = String.fromCodePoint(cp);
    // the canonical spelling only: a kept character escaped, or a padded escape, is another tool's id
    if ((Kept.test(ch) && ch !== '_') || cp.toString(16) !== hex) return undefined;
    out += ch;
    i = end + 1;
  }
  return refToId(out) === id ? out : undefined;
}
