/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The addresses in a session's tree (plugin › Session › Archive; plugin › Security › Redaction): found, and written as a
// file may hold them.

import { type Node, visitTree } from '@molstar/core/repr/tree';
import { mayHoldPassword, withoutPassword, withoutPasswordsIn } from '@molstar/core/util/url-credentials';
import { KeyName } from '../security/address-names.js';

export { mayHoldPassword, withoutPassword };

/** The params that hold an address: a `download`'s, a MolViewSpec cell's, a density stream's. */
const AddressKeys: ReadonlySet<string | undefined> = new Set(['url', 'uri', 'serverUrl']);

/** `v` with each address in it by `as`, and any other text by `text`; the same value where none changed. */
function mapped(v: unknown, as: (address: string) => string, key?: string, text?: (s: string) => string): unknown {
  if (typeof v === 'string') {
    if (AddressKeys.has(key) && /^[a-z][a-z0-9+.-]*:/i.test(v)) return as(v);
    return text ? text(v) : v;
  }
  if (v === null || typeof v !== 'object' || ArrayBuffer.isView(v)) return v;
  if (Array.isArray(v)) {
    let out: unknown[] | undefined;
    for (let i = 0; i < v.length; i++) {
      const x = mapped(v[i], as, key, text);
      if (x !== v[i]) (out ??= v.slice())[i] = x;
    }
    return out ?? v;
  }
  const { name, params } = v as { name?: unknown; params?: unknown };
  // a source that may be a file too: `{ name: 'url', params: '…' }` (a particle pack's)
  if (name === 'url') return withParams(v, mapped(params, as, 'url', text));
  // several of them, each under a name of its own (a skybox's faces)
  if (name === 'urls')
    return withParams(
      v,
      fields((params ?? {}) as object, (x) => mapped(x, as, 'url', text)),
    );
  return fields(v, (x, k) => mapped(x, as, k, text));
}

const withParams = (v: object, params: unknown) =>
  params === (v as { params?: unknown }).params ? v : { ...v, params };

function fields(v: object, of: (x: unknown, key: string) => unknown): object {
  let out: Record<string, unknown> | undefined;
  for (const [k, x] of Object.entries(v)) {
    const y = of(x, k);
    if (y !== x) (out ??= { ...v })[k] = y;
  }
  return out ?? v;
}

/** Every plain-string address in a tree's params (`AddressKeys`, a source given by address): what an open reads. */
export function plainUrls(root: Node): string[] {
  const out: string[] = [];
  visitTree(root, (n) => {
    mapped(n.params, (a) => {
      out.push(a);
      return a;
    });
  });
  return out;
}

/** What a session reads from the network once it is open, and the texts of its story, which name pictures and sounds. */
export interface SessionReads {
  readonly addresses: readonly string[];
  readonly texts: readonly string[];
  /** The commands its steps run as they load, by step: a sound's address is among them. */
  readonly onLoad: readonly Readonly<Record<string, unknown>>[];
}

/** What of a session is not in its file (`@molstar/struct-plugin/session-io`): for who puts the files beside it. */
export function sessionReads(root: Node): SessionReads {
  const texts: string[] = [];
  const onLoad: Record<string, unknown>[] = [];
  visitTree(root, ({ kind, params }) => {
    if (kind !== 'step' || !params) return;
    if (typeof params.description === 'string' && params['description-format'] !== 'plaintext')
      texts.push(params.description);
    const commands = (params.engine as { onLoadMarkdownCommands?: unknown } | undefined)?.onLoadMarkdownCommands;
    if (commands && typeof commands === 'object') onLoad.push(commands as Record<string, unknown>);
  });
  return { addresses: [...new Set(plainUrls(root))].filter((a) => /^https?:/i.test(a)), texts, onLoad };
}

/** Every address a session's file says: those, and where its steps' documents are from (read by nothing at the open). */
export function saidUrls(root: Node): string[] {
  const out = plainUrls(root);
  visitTree(root, (n) => {
    if (n.kind === 'step' && typeof n.params?.source === 'string') out.push(n.params.source);
  });
  return out;
}

/** `root` with no `user:password@` in its addresses, those in its texts too: a file is given on. What is shared with the scene is not written to. */
export function withoutPasswords(root: Node): Node {
  const params = mapped(root.params, withoutPassword, undefined, withoutPasswordsIn) as Node['params'];
  const children = root.children?.map(withoutPasswords);
  const isSame = params === root.params && !children?.some((c, i) => c !== root.children![i]);
  return isSame ? root : { ...root, ...(params ? { params } : {}), ...(children ? { children } : {}) };
}

/** The parameters of an address that look like a key, by name: whoever has the file has them. */
export function keysOf(address: string): string[] {
  let text = address;
  try {
    text = decodeURIComponent(address);
  } catch {
    // read as it is
  }
  const names = [...text.matchAll(/[?&;/#]([\w.-]+)=[^&;#]/g)].map((m) => m[1]);
  return [...new Set(names)].filter((name) => name.length <= 40 && KeyName.test(name));
}
