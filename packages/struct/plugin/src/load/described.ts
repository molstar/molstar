/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a description names (plugin › Markdown): an audio's or a picture's bytes. A relative address is against the story's
// own document: a file of its `.mvsx`, held already and by its whole path, or an address beside its `.mvsj`. What is not
// held is read through the policy as origin `file`, whoever shows the description. A resolver's output (the engine's URI
// resolvers) is trusted, not judged: resolvers are the composition's, never a file's.

import { Asset } from '@molstar/core/util/assets';
import { fileType } from '@molstar/core/util/file';
import { archiveEntry } from '@molstar/mvs/archive-entry';
import { securityPartOf } from '../features/security/index.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import { checkBound } from '../security/bounds.js';
import type { StructFeatureContext } from '../spec.js';

export interface Described {
  /** The location as the description has it. */
  readonly name: string;
  readonly bytes: Uint8Array;
  /** Its media type, where a data URI says it. */
  readonly type?: string;
}

export interface DescribedOptions {
  readonly maxBytes: number;
  readonly signal?: AbortSignal;
  /** The error for a data URI that is not one. */
  malformed(cause: unknown): Error;
}

/** A data URI's bytes and type, its size bounded before it is decoded. */
function fromDataUri(name: string, uri: string, { maxBytes, malformed }: DescribedOptions): Described {
  const comma = uri.indexOf(',');
  const head = uri.slice(5, comma < 0 ? 5 : comma);
  const body = comma < 0 ? '' : uri.slice(comma + 1);
  const base64 = /;base64$/i.test(head);
  const refused = checkBound(name, base64 ? Math.floor((body.length * 3) / 4) : body.length, maxBytes);
  if (refused) throw refused;
  const type = head.replace(/;base64$/i, '').split(';')[0] || undefined;
  let bytes: Uint8Array;
  try {
    // (as lenient as a browser: core's `fromBase64` refuses a text that is not padded)
    bytes = base64
      ? Uint8Array.from(atob(body.includes('%') ? decodeURIComponent(body) : body), (c) => c.charCodeAt(0))
      : new TextEncoder().encode(decodeURIComponent(body));
  } catch (e) {
    throw malformed(e);
  }
  return { name, bytes, ...(type ? { type } : {}) };
}

/** What the plugin has of `src`: its file in the story's archive (`'missing'`: not there), or a resolver's answer. */
export type HeldLocation = File | 'missing' | { readonly at: string | Promise<string> };

/** Where the text told now is from (`SnapshotsModel.sourceUrl`). */
const sourceOf = ({ engine, models }: Pick<StructFeatureContext, 'engine' | 'models'>) => {
  const { snapshots } = models as Partial<StructFeatureContext['models']>;
  return snapshots ? snapshots.sourceUrl : engine.managers.snapshot.current?.sourceUrl;
};

/** `src` as the plugin has it, none where its address is to be read. */
export function heldLocation(
  ctx: Pick<StructFeatureContext, 'engine' | 'models'>,
  src: string,
): HeldLocation | undefined {
  if (/^data:/i.test(src)) return { at: src };
  const { asset, markdownExtensions } = ctx.engine.managers;
  const sourceUrl = sourceOf(ctx);
  const entry = archiveEntry(asset, sourceUrl, src);
  if (typeof entry === 'object') return entry;
  const at = markdownExtensions.tryResolveUri(src, sourceUrl ? { sourceUrl } : {});
  return at === undefined ? entry : { at };
}

/** `src` as an address: a story's relative one is against the address of its document. */
export function addressOf(ctx: Pick<StructFeatureContext, 'engine' | 'models'>, src: string): string {
  const source = sourceOf(ctx);
  try {
    return source ? new URL(src, source).href : src;
  } catch {
    return src;
  }
}

/** The bytes `src` names: what the plugin has (`held`, asked for already, or asked here), else read as a file's. */
export async function readDescribed(
  ctx: StructFeatureContext,
  src: string,
  options: DescribedOptions,
  held = heldLocation(ctx, src),
): Promise<Described> {
  const { engine, config } = ctx;
  const { maxBytes, signal } = options;
  const within = (n: number) => {
    const refused = checkBound(src, n, maxBytes);
    if (refused) throw refused;
  };
  if (held === 'missing') {
    const code = 'struct.mvs.not-in-archive';
    throw codedError(code, codeMessage(code, { name: src }));
  }
  if (held instanceof File) {
    within(held.size);
    const type = held.type || fileType(held.name);
    return { name: src, bytes: new Uint8Array(await held.arrayBuffer()), ...(type ? { type } : {}) };
  }
  const address = addressOf(ctx, src);
  const resolved = await held?.at;
  if (typeof resolved === 'string' && /^data:/i.test(resolved)) return fromDataUri(src, resolved, options);
  const location = typeof resolved === 'string' ? resolved : address;
  // the policy-checking manager (the security feature is composed), judged as a file's read
  const assets = securityPartOf(config)!.assets!.forScope({ origin: 'file' });
  const read = assets.resolve(Asset.Url(location), 'binary', { store: false, maxBytes, ...(signal ? { signal } : {}) });
  const w = await engine.runTask(read);
  const bytes = w.data;
  w.dispose();
  // a host's manager that does not bound the read: checked whole
  within(bytes.length);
  return { name: src, bytes };
}
