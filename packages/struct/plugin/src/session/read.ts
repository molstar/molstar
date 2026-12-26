/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Reading a session's data level back as engine cells (plugin › Session › Opening): each node a cell, its id mapped
// back to the ref it came from (a new one for an id that does not decode), its params decoded, its held assets read
// from the archive. A node of a kind the composition lacks, or one whose held file is missing, is a placeholder with its
// subtree: kept, said once, saved back unchanged.

import type { Node, Value } from '@molstar/core/repr/tree';
import type { StateTransform } from '@molstar/core/state';
import { Asset } from '@molstar/core/util/assets';
import { UUID } from '@molstar/core/util/uuid';
import { archiveOf } from '@molstar/mvs/archive-entry';
import { codedError } from '../reporting/errors.js';
import type { StructIssue } from '../reporting/log.js';
import { checkJsonText } from '../security/bounds.js';
import { DefaultSecurityBounds, type SecurityBounds } from '../security/default-bounds.js';
import { withoutPassword } from './addresses.js';
import type { SessionLanguage } from './language.js';
import { idToRef } from './ref-id.js';
import { decodeValue } from './values.js';

/** A subtree the open could not make, kept under the cell it hangs from (the root's ref at the top). */
export interface Placeholder {
  readonly parent: string;
  readonly node: Node;
  /** Why: a kind the composition lacks, a held file missing, a read refused. */
  readonly reason: string;
}

/** Nothing to give: the asset's bytes are not here. */
const Missing = Symbol('missing');

const decoder = new TextDecoder();

/** One open's reading context: the asset index and the refs, each id mapped once. */
export class SessionReader {
  readonly issues: StructIssue[] = [];
  readonly #index = new Map<string, Record<string, Value>>();
  readonly #refs = new Map<string, string>();
  readonly #values = new Map<string, unknown>();
  readonly #said = new Set<string>();
  #missing = false;

  constructor(
    assets: Node | undefined,
    readonly held: ReadonlyMap<string, Uint8Array>,
    /** What held JSON is scanned against before it is parsed. */
    readonly bounds: SecurityBounds = DefaultSecurityBounds,
  ) {
    for (const a of assets?.children ?? []) if (a.id) this.#index.set(a.id, (a.params ?? {}) as Record<string, Value>);
  }

  /** The URL assets: what an open reads again (asked once for their hosts). */
  get urls(): { id: string; url: string }[] {
    const out: { id: string; url: string }[] = [];
    for (const [id, p] of this.#index)
      if (p.source === 'url' && typeof p.url === 'string') out.push({ id, url: p.url });
    return out;
  }

  /** The files held of archives, by their address there. */
  get archived(): ReadonlyMap<string, File> {
    const out = new Map<string, File>();
    for (const [id, { address, name, copy }] of this.#index) {
      const bytes =
        typeof address === 'string' && archiveOf(address) !== undefined && this.held.get(String(copy ?? id));
      if (bytes) out.set(address as string, new File([bytes as Uint8Array<ArrayBuffer>], String(name ?? id)));
    }
    return out;
  }

  /** Where a step's document is from: of an archive this session does not hold, one that has nothing. */
  source(url: string): string {
    const archive = archiveOf(url);
    if (archive === undefined) return withoutPassword(url);
    this.#archives ??= new Set([...this.archived.keys()].map((a) => archiveOf(a)!));
    return this.#archives.has(archive) ? new URL(url).href : 'arcp://not-held/index.mvsj';
  }
  #archives: Set<string> | undefined;

  ref(id: string): string {
    let ref = this.#refs.get(id);
    if (ref === undefined) {
      ref = idToRef(id) ?? UUID.create22();
      this.#refs.set(id, ref);
    }
    return ref;
  }

  /** A step's key from its id (keys are written through the ref ↔ id map too). */
  stepKey(id: string): string {
    return idToRef(id) ?? id;
  }

  say(issue: StructIssue) {
    const key = `${issue.code}|${issue.message}`;
    if (this.#said.has(key)) return;
    this.#said.add(key);
    this.issues.push(issue);
  }

  /** An asset's value: a URL asset, a held file as an engine file asset, held raw data as its string or bytes. */
  asset(id: string): unknown {
    if (this.#values.has(id)) return this.#values.get(id);
    const p = this.#index.get(id);
    let value: unknown = Missing;
    if (p?.source === 'url' && typeof p.url === 'string') {
      value = Asset.Url(p.url, {
        ...(typeof p.title === 'string' ? { title: p.title } : {}),
        ...(typeof p.body === 'string' ? { body: p.body } : {}),
        ...(p.headers && typeof p.headers === 'object' ? { headers: p.headers as Record<string, string> } : {}),
      });
    } else if (p?.source === 'file') {
      // a copy holds no bytes of its own: the asset it names does
      const bytes = this.held.get(typeof p.copy === 'string' ? p.copy : id);
      if (bytes) {
        if (p.encoding === 'text') value = decoder.decode(bytes);
        else if (p.encoding === 'json') {
          const text = decoder.decode(bytes);
          const big = checkJsonText(text, this.bounds, { what: 'a held JSON' });
          if (big) throw codedError(big.code, big.message, big.detail);
          value = JSON.parse(text);
        } else if (p.encoding === 'binary') value = bytes;
        else value = Asset.File(new File([bytes as Uint8Array<ArrayBuffer>], String(p.name ?? id)));
      }
    }
    this.#values.set(id, value);
    return value;
  }

  /** A node's params as the cell's, and whether an asset it names is missing. */
  params(node: Node): { params: Record<string, unknown>; missing: boolean } {
    this.#missing = false;
    const ctx = {
      asset: (id: string) => {
        const v = this.asset(id);
        if (v === Missing) this.#missing = true;
        return v;
      },
      ref: (id: string) => this.ref(id),
    };
    const params: Record<string, unknown> = {};
    for (const [k, v] of Object.entries(node.params ?? {})) {
      if (k.startsWith('cell:')) continue;
      params[k.startsWith('_') ? k.slice(1) : k] = decodeValue(v, ctx);
    }
    return { params, missing: this.#missing };
  }
}

export interface ReadCells {
  /** The engine's serialized transforms in pre-order, the root's first. */
  readonly transforms: StateTransform.Serialized[];
  readonly placeholders: Placeholder[];
  /** Each cell's node and its parent's ref: what a cell that fails to build is kept as. */
  readonly nodes: Map<string, { readonly node: Node; readonly parent: string }>;
}

/** A `data` level as engine transforms under `root` (the engine's own root transform, serialized). */
export function readCells(
  data: Node | undefined,
  lang: SessionLanguage,
  reader: SessionReader,
  root: StateTransform.Serialized,
): ReadCells {
  const transforms: StateTransform.Serialized[] = [root];
  const placeholders: Placeholder[] = [];
  const nodes = new Map<string, { node: Node; parent: string }>();
  const visit = (node: Node, parent: string) => {
    const t = lang.transformers.get(node.kind);
    if (!t || node.id === undefined) {
      placeholders.push({ parent, node, reason: `no "${node.kind}" here` });
      reader.say({
        code: 'struct.session.unknown-kind',
        severity: 'warning',
        message: `"${node.kind}" is not in this composition: kept as a placeholder`,
        source: node.id ?? node.kind,
      });
      return;
    }
    const { params, missing } = reader.params(node);
    if (missing) {
      placeholders.push({ parent, node, reason: 'its file is not in this session' });
      reader.say({
        code: 'struct.session.missing-asset',
        severity: 'warning',
        message: 'A file this session reads is not in it: saved as a tree, or not saved; re-supply it',
        source: node.id,
      });
      return;
    }
    const ref = reader.ref(node.id);
    nodes.set(ref, { node, parent });
    const p = node.params ?? {};
    const state: StateTransform.State = {};
    if (p['cell:hidden'] === true) state.isHidden = true;
    if (p['cell:collapsed'] === true) state.isCollapsed = true;
    if (p['cell:locked'] === true) state.isLocked = true;
    if (p['cell:ghost'] === true) state.isGhost = true;
    const parts = p['cell:hidden-parts'];
    if (Array.isArray(parts) && parts.every((x) => typeof x === 'string') && parts.length)
      state.hiddenParts = [...parts];
    const tags = p['cell:tags'] as readonly string[] | undefined;
    const dependsOn = p['cell:depends-on'] as readonly string[] | undefined;
    transforms.push({
      parent,
      transformer: t.id,
      // no params written: none given, the engine completes them as it did when it first built the cell
      params: Object.keys(params).length ? params : undefined,
      state,
      ...(tags?.length ? { tags: [...tags] } : {}),
      ref,
      ...(dependsOn?.length ? { dependsOn: dependsOn.map((d) => reader.ref(d)) } : {}),
      // a new version: a cell of the same ref is rebuilt with these params
      version: UUID.create22(),
    });
    for (const c of node.children ?? []) visit(c, ref);
  };
  for (const c of data?.children ?? []) visit(c, root.ref);
  return { transforms, placeholders, nodes };
}
