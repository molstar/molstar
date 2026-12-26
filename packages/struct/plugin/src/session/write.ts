/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Writing a session (plugin › Session › Data, Archive): each cell of the engine's tree one node, written at save; the
// assets indexed, raw data and inputs held (`config.session.unsavedInputs`), each held file once by its hash.

import { hashBytes, type Node, type Value } from '@molstar/core/repr/tree';
import type { StateTransform, StateTree } from '@molstar/core/state';
import { Asset, type AssetManager } from '@molstar/core/util/assets';
import { archiveOf } from '@molstar/mvs/archive-entry';
import type { StructIssue } from '../reporting/log.js';
import { kindOfTransformer } from './language.js';
import { refToId } from './ref-id.js';
import type { SessionConfig } from './types.js';
import { AssetKey, encodeValue, paramKey } from './values.js';

/** An asset of the session: its index node's params, and its bytes when held. */
export interface AssetEntry {
  readonly id: string;
  readonly params: Record<string, Value>;
  bytes?: Uint8Array;
}

/** A cell as written: the engine's serialized transform, or a live one's fields. */
export interface CellIn {
  readonly ref: string;
  readonly parent: string;
  readonly transformer: string;
  readonly params: unknown;
  readonly state?: StateTransform.State;
  readonly tags?: readonly string[];
  readonly dependsOn?: readonly string[];
}

export const RootTransformer = 'build-in.root';
const RawData = 'ms-plugin.raw-data';
/** Inputs the engine marks not serializable: their data saved as an asset, or not saved. */
const Inputs: Readonly<Record<string, string>> = {
  'ms-plugin.read-file': 'file',
  'ms-plugin.import-string': 'data',
  'ms-plugin.import-json': 'data',
};

const encoder = new TextEncoder();

/** What one save collects: the assets, the issues, the reads of held files still running. */
export class SessionWriter {
  readonly assets = new Map<string, AssetEntry>();
  readonly issues: StructIssue[] = [];
  readonly #byEngineId = new Map<string, string>();
  readonly #byHash = new Map<string, string>();
  readonly #pending: Promise<void>[] = [];
  readonly #said = new Set<string>();
  #unsaved = 0;

  /** `files`: held files by engine asset id (a v5 archive's), read in place of a file asset's `file`. */
  constructor(
    readonly config: SessionConfig['session'],
    readonly files?: ReadonlyMap<string, Uint8Array>,
  ) {}

  #newId() {
    return `a${this.assets.size + 1}`;
  }

  /** Bytes held once by their hash. */
  held(bytes: Uint8Array, params: Record<string, Value>): string {
    const hash = hashBytes(bytes);
    const known = this.#byHash.get(hash);
    // a hash names bytes only once they compare equal: a collision is a file of its own
    const same = known === undefined ? undefined : this.assets.get(known)!;
    if (same && same.params.encoding === params.encoding && sameBytes(same.bytes, bytes)) return known!;
    const id = this.#newId();
    this.assets.set(id, { id, params: { source: 'file', ...params, size: bytes.byteLength, hash, held: true }, bytes });
    if (!same) this.#byHash.set(hash, id);
    return id;
  }

  /** An input not saved: indexed, its bytes left out (opened as a placeholder). */
  notHeld(params: Record<string, Value>): string {
    const id = this.#newId();
    this.assets.set(id, { id, params: { source: 'file', ...params, held: false } });
    this.#unsaved++;
    return id;
  }

  /** An engine asset: a URL read again on open, a file held when its bytes are at hand. */
  engineAsset(asset: Asset): string {
    const known = this.#byEngineId.get(asset.id);
    if (known) return known;
    let id: string;
    if (asset.kind === 'url') {
      id = this.#newId();
      const params: Record<string, Value> = { source: 'url', url: asset.url };
      if (asset.title !== undefined) params.title = asset.title;
      // a request's headers and body carry secrets: kept only when the host says so
      if (this.config.keepRequestHeaders) {
        if (asset.body !== undefined) params.body = asset.body;
        if (asset.headers !== undefined) params.headers = { ...asset.headers };
      } else if (asset.body !== undefined || asset.headers !== undefined) {
        this.say({
          code: 'struct.session.request-dropped',
          severity: 'info',
          message: "A URL's request headers or body are not saved: it is read again without them",
          source: 'session',
        });
      }
      this.assets.set(id, { id, params });
    } else if (this.files?.has(asset.id)) {
      id = this.held(this.files.get(asset.id)!, { name: asset.name });
    } else if (asset.file && this.config.unsavedInputs === 'asset') {
      id = this.#newId();
      const entry: AssetEntry = { id, params: { source: 'file', name: asset.name, held: true } };
      this.assets.set(id, entry);
      const file = asset.file;
      this.#pending.push(
        file.arrayBuffer().then((b) => {
          const bytes = new Uint8Array(b);
          Object.assign(entry.params, { size: bytes.byteLength, hash: hashBytes(bytes) });
          entry.bytes = bytes;
        }),
      );
    } else id = this.notHeld({ name: asset.name });
    this.#byEngineId.set(asset.id, id);
    return id;
  }

  /** The files of the opened archives that `sources` and the URL assets written name, each with its address. */
  archives(manager: AssetManager, sources: Iterable<string | undefined>) {
    const ids = new Set([...sources, ...[...this.assets.values()].map((a) => a.params.url as string)].map(archiveOf));
    ids.delete(undefined);
    if (!ids.size) return;
    for (const { asset, file } of manager.assets) {
      if (!Asset.isUrl(asset) || !ids.has(archiveOf(asset.url))) continue;
      this.assets.get(this.engineAsset(Asset.File(file)))!.params.address = asset.url;
    }
  }

  /** Once per save and code: a param that is no value. */
  say(issue: StructIssue) {
    if (this.#said.has(issue.code)) return;
    this.#said.add(issue.code);
    this.issues.push(issue);
  }

  async done(): Promise<void> {
    await Promise.all(this.#pending);
    // a file read now whose bytes another asset holds: a copy of that one, held once
    for (const a of this.assets.values()) {
      if (!a.bytes || typeof a.params.hash !== 'string') continue;
      const known = this.#byHash.get(a.params.hash);
      const other = known === undefined || known === a.id ? undefined : this.assets.get(known);
      if (other && other.params.encoding === a.params.encoding && sameBytes(other.bytes, a.bytes)) {
        a.params.copy = other.id;
        a.bytes = undefined;
      } else if (known === undefined) this.#byHash.set(a.params.hash, a.id);
    }
    if (this.#unsaved) {
      const code = 'struct.session.unsaved-input';
      this.issues.push({
        code,
        severity: 'warning',
        message: `${this.#unsaved} input${this.#unsaved === 1 ? '' : 's'} not saved: re-supplied on open`,
        source: 'session',
      });
    }
  }

  get heldBytes() {
    let n = 0;
    for (const a of this.assets.values()) n += a.bytes?.byteLength ?? 0;
    return n;
  }
}

function sameBytes(a: Uint8Array | undefined, b: Uint8Array): boolean {
  if (!a || a.byteLength !== b.byteLength) return false;
  for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) return false;
  return true;
}

/** The bytes and encoding of a raw value (raw data's `data`, an imported string or JSON). */
function rawBytes(v: unknown): { bytes: Uint8Array; encoding: 'text' | 'binary' | 'json' } | undefined {
  if (typeof v === 'string') return { bytes: encoder.encode(v), encoding: 'text' };
  if (v instanceof Uint8Array) return { bytes: v, encoding: 'binary' };
  if (v instanceof ArrayBuffer) return { bytes: new Uint8Array(v), encoding: 'binary' };
  if (Array.isArray(v) && v.every((x) => typeof x === 'number'))
    return { bytes: Uint8Array.from(v), encoding: 'binary' };
  if (v !== undefined) return { bytes: encoder.encode(JSON.stringify(v)), encoding: 'json' };
  return undefined;
}

/** One cell as a node (its children added by the caller). */
export function cellNode(cell: CellIn, w: SessionWriter): Node | undefined {
  const kind = kindOfTransformer(cell.transformer);
  if (!kind) {
    w.say({
      code: 'struct.session.unknown-kind',
      severity: 'warning',
      message: `A cell of "${cell.transformer}" cannot be written: its id is no session kind`,
      source: 'session',
    });
    return undefined;
  }
  const params: Record<string, Value> = {};
  const source = (cell.params ?? {}) as Record<string, unknown>;
  const input = Inputs[cell.transformer];
  const ctx = {
    asset: (a: Asset) => w.engineAsset(a),
    dropped: (path: string, why: string) =>
      w.say({
        code: 'struct.session.param-dropped',
        severity: 'warning',
        message: `A param of "${kind}" is not a value (${why}): left out`,
        source: path,
      }),
  };
  for (const [k, v] of Object.entries(source)) {
    let value: Value | undefined;
    if (cell.transformer === RawData && k === 'data') {
      const raw = rawBytes(v);
      if (raw) value = { [AssetKey]: w.held(raw.bytes, { name: 'raw-data', encoding: raw.encoding }) };
    } else if (input === k && k === 'data') {
      const raw = rawBytes(v);
      if (raw)
        value = {
          [AssetKey]:
            w.config.unsavedInputs === 'asset'
              ? w.held(raw.bytes, { name: kind, encoding: raw.encoding })
              : w.notHeld({ name: kind, encoding: raw.encoding }),
        };
    } else value = encodeValue(v, ctx, `${refToId(cell.ref)}/${k}`);
    if (value !== undefined) params[paramKey(k)] = value;
  }
  const s = cell.state;
  if (s?.isHidden) params['cell:hidden'] = true;
  if (s?.isCollapsed) params['cell:collapsed'] = true;
  if (s?.isLocked) params['cell:locked'] = true;
  if (s?.isGhost) params['cell:ghost'] = true;
  // the contents an eye hid (plugin › Scene › Visibility): a flag of the cell, its items as they are
  if (s?.hiddenParts?.length) params['cell:hidden-parts'] = [...s.hiddenParts];
  if (cell.tags?.length) params['cell:tags'] = [...cell.tags];
  if (cell.dependsOn?.length) params['cell:depends-on'] = cell.dependsOn.map(refToId);
  return { kind, id: refToId(cell.ref), ...(Object.keys(params).length ? { params } : {}) };
}

/** The `data` level from cells in pre-order (the root's own cell left out); the placeholders added under their parents. */
export function dataLevel(
  cells: Iterable<CellIn>,
  w: SessionWriter,
  placeholders: readonly { readonly parent: string; readonly node: Node }[] = [],
  /** A cell's node made otherwise (a v5 translator's); `null` leaves the cell and its subtree out. */
  make?: (cell: CellIn) => Node | null | undefined,
): Node {
  interface Made {
    readonly node: Node;
    readonly kids: (Made | Node)[];
  }
  const top: (Made | Node)[] = [];
  const byRef = new Map<string, Made>();
  // pre-order: a parent is made before its children, which keep the cells' order
  const left = new Set<string>();
  for (const c of cells) {
    if (c.transformer === RootTransformer) continue;
    if (left.has(c.parent)) {
      left.add(c.ref);
      continue;
    }
    const made = make?.(c);
    const node = made === null ? undefined : (made ?? cellNode(c, w));
    if (!node) {
      left.add(c.ref);
      continue;
    }
    const m: Made = { node, kids: [] };
    byRef.set(c.ref, m);
    (byRef.get(c.parent)?.kids ?? top).push(m);
  }
  // a placeholder under its parent, or at the top when its parent is the root or gone
  for (const p of placeholders) (byRef.get(p.parent)?.kids ?? top).push(p.node);
  const finish = (m: Made | Node): Node => {
    if (!('kids' in m)) return m as Node;
    return m.kids.length ? { ...m.node, children: m.kids.map(finish) } : m.node;
  };
  const children = top.map(finish);
  return { kind: 'data', ...(children.length ? { children } : {}) };
}

/** The live tree's cells in pre-order: raw data's params as they are, others as the engine serializes them. */
export function* liveCells(tree: StateTree): Generator<CellIn> {
  const visit = function* (ref: string): Generator<CellIn> {
    const t = tree.transforms.get(ref);
    const custom = t.transformer.definition.customSerialization;
    yield {
      ref: t.ref,
      parent: t.parent,
      transformer: t.transformer.id,
      params: custom && t.transformer.id !== RawData ? custom.toJSON(t.params) : t.params,
      state: t.state,
      ...(t.tags ? { tags: t.tags } : {}),
      ...(t.dependsOn ? { dependsOn: t.dependsOn } : {}),
    };
    for (const c of tree.children.get(ref).values()) yield* visit(c);
  };
  yield* visit(tree.root.ref);
}
