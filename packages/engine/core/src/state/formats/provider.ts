/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { binaryCifHasCategory, binaryCifHasColumn, getBinaryCifHeader } from '@molstar/io/common/binary-cif';
import type { StringLike } from '@molstar/core/util/string-like';
import { Sniffable } from '@molstar/core/util/sniffable';
import { asciiIndexOf, asciiStartsWith } from '@molstar/core/util/utf8';
import type { PluginContext } from '@molstar/engine/context';
import type { StateObject, StateObjectRef, StateTransformer } from '@molstar/core/state';
import { RuntimeContext, Task } from '@molstar/core/task';
import type { FileNameInfo } from '@molstar/core/util/file-info';
import type { Asset } from '@molstar/core/util/assets';
import { PluginStateObject } from '../objects.js';

export interface DataFormatProvider<P = any, R = any, V = any, D = any, Id extends string = string> {
  /** Registration name of the format, used in format params and `DownloadFile` options. */
  readonly name: Id;
  label: string;
  description: string;
  category?: string;
  stringExtensions?: string[];
  binaryExtensions?: string[];
  /**
   * Controls the order in which `DataFormatRegistry.auto` tries providers that share the
   * same extension, independent of registration order. Higher values are tried first.
   * Defaults to 0. Use a positive value for providers with a restrictive `isApplicable`
   * that should take precedence over more generic fallback providers (e.g. a specialized
   * variant of a shared file extension).
   */
  priority?: number;
  /**
   * Sniffs the data: text as a string, binary as bytes; Response Data as itself (a `Sniffable`) with `sniffsResponse`.
   */
  isApplicable?(info: FileNameInfo, data: StringLike | Uint8Array | Sniffable): boolean;
  /**
   * `isApplicable` takes a response as a `Sniffable` (its header, `sniffBytes`, `sniffText`): told without converting
   * it, where a provider without this gets its text, which turns the body to text (`ResponseBody`). The CIF providers,
   * whose parser reads the bytes, set it.
   */
  sniffsResponse?: boolean;
  /**
   * The transformers `parse` (`parseBlob`, `stream`) makes its cells with: what a file of this format needs to be saved
   * in a session and opened again. A model's, a structure's and a representation's are every plugin's: left out here.
   */
  transformers?: readonly StateTransformer<any, any, any>[];
  parse(
    plugin: PluginContext,
    data: StateObjectRef<
      PluginStateObject.Data.Binary | PluginStateObject.Data.String | PluginStateObject.Data.Response
    >,
    params?: P,
  ): Promise<R>;
  /**
   * Parse the data into plain objects without creating state tree nodes. In contrast to `parse`
   * this can be called from within a state update, e.g. from a transformer.
   */
  parseRaw?(plugin: PluginContext, ctx: RuntimeContext, data: StringLike | Uint8Array, params?: P): Promise<D>;
  visuals?(plugin: PluginContext, data: R): Promise<V> | undefined;
  /**
   * Opens `asset` without reading it whole where the format can (a tile-ordered particle pack read by range: a file's
   * slices, a URL's ranges), with its default visuals where asked: true where it did, else the caller reads it whole
   * (`parse`). Tried before a file is read or a URL downloaded (`OpenFiles`, `DownloadFile`)
   */
  stream?(plugin: PluginContext, asset: Asset, options: { readonly visuals: boolean }): Promise<boolean>;
  defaultData?: D;
}

/** How a format is named and told: a provider without what reads and draws it. */
export type DataFormatDeclaration<Id extends string = string> = Omit<
  DataFormatProvider<any, any, any, any, Id>,
  'transformers' | 'parse' | 'parseRaw' | 'visuals' | 'stream' | 'defaultData'
>;

/** Identity helper that type checks a declaration and keeps its `name` a literal type. */
export function DataFormatDeclaration<const Id extends string>(
  declaration: DataFormatDeclaration<Id>,
): DataFormatDeclaration<Id> {
  return declaration;
}

/**
 * A format whose reader is loaded at its first use: listed and told by its declaration, each call waits for `load`
 * (called every time: it keeps what it loaded, and registers with the plugin what the reader needs). It has no
 * `transformers`: whoever loads the reader knows them then.
 */
export function lazyDataFormat(
  declaration: DataFormatDeclaration,
  load: (plugin: PluginContext) => Promise<DataFormatProvider>,
): DataFormatProvider {
  return {
    ...declaration,
    parse: async (plugin, data, params) => (await load(plugin)).parse(plugin, data, params),
    parseRaw: async (plugin, ctx, data, params) => {
      const provider = await load(plugin);
      if (!provider.parseRaw) throw new Error(`${declaration.label} is read only into the state tree`);
      return provider.parseRaw(plugin, ctx, data, params);
    },
    visuals: async (plugin, data) => (await load(plugin)).visuals?.(plugin, data),
    stream: async (plugin, asset, options) => (await (await load(plugin)).stream?.(plugin, asset, options)) ?? false,
  };
}

/** Identity helper that type checks a provider and keeps its `name` a literal type. */
export function DataFormatProvider<const T extends DataFormatProvider>(provider: T): T {
  return provider;
}

const namedCopies = new WeakMap<object, Map<string, DataFormatProvider>>();

export namespace DataFormatProvider {
  /**
   * Whether a provider takes `o` by its `isApplicable` (one without takes everything). A response is sniffed as itself
   * by a provider that `sniffsResponse`, as its bytes by one that reads `info.ext` as binary, as its text by the others
   * (the body turns to text, `_spec/README.md` §2).
   */
  export function applicable(
    info: FileNameInfo,
    o: PluginStateObject.Data.String | PluginStateObject.Data.Binary | PluginStateObject.Data.Response,
  ): (p: DataFormatProvider) => boolean {
    const response = o instanceof PluginStateObject.Data.Response ? o.data : undefined;
    return (p) => {
      if (!p.isApplicable) return true;
      if (!response) return p.isApplicable(info, o.data as StringLike | Uint8Array);
      if (p.sniffsResponse) return p.isApplicable(info, response);
      if (p.binaryExtensions?.includes(info.ext)) return p.isApplicable(info, response.bytes);
      return p.isApplicable(info, response.textNow());
    };
  }

  /** A provider that may lack a `name`, such as the user-supplied `customFormats` of the Viewer. */
  export type Unnamed<P = any, R = any, V = any, D = any, Id extends string = string> = Omit<
    DataFormatProvider<P, R, V, D, Id>,
    'name'
  > & { name?: Id };

  /**
   * Returns `provider` when it is already called `name`, otherwise a copy that has `name`. Copies are
   * memoized, so repeated calls with the same arguments return the same object (the copy is a separate
   * identity from `provider`).
   */
  export function withName<P = any, R = any, V = any, D = any>(
    provider: Unnamed<P, R, V, D>,
    name: string,
  ): DataFormatProvider<P, R, V, D> {
    if (provider.name === name) return provider as DataFormatProvider<P, R, V, D>;
    let copies = namedCopies.get(provider);
    if (!copies) {
      copies = new Map();
      namedCopies.set(provider, copies);
    }
    let copy = copies.get(name);
    if (!copy) {
      copy = { ...provider, name };
      copies.set(name, copy);
    }
    return copy as DataFormatProvider<P, R, V, D>;
  }
}

export function rawDataObject(data: StringLike | Uint8Array) {
  return data instanceof Uint8Array
    ? new PluginStateObject.Data.Binary(data as Uint8Array<ArrayBuffer>)
    : new PluginStateObject.Data.String(data);
}

/** Applies a transformer directly, without adding nodes to the state tree. */
export function applyTransformerRaw<A extends StateObject, B extends StateObject, P extends {}>(
  plugin: PluginContext,
  ctx: RuntimeContext,
  transformer: StateTransformer<A, B, P>,
  // not checked against `A`: raw data is String or Binary Data, which a parser's `from` (String or Binary, and
  // Response) may list only one of
  a: StateObject,
  params?: Partial<P>,
): Promise<B> | B {
  const p = transformer.createDefaultParams(a as A, plugin);
  if (params) {
    for (const k of Object.keys(params) as (keyof P)[]) {
      if (params[k] !== undefined) p[k] = params[k]!;
    }
  }
  // no built-in transformer uses the spine, which is only available during a state update
  const result = transformer.definition.apply({ a: a as A, params: p, cache: {}, spine: undefined as any }, plugin);
  return Task.is(result) ? Task.resolveInContext(result, ctx) : result;
}

type CifVariants = 'dscif' | 'segcif' | 'sfcif' | 'coreCif' | -1;
/**
 * The last data sniffed (bytes, held weakly: a big file is not kept) and its variant: every CIF provider's
 * `isApplicable` asks for the same data in turn (`DataFormatRegistry.auto`), and each ask scans it whole when it is not
 * a variant. A string is not cached (it cannot be held weakly), as before.
 */
let lastSniff: { data: WeakRef<object>; ext: string; variant: CifVariants } | undefined;

export function guessCifVariant(info: FileNameInfo, data: Uint8Array | StringLike | Sniffable): CifVariants {
  if (typeof data !== 'object') return sniffCifVariant(info, data);
  const last = lastSniff;
  if (last && last.ext === info.ext && last.data.deref() === data) return last.variant;
  const variant = sniffCifVariant(info, data);
  lastSniff = { data: new WeakRef(data), ext: info.ext, variant };
  return variant;
}

function sniffCifVariant(info: FileNameInfo, data: Uint8Array | StringLike | Sniffable): CifVariants {
  const sniffable = Sniffable.of(data);
  if (info.ext === 'bcif') {
    // read whole: the header walks the MessagePack (a body holding text holds no BinaryCIF)
    const bytes = sniffable.heldBytes;
    if (!bytes) return -1;
    try {
      const header = getBinaryCifHeader(bytes);
      if (header.encoder.startsWith('VolumeServer')) return 'dscif';
      // Assumes volseg-volume-server only serves segments
      if (header.encoder.startsWith('volseg-volume-server')) return 'segcif';

      if (binaryCifHasCategory(header, '_volume_data_3d_info')) {
        if (binaryCifHasCategory(header, '_volume_data_3d')) return 'dscif';
        if (binaryCifHasCategory(header, '_segmentation_data_3d')) return 'segcif';
      }
      if (binaryCifHasCategory(header, '_refln')) {
        if (binaryCifHasColumn(header, '_refln', 'pdbx_FWT') || binaryCifHasColumn(header, '_refln', 'pdbx_DELFWT')) {
          return 'sfcif';
        }
      }
    } catch {
      // a short or truncated header holds no variant: quiet, the next sniffer is tried
    }
  } else if (info.ext === 'cif') {
    // a string, bytes or a response, searched in the form it is held in (`Sniffable.sniffText`)
    const has = (needle: string, where?: 'start') => sniffable.sniffText(needle, where);
    if (has('data_SERVER\n#\n_density_server_result', 'start')) return 'dscif';
    if (has('data_SERVER\n#\ndata_SEGMENTATION_DATA', 'start')) return 'segcif';

    if (has('_volume_data_3d_info.')) {
      if (has('_volume_data_3d.')) return 'dscif';
      if (has('_segmentation_data_3d.')) return 'segcif';
    }

    // a plain mmCIF holds none of the needles, so each search reads all of it: the needles of a pair share a prefix,
    // searched once (perf-audit-3 01/P13)
    const text = Sniffable.is(data) || data instanceof Uint8Array ? undefined : data;
    const hasEither = (prefix: string, a: string, b: string) =>
      hasPrefixThen(sniffable.heldBytes ?? text, prefix, a, b) ?? (has(prefix + a) || has(prefix + b));

    // Structure factor CIF: has _refln category with map coefficients
    if (hasEither('_refln.pdbx_', 'FWT', 'DELFWT')) return 'sfcif';

    if (hasEither('atom_site', '_fract_x', '.fract_x')) return 'coreCif';
  }
  return -1;
}

/**
 * Whether ASCII `prefix` followed by `a` or `b` occurs in the bytes (UTF-8) or the text, as `includes(prefix + a) ||
 * includes(prefix + b)` but with one search: every occurrence of either is one of the prefix. `undefined` without them.
 */
function hasPrefixThen(data: Uint8Array | StringLike | undefined, prefix: string, a: string, b: string) {
  if (data === undefined) return;
  const n = prefix.length;
  if (data instanceof Uint8Array) {
    for (let i = asciiIndexOf(data, prefix); i >= 0; i = asciiIndexOf(data, prefix, i + 1)) {
      if (asciiStartsWith(data, a, i + n) || asciiStartsWith(data, b, i + n)) return true;
    }
    return false;
  }
  // in range only: a `ChunkedBigString` reads past its end
  const at = (s: string, i: number) => i + s.length <= data.length && data.startsWith(s, i);
  for (let i = data.indexOf(prefix); i >= 0; i = data.indexOf(prefix, i + 1)) {
    if (at(a, i + n) || at(b, i + n)) return true;
  }
  return false;
}
