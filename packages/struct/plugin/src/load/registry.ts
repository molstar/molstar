/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The format registry (plugin › Loading › Formats): what the plugin reads now, as one reactive list. The engine's
// readers (its data format registry, the truth for them) mirrored first, then the features' own formats (MolViewSpec,
// sessions), then a lazy extension's stub's (its reader is not here: a file of it waits for the extension host).
// Detection, in order: the format given; the file's extension (`.gz`, `.zip` looked through; several readers of it
// chosen as v5 chooses: the engine's auto order, each reader's `isApplicable` on the first bytes); the first bytes,
// sniffed by each format in the list's order; else a failure listing what it knows (EC-52, EC-55).

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { getFileNameInfo } from '@molstar/core/util/file-info';
import type { DataFormatRegistry } from '@molstar/engine/state/formats/registry';
import { codeMessage } from '../reporting/codes.js';
import { codedError, isCodedError } from '../reporting/errors.js';
import { FormatCategories, type FormatCategory, type RegisteredFormat, type StructFormat } from './types.js';

/** What `data.load-data` reads when no format is given. */
export const DefaultDataFormat = 'mmcif';

/** The engine's format categories in the registry's words. */
const EngineCategories: Readonly<Record<string, FormatCategory>> = {
  Trajectory: 'structure',
  Topology: 'trajectory-topology',
  Coordinates: 'coordinates',
  Volume: 'volume',
  Shape: 'shape',
  Particles: 'particles',
  'Periodic boxes': 'other',
};

/**
 * Why a format's category leaves a load with nothing to show, or none (plugin › Loading › Formats): a word the registry
 * does not know, and no `visuals` of the reader's to draw by. Why refused: the load would say it worked.
 */
export function categoryProblem(
  format: RegisteredFormat,
  reader: { readonly category?: string; readonly visuals?: unknown },
) {
  const declared = FormatCategories.includes(format.category);
  // `other` that its owner declared is meant; the registry's own is a reader's word it does not know
  const meant = format.category !== 'other' || format.owner !== 'engine';
  if (declared && (meant || reader.visuals || EngineCategories[reader.category ?? ''])) return;
  const code = 'struct.data.unknown-category';
  const category = (declared ? reader.category : format.category) ?? '';
  const known = declared ? Object.keys(EngineCategories) : FormatCategories;
  return codedError(
    code,
    codeMessage(code, { format: format.label, category, known: known.join(', ') }),
    undefined,
    undefined,
    { format: format.id, category, known },
  );
}

/**
 * A failure of a format no reader here has, with the feature or the extension that brings it (plugin › Reporting ›
 * Codes): the list of them is fetched for the failure. Any other as it is.
 */
export async function withBringer(e: unknown): Promise<unknown> {
  if (!isCodedError(e) || e.code !== 'struct.data.unknown-format') return e;
  const { wanted, ...data } = e.data as { wanted?: string };
  if (!wanted) return e;
  const brings = (await import('../reporting/brought-by.js')).missingFormat(wanted);
  return codedError(e.code, brings ? `${e.message}. ${brings}` : e.message, undefined, undefined, data);
}

const ascii = (head: Uint8Array, n: number) => {
  let s = '';
  for (let i = 0; i < Math.min(n, head.length); i++) s += String.fromCharCode(head[i]);
  return s;
};
/** The text past leading white space and `#` comment lines. */
const firstText = (head: Uint8Array) => ascii(head, 4096).replace(/^(?:\s|#[^\n]*\n)*/, '');

/**
 * The engine's readers told by their first bytes, by format id: what has no extension to go by (a URL without one, a
 * pasted text). Formats with no sniffer here are found by their extension or given.
 */
const EngineSniffers: Readonly<Partial<Record<string, (head: Uint8Array) => boolean>>> = {
  // text CIF starts with a data block; BinaryCIF is a MessagePack map with its encoder named
  mmcif: (h) => /^data_/.test(firstText(h)) || ((h[0] & 0xf0) === 0x80 && ascii(h, 64).includes('encoder')),
  pdb: (h) => /^(HEADER|ATOM {2}|HETATM|CRYST1|MODEL |REMARK|TITLE |COMPND)/m.test(ascii(h, 4096)),
  sdf: (h) => /M {2}END/.test(ascii(h, 8192)),
  mol2: (h) => /@<TRIPOS>/.test(ascii(h, 4096)),
  // a CCP4/MRC map: 'MAP ' as the header's 53rd word (an MRC's last byte may be a null)
  ccp4: (h) => h.length >= 212 && /^MAP[ \0]$/.test(ascii(h.subarray(208), 4)),
};

export interface FormatRegistryOptions {
  /** The engine's readers, mirrored (read again by `refresh`). */
  readonly engine?: DataFormatRegistry;
  /** The features' own formats by owner, in composition order. */
  readonly features?: readonly { readonly owner: string; readonly formats: readonly StructFormat[] }[];
  /** The lazy parts' stubs' formats by owner. */
  readonly lazy?: readonly { readonly owner: string; readonly formats: readonly StructFormat[] }[];
}

/** What detection was given: a format id (or `auto`), a name, the first bytes. */
export interface DetectInput {
  readonly format?: string;
  readonly name?: string;
  readonly head?: Uint8Array;
}

/** The plugin's format list (plugin › Loading › Formats): `plugin.models.formats`. */
export class FormatRegistry {
  readonly #list = new State<readonly RegisteredFormat[]>([]);
  readonly #options: FormatRegistryOptions;
  /** A lazy part loaded since (the extension host): its formats are `loaded`. */
  readonly #loaded = new Set<string>();
  /** Formats added at run time by owner (a mounted extension's, or its stub's while lazy). */
  readonly #added = new Map<string, { readonly formats: readonly StructFormat[]; readonly lazy: boolean }>();
  /** The engine's readers when last read: a reader registered since (a feature's `init`, a runtime) reads again. */
  #engineCount = 0;

  constructor(options: FormatRegistryOptions) {
    this.#options = options;
    this.refresh();
  }

  /** The list, reactive: the drop overlay and Home read it live (EC-57). */
  get formats(): ReadonlyState<readonly RegisteredFormat[]> {
    return this.#list.asReadonly;
  }

  /** The list read again: the engine's readers, then the features', then the lazy stubs'. */
  refresh(): void {
    this.#engineCount = this.#options.engine?.list.length ?? 0;
    const out: RegisteredFormat[] = [];
    // a feature's format of an id the engine also reads (MolViewSpec's, once its runtime registered) is the feature's;
    // a lazy owner's, once it loaded and registered its reader, its owner's
    const own = new Set(
      [...(this.#options.features ?? []), ...(this.#options.lazy ?? []), ...this.#added.values()].flatMap((p) =>
        p.formats.map((f) => f.id.toLowerCase()),
      ),
    );
    const order = this.#options.engine?.autoOrder ?? [];
    for (const { name, provider } of this.#options.engine?.list ?? []) {
      if (own.has(name.toLowerCase())) continue;
      const extensions = [...(provider.stringExtensions ?? []), ...(provider.binaryExtensions ?? [])];
      const sniff = EngineSniffers[name];
      const test = provider.isApplicable;
      out.push({
        id: name,
        label: provider.label,
        category: EngineCategories[provider.category ?? ''] ?? 'other',
        extensions,
        binary: !provider.stringExtensions?.length && !!provider.binaryExtensions?.length,
        ...(sniff ? { sniff } : {}),
        rank: order.findIndex((e) => e.name === name),
        ...(test ? { applies: (file: string, head: Uint8Array) => test(getFileNameInfo(file), head) } : {}),
        owner: 'engine',
        state: 'built-in',
      });
    }
    for (const { owner, formats } of this.#options.features ?? []) {
      for (const f of formats) out.push({ ...f, owner, state: 'built-in' });
    }
    const lazy: { owner: string; formats: readonly StructFormat[]; lazy?: boolean }[] = [
      ...(this.#options.lazy ?? []),
      ...[...this.#added].map(([owner, a]) => ({ owner, formats: a.formats, lazy: a.lazy })),
    ];
    for (const { owner, formats, lazy: isLazy = true } of lazy) {
      const state = !isLazy || this.#loaded.has(owner) ? 'loaded' : 'lazy';
      for (const f of formats) out.push({ ...f, owner, state });
    }
    this.#list.set(out);
  }

  /** A lazy part's reader is here now (the extension host): its formats read as `loaded`; the returned undo, `lazy`. */
  markLoaded(owner: string): () => void {
    this.#loaded.add(owner);
    this.refresh();
    return () => {
      if (!this.#loaded.delete(owner)) return;
      this.refresh();
    };
  }

  /**
   * An owner's formats at run time (plugin › Extensions › Mount): a mounted extension's (`lazy: false`), or a mounted
   * stub's until it loads. A format id another owner lists fails `struct.extension.duplicate-format`. Returns the removal.
   */
  add(owner: string, formats: readonly StructFormat[], lazy: boolean): () => void {
    for (const f of formats) {
      // the engine's reader of it is its own (registered by its engine part first)
      const other = this.#list.value.find((x) => x.owner !== 'engine' && x.id.toLowerCase() === f.id.toLowerCase());
      if (other) {
        const code = 'struct.extension.duplicate-format';
        throw codedError(code, codeMessage(code, { name: f.id, a: other.owner, b: owner }), undefined, undefined, {
          name: f.id,
          owners: [other.owner, owner],
        });
      }
    }
    const added = { formats, lazy };
    this.#added.set(owner, added);
    this.refresh();
    return () => {
      if (this.#added.get(owner) !== added) return;
      this.#added.delete(owner);
      this.#loaded.delete(owner);
      this.refresh();
    };
  }

  /** The list, read again first when the engine's readers changed since. */
  #current(): readonly RegisteredFormat[] {
    if ((this.#options.engine?.list.length ?? 0) !== this.#engineCount) this.refresh();
    return this.#list.value;
  }

  get(id: string): RegisteredFormat | undefined {
    const lower = id.toLowerCase();
    return this.#current().find((f) => f.id === id || f.id.toLowerCase() === lower);
  }

  /** The formats reading this extension (lower case, without the dot), in the list's order. */
  byExtension(ext: string): readonly RegisteredFormat[] {
    return this.#current().filter((f) => f.extensions.includes(ext));
  }

  /**
   * Detection (plugin › Loading › Formats): the format given; else the name's extension (`.gz`, `.zip` looked
   * through; several formats on one extension sniffed among themselves); else the first bytes; else
   * `struct.data.unknown-format` listing the known formats (EC-52).
   */
  detect(input: DetectInput): RegisteredFormat {
    const given = input.format && input.format !== 'auto' ? input.format : undefined;
    if (given) {
      const f = this.get(given);
      if (!f) throw this.unknown(`format "${given}"`, given);
      return f;
    }
    if (input.name) {
      const candidates = this.byExtension(this.extensionOf(input.name));
      if (candidates.length === 1) return candidates[0];
      if (candidates.length > 1) {
        const head = input.head;
        if (!head) return candidates[0];
        return this.chooseAmong(candidates, input.name, head) ?? candidates[0];
      }
    }
    if (input.head) {
      const head = input.head;
      const f = this.#current().find((x) => x.sniff?.(head));
      if (f) return f;
    }
    throw this.unknown(input.name ? `"${input.name}"` : 'the data', input.name && this.extensionOf(input.name));
  }

  /**
   * Among the readers of one extension, v5's choice: the engine's readers in its auto order (priority, then
   * registration), the first whose `isApplicable` takes the first bytes (none: it applies); then a feature's by its
   * sniffer.
   */
  chooseAmong(candidates: readonly RegisteredFormat[], name: string, head: Uint8Array): RegisteredFormat | undefined {
    const engine = candidates.filter((f) => f.owner === 'engine').sort((a, b) => (a.rank ?? 0) - (b.rank ?? 0));
    let chosen: RegisteredFormat | undefined;
    for (const f of engine) {
      try {
        if (!f.applies || f.applies(name, head)) {
          chosen = f;
          break;
        }
      } catch {
        // a test that cannot read a prefix (a truncated BinaryCIF) does not apply
      }
    }
    return chosen ?? candidates.find((f) => f.owner !== 'engine' && f.sniff?.(head));
  }

  /**
   * The format before anything is read: the one given, else the one the name tells alone; none when the name has
   * several readers (the first bytes choose among them, `detect` with `head`).
   */
  detectBeforeRead(input: { readonly format?: string; readonly name?: string }): RegisteredFormat | undefined {
    if (input.format && input.format !== 'auto') return this.detect({ format: input.format });
    if (!input.name) return undefined;
    const candidates = this.byExtension(this.extensionOf(input.name));
    return candidates.length === 1 ? candidates[0] : undefined;
  }

  /** The format the name alone tells (one format reads its extension), else none: the first bytes decide. */
  detectByName(name: string): RegisteredFormat | undefined {
    const candidates = this.byExtension(this.extensionOf(name));
    return candidates.length === 1 ? candidates[0] : undefined;
  }

  /** The extension detection reads: `.gz` and `.zip` looked through, lower case. */
  extensionOf(name: string): string {
    return getFileNameInfo(name).ext;
  }

  /** The failure that lists the known formats (EC-52, EC-55); `wanted`: the format's id, or the file's extension. */
  unknown(what: string, wanted?: string) {
    const code = 'struct.data.unknown-format';
    const formats = this.#list.value.map((f) => f.id);
    return codedError(code, codeMessage(code, { what, formats: formats.join(', ') }), undefined, undefined, {
      formats,
      ...(wanted ? { wanted } : {}),
    });
  }

  dispose(): void {
    this.#list.set([]);
  }
}
