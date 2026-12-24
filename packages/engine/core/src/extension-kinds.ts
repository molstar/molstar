/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Subject } from 'rxjs';
import type { PluginRegistryEntry } from '@molstar/engine/spec';

/** A provider of an extension kind (`PluginRegistryEntry.kinds`): data, told apart by its `id` */
export interface PluginExtensionProvider {
  readonly id: string;
}

/**
 * A kind of provider an extension adds to the registry contract (`PluginRegistryEntry.kinds`), defined once at
 * import (`definePluginExtensionKind`), as transformers are. Plugin core counts its providers per plugin, finds their
 * conflicts with the rest of a registration and undoes them; the kind only says which providers it refuses
 * (`validate`) and what its providers make (`derive`: an entry, registered by core as any entry). Both are pure
 * functions. A kind without `derive` is a list its consumer reads (`PluginContext.extensionProviders`)
 */
export interface PluginExtensionKind<P extends PluginExtensionProvider = PluginExtensionProvider> {
  readonly id: string;
  /** what a conflict message calls its providers */
  readonly label: string;
  /** why `provider` cannot be used, where it cannot */
  validate?(provider: P): string | undefined;
  /**
   * what the plugin's providers of the kind make, in the order registered: an entry (e.g. a canvas effect of them),
   * made again on every change of the list and put in place of the last one atomically, with the registration
   */
  derive?(providers: readonly P[]): PluginRegistryEntry;
}

const Kinds = new Map<string, PluginExtensionKind<any>>();

/** Defines `kind`, at import: again with the same object nothing; another kind of its id an error */
export function definePluginExtensionKind<P extends PluginExtensionProvider>(kind: PluginExtensionKind<P>) {
  const defined = Kinds.get(kind.id);
  if (defined && defined !== kind) throw new Error(`Plugin extension kind '${kind.id}' is already defined.`);
  Kinds.set(kind.id, kind);
  return kind;
}

/** The kind of `id`, where its module defined it */
export function getPluginExtensionKind(id: string): PluginExtensionKind<any> | undefined {
  return Kinds.get(id);
}

/**
 * The providers of the extension kinds of a plugin (`PluginContext.extensionProviders`), registered by its entries: per kind,
 * counted by identity, in the order registered
 */
export class ExtensionProviders {
  private readonly counts = new Map<string, Map<PluginExtensionProvider, number>>();
  /** a kind's list changed (once per registration or undo), by its id */
  readonly changed = new Subject<string>();

  /** The providers of `kind` (or of its id), in the order registered */
  get<P extends PluginExtensionProvider>(kind: PluginExtensionKind<P> | string): readonly P[] {
    const counts = this.counts.get(typeof kind === 'string' ? kind : kind.id);
    return counts ? ([...counts.keys()] as P[]) : [];
  }

  /** The provider of `kind` listed under `id`, where there is one */
  find(kind: string, id: string): PluginExtensionProvider | undefined {
    for (const p of this.counts.get(kind)?.keys() ?? []) if (p.id === id) return p;
    return undefined;
  }

  /**
   * The providers of `kind` after `added` were added and `removed` removed (each once, counted as `add` and `remove`
   * would), without changing anything
   */
  listAfter(
    kind: string,
    added: readonly PluginExtensionProvider[],
    removed: readonly PluginExtensionProvider[],
  ): readonly PluginExtensionProvider[] {
    const counts = new Map(this.counts.get(kind));
    for (const p of added) counts.set(p, (counts.get(p) ?? 0) + 1);
    for (const p of removed) {
      const n = counts.get(p) ?? 0;
      if (n > 1) counts.set(p, n - 1);
      else counts.delete(p);
    }
    return [...counts.keys()];
  }

  /** @internal registered by `PluginContext.register` */
  add(kind: string, provider: PluginExtensionProvider) {
    let counts = this.counts.get(kind);
    if (!counts) this.counts.set(kind, (counts = new Map()));
    counts.set(provider, (counts.get(provider) ?? 0) + 1);
  }

  /** @internal removed by the undo of `PluginContext.register`; an unknown provider nothing */
  remove(kind: string, provider: PluginExtensionProvider) {
    const counts = this.counts.get(kind);
    const n = counts?.get(provider);
    if (!counts || n === undefined) return;
    if (n > 1) counts.set(provider, n - 1);
    else counts.delete(provider);
  }
}
