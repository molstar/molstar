/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the look registers with the engine only when first used (plugin › Presets › Wrapped, plugin › Themes): the
// representation types and color themes beyond what the representations bring, each a chunk loaded by `import()` and
// registered through the engine's `register`, taken out at disposal. Why: the minimal bundle carries none of them.

import type { PluginContext } from '@molstar/plugin/context';
import type { PluginRegistryEntry } from '@molstar/plugin/spec';

type Load = () => Promise<PluginRegistryEntry>;

/** Representation types a preset may name, loaded on first use. */
export const LazyRepresentations: Readonly<Record<string, Load>> = {
  line: async () => (await import('@molstar/plugin/registry/structure/line')).Line,
  carbohydrate: async () => (await import('@molstar/plugin/registry/structure/carbohydrate')).Carbohydrate,
};

/** A color theme loaded on first use: what the catalog lists before (its name, label and category). */
export interface LazyTheme {
  readonly label: string;
  readonly category: string;
  readonly load: Load;
}

const theme =
  (load: () => Promise<unknown>): Load =>
  async () => ({
    structure: { themes: { color: [(await load()) as never] } },
  });

export const LazyThemes: Readonly<Record<string, LazyTheme>> = {
  'residue-name': {
    label: 'Residue Name',
    category: 'Residue Property',
    load: theme(async () => (await import('@molstar/graphics/theme/color/residue-name')).ResidueNameColorThemeProvider),
  },
  'secondary-structure': {
    label: 'Secondary Structure',
    category: 'Residue Property',
    load: theme(
      async () =>
        (await import('@molstar/graphics/theme/color/secondary-structure')).SecondaryStructureColorThemeProvider,
    ),
  },
  'sequence-id': {
    label: 'Sequence Id',
    category: 'Residue Property',
    load: theme(async () => (await import('@molstar/graphics/theme/color/sequence-id')).SequenceIdColorThemeProvider),
  },
  uncertainty: {
    label: 'Uncertainty/Disorder',
    category: 'Atom Property',
    load: theme(async () => (await import('@molstar/graphics/theme/color/uncertainty')).UncertaintyColorThemeProvider),
  },
};

/** Names a document uses, by kind: what `LookRegistry.names` registers. */
export interface LookNames {
  readonly representations?: readonly string[];
  readonly colorThemes?: readonly string[];
}

/** One plugin's registrations made on demand: each key loaded and registered once, all taken out at disposal. */
export class LookRegistry {
  readonly #loaded = new Map<string, Promise<void>>();
  readonly #undo: (() => void)[] = [];
  #disposed = false;

  constructor(private readonly engine: PluginContext) {}

  /** Loads and registers `key`'s entry once; later calls wait for the first. */
  ensure(key: string, load: Load): Promise<void> {
    let p = this.#loaded.get(key);
    if (!p) {
      p = load().then((entry) => {
        if (this.#disposed) return;
        this.#undo.push(this.engine.register(entry));
      });
      // a failed load may be tried again
      p.catch(() => this.#loaded.delete(key));
      this.#loaded.set(key, p);
    }
    return p;
  }

  /** A representation type, registered if it is a lazy one; whether it is there now. */
  async representation(type: string): Promise<boolean> {
    const registry = this.engine.representation.structure.registry;
    if (!registry.has(type) && LazyRepresentations[type]) await this.ensure(`repr:${type}`, LazyRepresentations[type]);
    return registry.has(type);
  }

  /** A color theme, registered if it is a lazy one; whether it is there now. */
  async theme(name: string): Promise<boolean> {
    const registry = this.engine.representation.structure.themes.colorThemeRegistry;
    if (!registry.has(name) && LazyThemes[name]) await this.ensure(`theme:${name}`, LazyThemes[name].load);
    return registry.has(name);
  }

  /**
   * The names a document uses (plugin › Themes › On demand), each registered if it can be: a lazy representation or
   * theme, else one of the engine's other color themes (`engine-themes.ts`, loaded with the first such name). An
   * unknown name is left to the engine (its registry's default, with its warning). Returns the names still missing.
   */
  async names(names: LookNames): Promise<string[]> {
    const colors = this.engine.representation.structure.themes.colorThemeRegistry;
    const missing: string[] = [];
    await Promise.all([
      ...(names.representations ?? []).map(async (type) => {
        if (!(await this.representation(type))) missing.push(type);
      }),
      ...(names.colorThemes ?? []).map(async (name) => {
        if (await this.theme(name)) return;
        const load = (await import('./engine-themes.js')).EngineColorThemes[name];
        if (load) await this.ensure(`theme:${name}`, load);
        if (!colors.has(name)) missing.push(name);
      }),
    ]);
    return missing;
  }

  dispose() {
    this.#disposed = true;
    for (const undo of this.#undo.splice(0).reverse()) undo();
  }
}
