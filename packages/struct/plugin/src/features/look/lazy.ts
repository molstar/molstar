/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the look registers with the engine only when first used (plugin › Presets › Wrapped, plugin › Themes): the
// representation types and color themes beyond what the representations bring, each a chunk loaded by `import()` and
// registered through the engine's `register`, taken out at disposal. Why: the minimal bundle carries none of them.

import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { PluginContext } from '@molstar/plugin/context';
import type { PluginRegistryEntry } from '@molstar/plugin/spec';

type Load = () => Promise<PluginRegistryEntry>;

/** A representation type loaded on first use: what the catalog lists before (its name and label). */
export interface LazyRepresentation {
  readonly label: string;
  readonly load: Load;
}

const repr = (label: string, load: Load): LazyRepresentation => ({ label, load });

/**
 * Representation types a preset or a form may name, loaded on first use: v5's registry
 * (`DefaultStructureRepresentations`) beyond the three the representation feature brings (cartoon, ball and stick,
 * spacefill), each with v5's entry (its default themes); the extensions' own are theirs. A test holds it to v5's.
 */
export const LazyRepresentations: Readonly<Record<string, LazyRepresentation>> = {
  backbone: repr('Backbone', async () => (await import('@molstar/plugin/registry/structure/backbone')).Backbone),
  'blob-surface': repr(
    'Blob Surface',
    async () => (await import('@molstar/plugin/registry/structure/blob-surface')).BlobSurface,
  ),
  carbohydrate: repr(
    'Carbohydrate',
    async () => (await import('@molstar/plugin/registry/structure/carbohydrate')).Carbohydrate,
  ),
  ellipsoid: repr('Ellipsoid', async () => (await import('@molstar/plugin/registry/structure/ellipsoid')).Ellipsoid),
  'gaussian-surface': repr(
    'Gaussian Surface',
    async () => (await import('@molstar/plugin/registry/structure/gaussian-surface')).GaussianSurface,
  ),
  'gaussian-volume': repr(
    'Gaussian Volume',
    async () => (await import('@molstar/plugin/registry/structure/gaussian-volume')).GaussianVolume,
  ),
  label: repr('Label', async () => (await import('@molstar/plugin/registry/structure/label')).Label),
  line: repr('Line', async () => (await import('@molstar/plugin/registry/structure/line')).Line),
  'molecular-surface': repr(
    'Molecular Surface',
    async () => (await import('@molstar/plugin/registry/structure/molecular-surface')).MolecularSurface,
  ),
  orientation: repr(
    'Orientation',
    async () => (await import('@molstar/plugin/registry/structure/orientation')).Orientation,
  ),
  plane: repr('Plane', async () => (await import('@molstar/plugin/registry/structure/plane')).Plane),
  point: repr('Point', async () => (await import('@molstar/plugin/registry/structure/point')).Point),
  polyhedron: repr(
    'Polyhedron',
    async () => (await import('@molstar/plugin/registry/structure/polyhedron')).Polyhedron,
  ),
  putty: repr('Putty', async () => (await import('@molstar/plugin/registry/structure/putty')).Putty),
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

/** A lazy extension's color theme, listed by its stub: its owner's load registers it. */
export interface ExtensionTheme {
  readonly name: string;
  readonly label: string;
  readonly category: string;
  /** Where it applies, read cheaply before its extension loads (none: offered everywhere, refused in words where not). */
  readonly applies?: (structure: Structure) => boolean;
  readonly owner: string;
}

/** Names a document uses, by kind: what `LookRegistry.names` registers. */
export interface LookNames {
  readonly representations?: readonly string[];
  readonly colorThemes?: readonly string[];
  readonly sizeThemes?: readonly string[];
  /** Color themes of volume representations (the volume scope's registry). */
  readonly volumeColorThemes?: readonly string[];
}

/** One plugin's registrations made on demand: each key loaded and registered once, all taken out at disposal. */
export class LookRegistry {
  readonly #loaded = new Map<string, Promise<void>>();
  readonly #undo: (() => void)[] = [];
  #disposed = false;

  constructor(
    private readonly engine: PluginContext,
    /** The lazy extensions' themes (their stubs'): a name of these loads its owner. */
    readonly extensionThemes: readonly ExtensionTheme[] = [],
    private readonly loadOwner: (owner: string) => Promise<void> = async () => {},
  ) {}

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
    if (!registry.has(type) && LazyRepresentations[type])
      await this.ensure(`repr:${type}`, LazyRepresentations[type].load);
    return registry.has(type);
  }

  /** A color theme, registered if it is a lazy one; whether it is there now. */
  async theme(name: string): Promise<boolean> {
    const registry = this.engine.representation.structure.themes.colorThemeRegistry;
    if (!registry.has(name) && LazyThemes[name]) await this.ensure(`theme:${name}`, LazyThemes[name].load);
    const owner = !registry.has(name) && this.extensionThemes.find((t) => t.name === name)?.owner;
    if (owner) await this.loadOwner(owner).catch(() => undefined);
    return registry.has(name);
  }

  /**
   * The names a document uses (plugin › Themes › On demand), each registered if it can be (`names.ts`, a chunk of its
   * own); a name unknown, or whose chunk failed, is left to the engine's default. Returns the names still missing.
   */
  async names(names: LookNames): Promise<string[]> {
    return (await import('./names.js')).resolveNames(this, this.engine, names);
  }

  dispose() {
    this.#disposed = true;
    for (const undo of this.#undo.splice(0).reverse()) undo();
  }
}
