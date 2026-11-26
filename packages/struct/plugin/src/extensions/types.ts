/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The extension host's types (plugin › Extensions): what `engineHook` gets (the engine and a registrar that undoes),
// an extension's state as the host lists it, a load's outcome, `plugin.extensions` and the built-in features' port.

import type { ReadonlyState } from '@molstar/core/reactive';
import type { PluginConfigItem } from '@molstar/plugin/config';
import type { PluginContext } from '@molstar/plugin/context';
import type { PluginRegistryEntry, PluginSpec } from '@molstar/plugin/spec';
import type { StructModels } from '../commands/types.js';
import type { StructCatalogCode } from '../reporting/codes.js';
import type { LazyStructExtension, StructExtension } from '../spec.js';
import type { SessionContributions } from './session.js';

/**
 * `engineHook`'s registrar (plugin › Extensions › Engine hook): what it registers on the engine is undone, in reverse,
 * when the extension goes (disposal, unmount, a failed activation).
 */
export interface EngineRegistrar {
  /** Registry entries (formats, representations, themes, properties, transforms), checked by the engine. */
  registryEntry(entry: PluginRegistryEntry | readonly PluginRegistryEntry[]): void;
  /** A dynamic engine behavior, applied in its category; its cell deleted when it goes. */
  behavior(behavior: PluginSpec.Behavior): void;
  /** An engine config item; its earlier value put back when it goes. */
  config<T>(item: PluginConfigItem<T>, value: T): void;
  /** Anything else, with its undo. */
  add(dispose: () => void | Promise<void>): void;
}

/** What `engineHook` gets: the engine, the registrar, the models (plugin › Extensions › Engine hook). */
export interface StructEngineContext {
  readonly engine: PluginContext;
  readonly registrar: EngineRegistrar;
  readonly models: StructModels;
}

/** Where an extension is (plugin › Extensions › Lazy): a stub, loading, loaded, or failed (a later use retries). */
export type ExtensionState = 'stub' | 'loading' | 'loaded' | 'failed';

/** `plugin.extensions.list`: each composed or mounted extension. */
export interface ExtensionInfo {
  readonly id: string;
  readonly title: string;
  /** Declared by a stub (loaded on first use). */
  readonly lazy: boolean;
  /** Mounted on the running plugin (F-COMPOSE-6), not composed. */
  readonly mounted: boolean;
  readonly state: ExtensionState;
  /** Why the last load failed (`failed`). */
  readonly error?: { readonly code: string; readonly message: string };
}

/** A load's outcome: never throws. */
export type ExtensionLoadResult =
  | { readonly ok: true }
  | { readonly ok: false; readonly code: StructCatalogCode; readonly message: string };

/** `plugin.extensions` (plugin › Extensions). */
export interface StructExtensions {
  /** Each composed or mounted extension, reactive: a place's placeholder and Retry read it. */
  readonly list: ReadonlyState<readonly ExtensionInfo[]>;
  /** Loads a lazy one now (what its first use does; Retry after a failure). An eager or loaded one: at once. */
  load(id: string): Promise<ExtensionLoadResult>;
  /**
   * Mounts an extension on the running plugin (F-COMPOSE-6): all or nothing, a lazy one as its stub; rejects with
   * the failure. Resolves with its removal, which undoes what it registered.
   */
  mount(extension: StructExtension | LazyStructExtension): Promise<() => Promise<void>>;
}

/** What built-in features read of the host (`StructFeatureContext.extensions`): a lazy owner's load, the sessions'. */
export interface ExtensionsPort {
  /** Loads the lazy owner of a format, a session kind or a command (EC-54, EC-140); a known loaded one at once. */
  load(owner: string): Promise<ExtensionLoadResult>;
  /**
   * The extensions' session kinds, transformers and v5 translators, and the lazy owners of those not loaded; none
   * before the host is loaded (a composition without extensions, nothing mounted yet).
   */
  readonly session: SessionContributions | undefined;
}
