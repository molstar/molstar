/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The wrapped Mol* plugin engine's types, opaque: the storybook package depends on no engine package, and the public
// API names these only where an extension or a feature reaches the engine (the `engine` entry and `engineHook`), or
// behind the `loci` entry. Follows the plugin-context design and the composition design (Guardrail 1: the engine is
// private).

/** An engine registry entry: a format, transform, representation, theme, preset or custom property provider. */
export interface PluginRegistryEntry {
  readonly __engine: 'registry-entry';
}

/** One of the engine's dynamic behaviors (the engine spec's `PluginSpec.Behavior`). */
export interface EngineBehavior {
  readonly __engine: 'behavior';
}

/** An engine configuration item (`PluginConfigItem`). */
export interface EngineConfigItem<T = unknown> {
  readonly __engine: 'config-item';
  readonly defaultValue: T;
}

/** The composed engine spec (`PluginSpec`), seen only by `StructPluginSpec.finalize`. */
export interface EnginePluginSpec {
  readonly __engine: 'plugin-spec';
}

/** The engine itself (`PluginContext`): given to built-in features and to `engineHook` only. */
export interface EnginePluginContext {
  readonly __engine: 'plugin-context';
}

/** A MolViewSpec runtime extension, registered through `engineHook`'s registrar. */
export interface MvsLoadingExtension {
  readonly __engine: 'mvs-extension';
}

/** An engine custom-property provider (a computed or fetched property). */
export interface CustomPropertyEntry {
  readonly __engine: 'custom-property';
  readonly id: string;
}

/** `@molstar/model`'s Loci: made only by the `loci` entry, never stored or exchanged. */
export interface Loci {
  readonly __engine: 'loci';
}

/** `@molstar/model`'s element bundle: exact atoms of one structure version, serializable. */
export interface ElementBundle {
  readonly __engine: 'element-bundle';
}

/** A compiled MolScript expression, as JSON. */
export interface MolScriptExpression {
  readonly __engine: 'molscript-expression';
}
