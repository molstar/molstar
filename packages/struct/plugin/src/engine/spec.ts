/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { PluginConfigItem } from '@molstar/plugin/config';
import { PluginContext } from '@molstar/plugin/context';
import type { PluginRegistryEntry, PluginSpec } from '@molstar/plugin/spec';
import { type CodedError, codedError, wrapEngineError } from './errors.js';

/**
 * The engine spec (plugin › Engine): composed from what each part of the plugin's spec (a feature, an extension) lists
 * in its `engine` entry, in order, and nothing else. The engine's static built-in behaviors (state, representation,
 * camera, misc) and its interactivity and label managers are made by its `init()` in every composition; the dynamic
 * behaviors are only those a part lists, each kept with the parts that list it.
 */
export interface EnginePart {
  readonly id: string;
  readonly engine?: EnginePartEngine;
}

export interface EnginePartEngine {
  readonly registry?: readonly PluginRegistryEntry[];
  readonly behaviors?: readonly PluginSpec.Behavior[];
  readonly config?: readonly (readonly [PluginConfigItem, unknown])[];
}

export interface ComposedEngineSpec {
  readonly spec: PluginSpec;
  /** Each dynamic behavior with the ids of the parts that list it, in the spec's order. */
  readonly behaviors: readonly { readonly id: string; readonly by: readonly string[] }[];
}

export interface ComposeEngineSpecOptions {
  /** The engine's asset manager (the assets port). */
  readonly assetManager?: PluginSpec.AssetManagerFactory;
  /** The last word on the composed spec (`StructPluginSpec.finalize`). */
  readonly finalize?: (spec: PluginSpec) => PluginSpec;
}

/**
 * Composes the engine spec from `parts` in order: registry entries concatenated (one entry object listed by several
 * parts registered once), behaviors deduplicated by transformer (the first part's params; another part listing it
 * with other params fails `struct.compose.engine-conflict`), config items the same (one value per item). A registry
 * conflict between providers is the engine's to find at `init()` (`createEngine`).
 */
export function composeEngineSpec(
  parts: readonly EnginePart[],
  options?: ComposeEngineSpecOptions,
): ComposedEngineSpec {
  const registry: PluginRegistryEntry[] = [];
  const seenEntries = new Set<PluginRegistryEntry>();
  const behaviors = new Map<string, { behavior: PluginSpec.Behavior; by: string[] }>();
  const config = new Map<PluginConfigItem, { value: unknown; by: string }>();

  for (const part of parts) {
    const engine = part.engine;
    if (!engine) continue;
    for (const behavior of engine.behaviors ?? []) {
      const why = Refused[behavior.transformer.definition.name];
      if (why) throw refused(part.id, `'${behavior.transformer.definition.display.name}' behavior`, why);
    }
    for (const entry of engine.registry ?? []) {
      if (seenEntries.has(entry)) continue;
      seenEntries.add(entry);
      registry.push(entry);
    }
    for (const behavior of engine.behaviors ?? []) {
      const id = behavior.transformer.id;
      const existing = behaviors.get(id);
      if (!existing) {
        behaviors.set(id, { behavior, by: [part.id] });
        continue;
      }
      if (!sameParams(existing.behavior.defaultParams, behavior.defaultParams)) {
        throw conflict(`behavior '${id}'`, existing.by[0], part.id);
      }
      existing.by.push(part.id);
    }
    for (const [item, value] of engine.config ?? []) {
      const existing = config.get(item);
      if (existing && !sameParams(existing.value, value)) throw conflict(`config '${item.key}'`, existing.by, part.id);
      if (!existing) config.set(item, { value, by: part.id });
    }
  }

  let spec: PluginSpec = {
    registry,
    behaviors: [...behaviors.values()].map((b) => b.behavior),
    config: [...config].map(([item, { value }]) => [item, value]),
    assetManager: options?.assetManager,
  };
  if (options?.finalize) spec = options.finalize(spec);
  return {
    spec,
    behaviors: [...behaviors].map(([id, { by }]) => ({ id, by })),
  };
}

/**
 * Makes the engine from a composed spec and runs its `init()`. A failure (a registry conflict, a behavior that fails
 * to start) disposes what was made and rejects with `struct.engine.init-failed`, the engine's message as detail.
 */
export async function createEngine(spec: PluginSpec): Promise<PluginContext> {
  let engine: PluginContext | undefined;
  try {
    engine = new PluginContext(spec);
    // a failed init() also rejects `initialized`: the failure is this function's to report
    engine.initialized.catch(() => {});
    await engine.init();
    return engine;
  } catch (e) {
    engine?.dispose();
    throw wrapEngineError(e, 'struct.engine.init-failed', 'The engine could not be created');
  }
}

/**
 * The engine's behaviors a part may not list (plugin › Engine): they act on the pointer and draw the marks, which are
 * the plugin's.
 */
const Refused: Readonly<Record<string, string>> = {
  'representation-highlight-loci':
    "the hover feature's scheduler draws the one highlight (plugin › Interaction › Channels); this one would highlight every pointer move itself",
  'representation-select-loci':
    "the pointer bindings select and the selection's reaction marks (plugin › Selection); this one would select on a click itself",
};

function refused(part: string, what: string, why: string): CodedError {
  return codedError(
    'struct.compose.engine-refused',
    `Part '${part}' lists the engine's ${what}: ${why}`,
    undefined,
    undefined,
    {
      part,
    },
  );
}

function conflict(what: string, a: string, b: string): CodedError {
  return codedError('struct.compose.engine-conflict', `Parts '${a}' and '${b}' set the engine's ${what} differently`);
}

function sameParams(a: unknown, b: unknown) {
  if (Object.is(a, b)) return true;
  try {
    return JSON.stringify(a) === JSON.stringify(b);
  } catch {
    return false;
  }
}
