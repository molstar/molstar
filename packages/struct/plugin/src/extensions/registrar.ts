/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The engine registrar (plugin › Extensions › Engine hook): the one route from an extension to the engine at run time.
// Registry entries through the engine's `register` (checked, undone exactly), dynamic behaviors as cells of the
// behavior tree, config items with their earlier values; each undone in reverse when the extension goes.

import type { PluginConfigItem } from '@molstar/plugin/config';
import type { PluginContext } from '@molstar/plugin/context';
import type { PluginRegistryEntry, PluginSpec } from '@molstar/plugin/spec';
import { PluginBehavior } from '@molstar/plugin/behavior/behavior';
import type { EnginePartEngine } from '../engine/spec.js';
import type { EngineRegistrar } from './types.js';

export interface EngineRegistration {
  readonly registrar: EngineRegistrar;
  /** What the registrar queued (a behavior's cell is applied asynchronously), done or failed. */
  settled(): Promise<void>;
  /** Everything it registered, undone in reverse; twice is once. */
  undo(): Promise<void>;
}

/** A registrar over `engine`; its undo takes back exactly what went through it. */
export function engineRegistration(engine: PluginContext): EngineRegistration {
  const undos: (() => void | Promise<void>)[] = [];
  let pending: Promise<void> = Promise.resolve();
  const behaviors = engine.state.behaviors;
  const registrar: EngineRegistrar = {
    registryEntry(entry: PluginRegistryEntry | readonly PluginRegistryEntry[]) {
      undos.push(engine.register(entry));
    },
    behavior(b: PluginSpec.Behavior) {
      const ref = b.transformer.id;
      pending = pending.then(async () => {
        const tree = behaviors.build();
        tree.to(PluginBehavior.getCategoryId(b.transformer)).apply(b.transformer, b.defaultParams, { ref });
        await engine.runTask(behaviors.updateTree(tree, { doNotUpdateCurrent: true, doNotLogTiming: true }));
        const cell = behaviors.cells.get(ref);
        undos.push(async () => {
          if (!behaviors.cells.has(ref)) return;
          await engine.runTask(behaviors.updateTree(behaviors.build().delete(ref), { doNotLogTiming: true }));
        });
        if (cell?.status === 'error') throw new Error(cell.errorText ?? `The engine behavior ${ref} failed`);
      });
    },
    config<T>(item: PluginConfigItem<T>, value: T) {
      undos.push(setConfig(engine, item, value));
    },
    add(dispose) {
      undos.push(dispose);
    },
  };
  let undone = false;
  return {
    registrar,
    settled: () => pending,
    async undo() {
      if (undone) return;
      undone = true;
      await pending.catch(() => {});
      for (let i = undos.length - 1; i >= 0; i--) {
        try {
          await undos[i]();
        } catch {
          // the rest still goes
        }
      }
    },
  };
}

/**
 * Each engine's config items set through registrars: a stack per item over the value before the first, so the undo of
 * one extension's value leaves a later one's in place, and the last undo puts back what was there before any.
 */
const ConfigStacks = new WeakMap<PluginContext, Map<PluginConfigItem, { base: unknown; set: { value: unknown }[] }>>();

function setConfig<T>(engine: PluginContext, item: PluginConfigItem<T>, value: T): () => void {
  let stacks = ConfigStacks.get(engine);
  if (!stacks) ConfigStacks.set(engine, (stacks = new Map()));
  let stack = stacks.get(item);
  if (!stack) stacks.set(item, (stack = { base: engine.config.get(item), set: [] }));
  const mine = { value };
  stack.set.push(mine);
  engine.config.set(item, value);
  const own = stack;
  return () => {
    const at = own.set.indexOf(mine);
    if (at < 0) return;
    own.set.splice(at, 1);
    const top = own.set.at(-1);
    engine.config.set(item, (top ? top.value : own.base) as T);
    if (!top) stacks.delete(item);
  };
}

/** An extension's declarative `engine` part, through the registrar (a lazy or mounted one: after the engine exists). */
export function registerEngine(registrar: EngineRegistrar, engine: EnginePartEngine | undefined): void {
  if (!engine) return;
  if (engine.registry?.length) registrar.registryEntry(engine.registry);
  for (const b of engine.behaviors ?? []) registrar.behavior(b);
  for (const [item, value] of engine.config ?? []) registrar.config(item, value);
}
