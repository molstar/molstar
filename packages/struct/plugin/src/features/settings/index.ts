/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Settings and storage, as the always-on part of the composition wires them: the stores over the storage port, the
// settings model over the composed areas (each feature's `settings` params, the device's, layout, the behaviors'
// person layer: plugin › Behaviors › Layers), and their commands. Creation awaits `load` before the plugin resolves;
// disposal lets go of the persist key.

import type { StructPluginConfig } from '../../config.js';
import type { StructStorage } from '../../persistence/storage.js';
import type { StructFeature } from '../../spec.js';
import { type PersistConfig, type StorageIssue, StructStores } from '../../persistence/stores.js';
import { BehaviorsArea } from '../../behaviors/commands.js';
import { settingsCommands } from './commands.js';
import type { StructCommand } from '../../commands/types.js';
import { codeMessage } from '../../reporting/codes.js';
import { codedError } from '../../reporting/errors.js';
import type { StructIssue } from '../../reporting/log.js';
import { LayoutArea, type SettingsArea, SettingsModel } from './settings-model.js';

export interface SettingsPart {
  readonly stores: StructStores;
  readonly settings: SettingsModel;
  readonly commands: readonly StructCommand<any, any>[];
  /** Reads what is kept into the running values. */
  load(): Promise<void>;
  /** Resolves when what was pending is written and the persist key is free. */
  dispose(): Promise<void>;
}

/**
 * The settings part of one plugin: `options.storage` and `options.persistKey` (the plugin keeps nothing by default),
 * `config.persist`, and the composed areas (layout and the behaviors' are always there).
 */
export function createSettings(options: {
  areas?: readonly SettingsArea[];
  storage?: StructStorage;
  persistKey?: string;
  config?: PersistConfig;
  /** `config.settings.overrides`: a host's values for the run, by area. */
  overrides?: Readonly<Record<string, Readonly<Record<string, unknown>>>>;
  report?: (issue: StructIssue | StorageIssue) => void;
  now?: () => number;
  schedule?: (fn: () => void, ms: number) => () => void;
}): SettingsPart {
  const stores = new StructStores({
    ...(options.storage ? { storage: options.storage } : {}),
    ...(options.persistKey !== undefined ? { persistKey: options.persistKey } : {}),
    ...(options.config ? { config: options.config } : {}),
    ...(options.report ? { report: options.report } : {}),
    ...(options.now ? { now: options.now } : {}),
    ...(options.schedule ? { schedule: options.schedule } : {}),
  });
  const settings = new SettingsModel(
    [...(options.areas ?? []), LayoutArea, BehaviorsArea],
    stores,
    options.report,
    options.overrides,
  );
  return {
    stores,
    settings,
    commands: settingsCommands(settings, stores),
    load: async () => {
      stores.claim();
      try {
        await settings.load();
      } catch (e) {
        // a load that throws lets go of the key (and the watcher) before creation fails
        await stores.dispose();
        throw e;
      }
    },
    dispose() {
      settings.dispose();
      return stores.dispose();
    },
  };
}

export { LayoutArea, type SettingsArea, SettingsModel } from './settings-model.js';

declare module '../../commands/types.js' {
  interface StructModels {
    /** The settings by area, kept as preferences (plugin › Persistence › Privacy). */
    readonly settings: SettingsModel;
  }
}

/** Each plugin's part, by its composed config (one object per plugin). */
const Parts = new WeakMap<StructPluginConfig, SettingsPart>();

/** The stores of the plugin composed with `config` (what another built-in feature keeps items in: saved presets). */
export function storesOf(config: StructPluginConfig): StructStores | undefined {
  return Parts.get(config)?.stores;
}

/**
 * The settings feature: the stores over `ctx.storage` and `ctx.persistKey`, the settings model over the composed
 * features' `settings` params (keys and layout always), the `settings.*` and `storage.*` commands; what is kept is read
 * in `init`, before creation resolves.
 */
export const Settings: StructFeature = {
  id: 'settings',
  title: 'Settings',
  models(ctx) {
    const areas = ctx.composed.flatMap((f) =>
      f.settings ? [{ id: f.settingsArea ?? f.id, title: f.title, params: f.settings }] : [],
    );
    // two features naming one area would merge their settings unseen
    const twice = areas.find((a, i) => areas.findIndex((b) => b.id === a.id) !== i);
    if (twice) {
      const code = 'struct.compose.duplicate-settings-area';
      throw codedError(code, codeMessage(code, { area: twice.id }), undefined, undefined, { area: twice.id });
    }
    const part = createSettings({
      areas,
      storage: ctx.storage,
      ...(ctx.persistKey !== undefined ? { persistKey: ctx.persistKey } : {}),
      config: ctx.config.persist,
      overrides: ctx.config.settings.overrides,
      report: (issue) => ctx.report(issue as StructIssue),
    });
    Parts.set(ctx.config, part);
    // the context's settings read the running values (they were the params' defaults until now)
    for (const id of part.settings.ids)
      Object.defineProperty(ctx.settings, id, {
        get: () => part.settings.get(id),
        enumerable: true,
        configurable: true,
      });
    return { settings: part.settings };
  },
  commands: (ctx) => Parts.get(ctx.config)?.commands ?? [],
  async init(ctx) {
    const part = Parts.get(ctx.config);
    if (!part) return undefined;
    const dispose = async () => {
      await part.dispose();
      Parts.delete(ctx.config);
    };
    // the key is claimed in `load`, released by it when it throws; after it, by this disposal
    try {
      await part.load();
    } catch (e) {
      Parts.delete(ctx.config);
      throw e;
    }
    return dispose;
  },
};
