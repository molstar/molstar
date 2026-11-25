/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Settings and storage, as the always-on part of the composition wires them: the stores over the storage port, the
// settings model over the composed areas (each feature's `settings` params, the device's, keys, layout), and their
// commands. Creation awaits `load` before the plugin resolves; disposal lets go of the persist key.

import type { StructStorage } from '../../persistence/storage.js';
import { type PersistConfig, type StorageIssue, StructStores } from '../../persistence/stores.js';
import { settingsCommands } from './commands.js';
import type { FeatureCommand, FeatureIssue } from './seam.js';
import { KeysArea, LayoutArea, type SettingsArea, SettingsModel } from './settings-model.js';

export interface SettingsPart {
  readonly stores: StructStores;
  readonly settings: SettingsModel;
  readonly commands: readonly FeatureCommand<any, any>[];
  /** Reads what is kept into the running values. */
  load(): Promise<void>;
  /** Resolves when what was pending is written and the persist key is free. */
  dispose(): Promise<void>;
}

/**
 * The settings part of one plugin: `options.storage` and `options.persistKey` (the plugin keeps nothing by default),
 * `config.persist`, and the composed areas (keys and layout are always there).
 */
export function createSettings(options: {
  areas?: readonly SettingsArea[];
  storage?: StructStorage;
  persistKey?: string;
  config?: PersistConfig;
  report?: (issue: FeatureIssue | StorageIssue) => void;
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
  const settings = new SettingsModel([...(options.areas ?? []), KeysArea, LayoutArea], stores, options.report);
  return {
    stores,
    settings,
    commands: settingsCommands(settings, stores),
    load: () => settings.load(),
    dispose() {
      settings.dispose();
      return stores.dispose();
    },
  };
}

export { KeysArea, LayoutArea, type SettingsArea, SettingsModel } from './settings-model.js';
