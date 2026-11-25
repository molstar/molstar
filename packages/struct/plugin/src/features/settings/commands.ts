/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `settings.*` and `storage.*` commands (`_spec/README.md`, Persistence › Privacy; Settings): preferences only,
// never an undo step and never safe for a link; all through the storage port, all headless. Forget everything is the
// only one that asks: run without `confirm` it is `invalid` on that field.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type StoreName, StoreNames, type StoredRow, type StructStores } from '../../persistence/stores.js';
import { type FeatureCommand, FeatureError } from './seam.js';
import type { SettingsModel } from './settings-model.js';

const preference = (s: StoreName): s is 'settings' | 'keymap' | 'layout' =>
  s === 'settings' || s === 'keymap' || s === 'layout';

/** The commands over one plugin's settings model and stores. */
export function settingsCommands(settings: SettingsModel, stores: StructStores): FeatureCommand<any, any>[] {
  const areas = () => PD.arrayToOptions(settings.ids as string[]);

  const get: FeatureCommand<{ area?: string }, object> = {
    id: 'settings.get',
    title: 'Get settings',
    category: 'Settings',
    effect: 'read',
    record: false,
    params: () => ({ area: PD.Select<string>(settings.ids[0] ?? '', areas()) }),
    async run(args) {
      return { data: settings.get(args.area), changed: false };
    },
  };

  const set: FeatureCommand<{ area: string; values: object }> = {
    id: 'settings.set',
    title: 'Change settings',
    category: 'Settings',
    // a preference: no undo step, beside every other run
    effect: 'view',
    params: () => ({
      area: PD.Select<string>(settings.ids[0] ?? '', areas()),
      values: PD.Value<object>({}),
    }),
    check: (args) => settings.check(args.area, args.values)?.message,
    async run(args) {
      const { changed } = settings.set(args.area, args.values as Readonly<Record<string, unknown>>);
      return { changed, message: changed ? `Settings changed: ${args.area}` : 'Already so' };
    },
  };

  const list: FeatureCommand<object, readonly StoredRow[]> = {
    id: 'storage.list',
    title: 'What this viewer keeps',
    category: 'Storage',
    effect: 'read',
    record: false,
    async run() {
      const rows = await stores.list();
      return {
        data: rows,
        changed: false,
        message: stores.keeps ? `${rows.length} kept` : 'This viewer keeps nothing between visits',
      };
    },
  };

  const forget: FeatureCommand<{ store: StoreName; id?: string }> = {
    id: 'storage.forget',
    title: 'Forget',
    category: 'Storage',
    effect: 'output',
    params: () => ({
      store: PD.Select<StoreName>('settings', PD.arrayToOptions(StoreNames as StoreName[])),
      id: PD.Text(''),
    }),
    async run(args) {
      await stores.forget(args.store, args.id);
      // what is shown is what is kept
      if (preference(args.store)) settings.reset(args.store);
      return { changed: true, message: `Forgot ${args.id === undefined ? args.store : `${args.store} ${args.id}`}` };
    },
  };

  const clear: FeatureCommand<{ confirm?: boolean }> = {
    id: 'storage.clear',
    title: 'Forget everything',
    category: 'Storage',
    effect: 'output',
    params: () => ({ confirm: PD.Boolean(false) }),
    check: (args) => (args.confirm ? undefined : 'Forget everything asks first: run it with confirm'),
    async run(args) {
      if (!args.confirm)
        throw new FeatureError('struct.storage.confirm', 'Forget everything asks first: run it with confirm', {
          field: 'confirm',
          allowed: ['true'],
        });
      await stores.clear();
      for (const s of ['settings', 'keymap', 'layout'] as const) settings.reset(s);
      return { changed: true, message: 'Forgot everything this viewer kept' };
    },
  };

  return [get, set, list, forget, clear];
}
