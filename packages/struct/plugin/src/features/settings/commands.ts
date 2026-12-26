/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `settings.*` and `storage.*` commands (`_spec/security.md`, Persistence › Privacy): preferences only,
// never an undo step and never safe for a link; all through the storage port, all headless. Forget everything is the
// only one that asks: run without `confirm` it is `invalid` on that field.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type StoreName, StoreNames, type StoredRow, type StructStores } from '../../persistence/stores.js';
import type { CommandRefusal } from '@molstar/ui/commands/types';
import type { StructCommand } from '../../commands/types.js';
import type { SettingsModel } from './settings-model.js';

const preference = (s: StoreName): s is 'settings' | 'keymap' | 'layout' =>
  s === 'settings' || s === 'keymap' || s === 'layout';

/** The commands over one plugin's settings model and stores. */
export function settingsCommands(settings: SettingsModel, stores: StructStores): StructCommand<any, any>[] {
  const areas = () => PD.arrayToOptions(settings.ids as string[]);

  const get: StructCommand<{ area?: string }, object> = {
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

  const set: StructCommand<{ area: string; values: object }> = {
    id: 'settings.set',
    title: 'Change settings',
    category: 'Settings',
    // a preference: no undo step, beside every other run
    effect: 'view',
    params: () => ({
      area: PD.Select<string>(settings.ids[0] ?? '', areas()),
      values: PD.Value<object>({}),
    }),
    // ui's `invalid`, with the specific code and what the field takes
    check: (args): CommandRefusal | undefined => {
      const { area, values } = args as { area: string; values: unknown };
      const e = settings.check(area, values);
      return e ? { message: e.message, code: e.code, ...(e.data !== undefined ? { data: e.data } : {}) } : undefined;
    },
    async run(args) {
      const { changed } = settings.set(args.area, args.values as Readonly<Record<string, unknown>>);
      return { changed, message: changed ? `Settings changed: ${args.area}` : 'Already so' };
    },
  };

  const list: StructCommand<object, readonly StoredRow[]> = {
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
        message:
          stores.keepsAny || (stores.keeps && rows.length)
            ? `${rows.length} kept`
            : 'This viewer keeps nothing between visits',
      };
    },
  };

  const forget: StructCommand<{ store: StoreName; id?: string }> = {
    id: 'storage.forget',
    title: 'Forget',
    category: 'Storage',
    // never undone, and nothing in the scene changes (commands' effects: a preference is `view`)
    effect: 'view',
    params: () => ({
      store: PD.Select<StoreName>('settings', PD.arrayToOptions(StoreNames as StoreName[])),
      id: PD.Text(''),
    }),
    // a preference is one value: an id names nothing in it
    check: (args: { store: StoreName; id?: string }) =>
      args.id && preference(args.store)
        ? { message: `${args.store} keeps no items to forget by id`, code: 'struct.storage.no-items', field: 'id' }
        : undefined,
    async run(args) {
      // an empty id (a form's empty field) is no id: the whole store
      const id = args.id === '' ? undefined : args.id;
      await stores.forget(args.store, id);
      // what is shown is what is kept
      if (preference(args.store) && id === undefined) settings.reset(args.store);
      return { changed: true, message: `Forgot ${id === undefined ? args.store : `${args.store} ${id}`}` };
    },
  };

  const clear: StructCommand<{ confirm?: boolean }> = {
    id: 'storage.clear',
    title: 'Forget everything',
    category: 'Storage',
    // never undone, and nothing in the scene changes (commands' effects: a preference is `view`)
    effect: 'view',
    params: () => ({ confirm: PD.Boolean(false) }),
    check: (args) =>
      args.confirm
        ? undefined
        : {
            message: 'Forget everything asks first: run it with confirm',
            code: 'struct.storage.confirm-required',
            field: 'confirm',
          },
    async run(args) {
      // `check` refuses it first (ui's `invalid`); a run that skipped the check still forgets nothing
      if (!args.confirm) throw new Error('Forget everything asks first: run it with confirm');
      await stores.clear();
      for (const s of ['settings', 'keymap', 'layout'] as const) settings.reset(s);
      return { changed: true, message: 'Forgot everything this viewer kept' };
    },
  };

  return [get, set, list, forget, clear];
}
