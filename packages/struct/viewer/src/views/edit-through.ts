/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Transaction, Transactions, TxSent, TxSpec } from '@molstar/ui/commands/transactions';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DeviceParams } from '@molstar/struct-plugin/features/canvas/device';

/**
 * A transaction seen through a mapping (a form's row over a model's field, or a part of one: a cut's scale, a pose's
 * turn): the row's value in, the field's out; its key, phase, gesture and outcome the field's (ui commands §4.8).
 */
export function through<T, U>(tx: Transaction<T>, to: (u: U) => T, from: (t: T) => U): Transaction<U> {
  return {
    get key() {
      return tx.key;
    },
    get gesture() {
      return tx.gesture;
    },
    get base() {
      return from(tx.base);
    },
    get value() {
      return from(tx.value);
    },
    get committed() {
      return from(tx.committed);
    },
    get phase() {
      return tx.phase;
    },
    update: (u) => tx.update(to(u)),
    commit: () => tx.commit(),
    cancel: (reason) => tx.cancel(reason),
    outcome: tx.outcome,
  };
}

/** How long a drag rests before what is slow to make follows it (ms). */
const RestMs = 150;

/** The resting edits open, by key: another begun on the key commits it (ui commands §4.8), so it is let go first. */
const Resting = new WeakMap<Transactions, Map<string, () => void>>();

/**
 * A live transaction whose sends wait until its value rests: the views show each value at once, the engine takes one
 * once a drag pauses, and the last at the release; ended from outside (Undo), it waits no more and sends nothing. For
 * what is made again at each send and cannot follow a drag.
 */
export function restingEdit<T>(transactions: Transactions, spec: TxSpec<T>, ms = RestMs): Transaction<T> {
  const equals = spec.equals ?? Object.is;
  let last = 0;
  let released = false;
  let dropped = false;
  let made = false;
  let wake: (() => void) | undefined;
  let resting = Resting.get(transactions);
  if (!resting) Resting.set(transactions, (resting = new Map()));
  const open = resting;
  open.get(spec.key)?.();
  const rest = async () => {
    for (;;) {
      // ended by somebody else (Undo, the plugin gone): a cancel
      if (!released && tx.phase !== 'open') dropped = released = true;
      const left = last + ms - performance.now();
      if (released || left <= 0) return;
      await new Promise<void>((resolve) => {
        const timer = setTimeout(() => wake?.(), left);
        const off = transactions.state(spec.key).listen(() => tx.phase !== 'open' && wake?.());
        wake = () => {
          wake = undefined;
          clearTimeout(timer);
          off();
          resolve();
        };
      });
    }
  };
  const tx = transactions.begin<T>({
    ...spec,
    live: true,
    send: async (value, options) => {
      // (the value before: what a cancel puts back, once anything was sent)
      if (equals(value, tx.base)) {
        if (!made) return { ok: true };
      } else {
        await rest();
        // a newer one is next, or none is wanted any more
        if (dropped || !equals(value, tx.value)) return { ok: true };
      }
      made = true;
      return spec.send(value, options);
    },
  });
  const release = () => {
    released = true;
    wake?.();
  };
  open.set(spec.key, release);
  void tx.outcome.then(() => open.get(spec.key) === release && open.delete(spec.key));
  const same = through<T, T>(
    tx,
    (v) => v,
    (v) => v,
  );
  return Object.defineProperties({} as Transaction<T>, {
    ...Object.getOwnPropertyDescriptors(same),
    update: {
      value: (v: T) => {
        last = performance.now();
        tx.update(v);
      },
    },
    commit: {
      value: () => {
        release();
        return tx.commit();
      },
    },
    cancel: {
      value: (reason?: string) => {
        dropped = true;
        release();
        return tx.cancel(reason);
      },
    },
  });
}

/** The plugin's commands as a transaction's send runs them (as the person's, with the transaction's gesture). */
interface PersonRun {
  run(id: string, args: object, options: { origin: 'person'; gesture?: string }): Promise<TxSent>;
}

/**
 * A setting as a transaction (`setting:<area>/<key>`): `settings.set { area, values: { [key] } }`, a preference (no
 * step). Every view of one setting (the canvas card's This device, Settings) edits one key, so both show one value.
 */
export function settingEdit(
  plugin: { readonly commands: { readonly transactions: Transactions } },
  area: string,
  key: string,
  read: ReadonlyState<unknown>,
): Transaction<unknown> {
  return plugin.commands.transactions.begin<unknown>({
    key: `setting:${area}/${key}`,
    read,
    label: 'Settings',
    send: (value, { gesture }) =>
      (plugin.commands as unknown as PersonRun).run(
        'settings.set',
        { area, values: { [key]: value } },
        { origin: 'person', gesture },
      ),
  });
}

/** This device's settings as shown: the stored ones over the defaults (a row never stored reads its default). */
export function deviceValues(device: object): Record<string, unknown> {
  return { ...PD.getDefaultValues(DeviceParams), ...device } as Record<string, unknown>;
}

/**
 * A device row's edit (`setting:device/<key>`), its read the shown value (`deviceValues`): the canvas card's This
 * device and Settings make it alike, so a never-stored row's cancel puts its default back, not nothing.
 */
export function deviceEdit(plugin: StructPlugin, key: string): Transaction<unknown> {
  const device = plugin.models.settings.device;
  return settingEdit(
    plugin,
    'device',
    key,
    derive(device, (d) => deviceValues(d)[key]),
  );
}

/** A form path's top-level name (a flat form's row: its param's key). */
export function topName(path: string): string {
  const slash = path.indexOf('/');
  const top = slash < 0 ? path : path.slice(0, slash);
  const colon = top.indexOf(':');
  return colon < 0 ? top : top.slice(0, colon);
}
