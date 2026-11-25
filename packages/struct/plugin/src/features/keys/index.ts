/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The keys (plugin › Keys): `core.behavior.keys` runs the command a key gives in the nearest scope, its params the
// table over the commands' own keys (a host's `update`, a person's remap of origin `person`, kept in `settings`, merged
// by entry, `null` removing); `plugin.models.keys` lists the keymap and its conflicts for Help. Keys are the plugin's,
// DOM-free: the viewer forwards a focused viewer's keydowns to the key input. A key the behavior does not take is a
// `key` event. A default key to a command the composition lacks is skipped silently; a host's or a person's is said
// once (EC-390).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { BehaviorParams, BehaviorsModel, KeyTable, StructBehavior } from '../../behaviors/types.js';
import type { StructCommandManager } from '../../commands/table.js';
import { codeMessage } from '../../reporting/codes.js';
import { buildKeymap, candidates, type Keymap, keyId, typesNoText } from './keymap.js';

export { DefaultKeys, type KeyBinding, type KeyConflict, type Keymap, keyId } from './keymap.js';

declare module '../../behaviors/types.js' {
  interface StructBehaviorTable {
    /** The keys over the commands' own: a command id → a key, a list of keys, or `null` for none. */
    'core.behavior.keys': { table: KeyTable };
  }
}

/** `plugin.models.keys`: the keymap now, and what a key would run. */
export interface StructKeysModel {
  /** Every command with a key, the conflicts (the one that runs, the shadowed), unreadable entries. */
  readonly keymap: ReadonlyState<Keymap>;
  /**
   * The command a key runs in a scope now (`mod+z`, `canvas`): the nearest that can run; else, for a key that never
   * types, the nearest (it is refused with its reason); else none (the key goes on as a `key` event).
   */
  commandFor(key: string, scope: string): string | undefined;
}

declare module '../../commands/types.js' {
  interface StructModels {
    /** The keymap (plugin › Keys). */
    readonly keys: StructKeysModel;
  }
}

const NoTable: KeyTable = {};

/** The keys model over the manager's commands and the keys behavior's table (its row's params, all three layers). */
export function keysModel(
  commands: StructCommandManager,
  behaviors: BehaviorsModel,
  accepts: (id: string) => boolean,
): StructKeysModel {
  const table = derive(
    behaviors,
    (list) => (list.find((b) => b.id === KeysBehaviorId)?.params as { table?: KeyTable } | undefined)?.table ?? NoTable,
  );
  const keymap = derive([commands.commands, table], (list, t) => buildKeymap(list, t, accepts));
  return {
    keymap,
    commandFor(key, scope) {
      const id = keyId(key);
      if (id === undefined) return undefined;
      const list = candidates(keymap.value, id, scope);
      for (const command of list) if (commands.describe(command)?.available) return command;
      return list.length && typesNoText(id) ? list[0] : undefined;
    },
  };
}

export const KeysBehaviorId = 'core.behavior.keys';

/** `config.keybindings` under a composed patch's table (the composition's layer: `reset` comes back to it). */
export function withKeybindings(
  patch: { readonly enabled?: boolean; readonly params?: object },
  keybindings: KeyTable,
): { readonly enabled?: boolean; readonly params?: object } {
  if (!Object.keys(keybindings).length) return patch;
  const table = (patch.params as { table?: KeyTable } | undefined)?.table;
  return { ...patch, params: { ...patch.params, table: { ...keybindings, ...table } } };
}

/**
 * `core.behavior.keys` (on): every key in the plugin's scopes; the keymap's command for it in the nearest scope runs as
 * the person's. Its table names commands by id; one the composition lacks (and no generated prefix declares) is said.
 */
export const Keys: StructBehavior<BehaviorParams<'core.behavior.keys'>> = {
  id: KeysBehaviorId,
  label: 'Keys',
  description: 'What a key runs: the commands’ own keys, changed by the table',
  params: { table: PD.Value<KeyTable>({}) },
  triggers: [{ key: '*' }],
  explain: ({ table }) =>
    Object.entries(table).flatMap(([command, keys]) =>
      keys == null ? [] : (typeof keys === 'string' ? [keys] : keys).map((trigger) => ({ trigger, label: command })),
    ),
  register(ctx, params) {
    let said = '';
    let saidInvalid = '';
    const check = (table: KeyTable) => {
      const missing: string[] = [];
      const invalid: string[] = [];
      for (const [command, keys] of Object.entries(table)) {
        if (keys == null) continue;
        const list = typeof keys === 'string' ? [keys] : keys;
        for (const k of list) if (keyId(k) === undefined) invalid.push(`${command} → ${k}`);
        if (!ctx.hasCommand(command)) missing.push(`${list.join(', ')} → ${command}`);
      }
      // one issue a set, said again only when it changes
      const now = missing.join('; ');
      if (now && now !== said) {
        const code = 'struct.keys.missing-command';
        ctx.report({ code, severity: 'info', message: codeMessage(code, { keys: now }) });
      }
      said = now;
      const bad = invalid.join('; ');
      if (bad && bad !== saidInvalid) {
        const code = 'struct.keys.invalid';
        ctx.report({ code, severity: 'warning', message: codeMessage(code, { keys: bad }) });
      }
      saidInvalid = bad;
    };
    check(params.table);
    // the keymap is the model's (its table is this behavior's params, every layer): one index for Help and keys
    const keys = (ctx.models as { keys?: StructKeysModel }).keys;
    ctx.key('*', (k) => {
      const command = keys?.commandFor(k.key, k.scope);
      if (command === undefined) return undefined;
      void ctx.run(command);
      return command;
    });
    return { update: (p) => check(p.table), unregister: () => {} };
  },
};
