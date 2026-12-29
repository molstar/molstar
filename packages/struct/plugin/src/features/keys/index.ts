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
import { isMac, isSteppingKey, parseChord } from '@molstar/ui/keys/keys';
import type { KeyBindings } from '@molstar/ui/commands/types';
import type { StructFeature } from '../../spec.js';
import { keyInputOf } from './key-event.js';
import { buildKeymap, candidates, isKeyEntry, type Keymap, keyId, keyTableProblem, typesNoText } from './keymap.js';

export { DefaultKeys, type KeyBinding, type KeyConflict, type Keymap, type KeyShadow, keyId } from './keymap.js';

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
  /** The nearest command of a key when none of its commands can run now. */
  refusedFor(key: string, scope: string): string | undefined;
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
    refusedFor(key, scope) {
      const id = keyId(key);
      if (id === undefined) return undefined;
      const list = candidates(keymap.value, id, scope);
      return list.some((command) => commands.describe(command)?.available !== false) ? undefined : list[0];
    },
  };
}

export const KeysBehaviorId = 'core.behavior.keys';

/**
 * `core.behavior.keys` (on): every key in the plugin's scopes; the keymap's command for it in the nearest scope runs as
 * the person's. Its table names commands by id; one the composition lacks (and no generated prefix declares) is said.
 */
export const KeysBehavior: StructBehavior<BehaviorParams<'core.behavior.keys'>> = {
  id: KeysBehaviorId,
  label: 'Keys',
  description: 'What a key runs: the commands’ own keys, changed by the table',
  params: { table: /* @__PURE__ */ PD.Value<KeyTable>({}) },
  triggers: [{ key: '*' }],
  check: (params) => (params.table === undefined ? undefined : keyTableProblem(params.table)),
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
        if (keys == null || !isKeyEntry(keys)) continue;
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

/**
 * The plugin's keymap as `@molstar/ui`'s app layer: a command's default or table keys (every one: several keys per
 * command), `null` where the table took them away; a command's own `shortcut` stays its own. What
 * `manager.shortcuts(id)`, Help and the menu's caps show follows the plugin's keys.
 */
export function uiBindings(keymap: Keymap, table: KeyTable): KeyBindings {
  const out: Record<string, KeyBindings[string]> = {};
  for (const [id, v] of Object.entries(table)) if (v === null) out[id] = null;
  for (const b of keymap.bindings)
    if (b.layer !== 'command')
      out[b.command] =
        b.keys.length === 0 ? null : b.keys.length === 1 ? parseChord(b.keys[0]) : b.keys.map((k) => parseChord(k));
  return out;
}

/**
 * The keys (plugin › Keys), in the default spec: `core.behavior.keys`, `plugin.models.keys`, and one key path. The
 * plugin's keymap is the source: `@molstar/ui`'s keymap gets it as its app layer (what it shows), and the manager's
 * `handleKey` reads a keydown as the plugin's key input, so a viewer calling it runs a key once, through the behavior.
 * Without this feature (the minimal spec) the commands' own keys (undo, redo) run through ui's `handleKey` as they are.
 */
export const Keys: StructFeature = {
  id: 'keys',
  title: 'Keys',
  models: (ctx) => ({ keys: keysModel(ctx.commands, ctx.models.behaviors, ctx.generated.accepts) }),
  behaviors: [KeysBehavior],
  init(ctx) {
    const manager = ctx.commands;
    const keys = ctx.models.keys;
    const table = () =>
      (ctx.models.behaviors.value.find((b) => b.id === KeysBehaviorId)?.params as { table?: KeyTable } | undefined)
        ?.table ?? NoTable;
    const feed = () => manager.keymap.setApp(uiBindings(keys.keymap.value, table()));
    feed();
    const off = keys.keymap.listen(feed);
    const handleKey = manager.handleKey;
    manager.handleKey = (e, mac = isMac(), how) => {
      const k = keyInputOf(e, mac);
      if (!k) return false;
      if (ctx.input.keyInput(k.key, k.modifiers, k.scope) !== undefined) return true;
      // a key nothing took whose command cannot run now: said as the person's pick of it, the key left (ui commands §6.1)
      // but one that moves or scrolls where nothing takes it
      const refused = how?.tell && !isSteppingKey(e.key) ? keys.refusedFor(k.key, k.scope) : undefined;
      if (refused !== undefined) manager.open(refused);
      return false;
    };
    return () => {
      off();
      manager.handleKey = handleKey;
      manager.keymap.setApp({});
    };
  },
};
