/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The keymap (plugin › Keys): what a key runs, from three layers, last wins: the defaults (a command's own `shortcut`,
// else `DefaultKeys` for a command that carries none), then the keys behavior's table (the composition's, a host's
// `update`, a person's remap, merged by entry; `null` takes a command's keys away). A key is written once with `mod`
// (⌘ on macOS, Ctrl elsewhere) and compared by `@molstar/ui`'s chord id. Pure and DOM-free: the keys behavior runs
// what it gives, `plugin.models.keys` lists it for Help.

import { chordId } from '@molstar/ui/commands/keys';
import type { CommandDefinition, KeyChord } from '@molstar/ui/commands/types';
import type { KeyTable } from '../../behaviors/types.js';

/**
 * The design's default keys for commands that carry no `shortcut` (commands' Keys, Defaults). The command menu (mod+K,
 * shift+mod+P), Escape's rungs before the keymap (a tool, an overlay) and the keys that open a view with args (mod+E:
 * the export; M: measure) are the viewer's; Escape's last rung is here (`focus.escape`, plugin › Focus › Escape). A
 * default whose command the composition lacks is skipped silently.
 */
export const DefaultKeys: Readonly<Record<string, { readonly keys: readonly string[]; readonly scope: string }>> = {
  'help.show': { keys: ['?'], scope: 'global' },
  'session.save': { keys: ['mod+s'], scope: 'global' },
  'session.open': { keys: ['mod+o'], scope: 'global' },
  'camera.back': { keys: ['b', 'alt+arrowleft'], scope: 'canvas' },
  'selection.all': { keys: ['mod+a'], scope: 'canvas' },
  'camera.frame': { keys: ['f'], scope: 'canvas' },
  'camera.reset': { keys: ['r'], scope: 'canvas' },
  'focus.escape': { keys: ['escape'], scope: 'global' },
};

/** Where a binding comes from: a command's own key, the design's default, the keys behavior's table. */
export type KeyLayer = 'command' | 'default' | 'table';

/** A command's keys now. */
export interface KeyBinding {
  readonly command: string;
  /** Canonical chord ids (`mod+shift+z`). */
  readonly keys: readonly string[];
  readonly scope: string;
  readonly layer: KeyLayer;
}

/** One key in one scope that several commands share: the one that runs, then the shadowed ones. */
export interface KeyConflict {
  readonly key: string;
  readonly scope: string;
  readonly runs: string;
  readonly shadowed: readonly string[];
}

/**
 * One key in a scope and globally: inside the scope its command runs first, the global ones only where the scope is not
 * (or when it cannot run, EC-20). Not a conflict, but Help says it.
 */
export interface KeyShadow {
  readonly key: string;
  readonly scope: string;
  readonly runs: string;
  readonly shadowed: readonly string[];
}

export interface Keymap {
  /** Every command with a key, in registration order (then the table's not yet registered: generated ones). */
  readonly bindings: readonly KeyBinding[];
  readonly conflicts: readonly KeyConflict[];
  /** Keys a scoped command takes inside its scope before the global ones on them. */
  readonly shadows: readonly KeyShadow[];
  /** By chord id: the bindings on it, the one that runs first in each scope. */
  readonly byKey: ReadonlyMap<string, readonly KeyBinding[]>;
  /** Table entries that read as no key. */
  readonly invalid: readonly string[];
}

const ModNames = /* @__PURE__ */ new Set(['mod', 'cmd', 'command', 'ctrl', 'control', 'meta']);
const KeyNames: Readonly<Record<string, string>> = {
  '←': 'arrowleft',
  '→': 'arrowright',
  '↑': 'arrowup',
  '↓': 'arrowdown',
  left: 'arrowleft',
  right: 'arrowright',
  up: 'arrowup',
  down: 'arrowdown',
  esc: 'escape',
  return: 'enter',
  space: ' ',
  del: 'delete',
};

/** Canonical ids of chord texts already read: a key typed again reads nothing (a bounded set: the keys pressed). */
const Canonical = /* @__PURE__ */ new Map<string, string | null>();

/** A chord's text (`shift+mod+P`, `alt+←`, `?`) as `@molstar/ui`'s chord id, or `undefined` when it is no key. */
export function keyId(text: string): string | undefined {
  const known = Canonical.get(text);
  if (known !== undefined) return known ?? undefined;
  const id = readKey(text);
  if (Canonical.size < 1024) Canonical.set(text, id ?? null);
  return id;
}

function readKey(text: string): string | undefined {
  // a trailing `+` is the plus key (`mod++`)
  const parts = text === '+' ? ['+'] : text.endsWith('++') ? [...text.slice(0, -2).split('+'), '+'] : text.split('+');
  const raw = parts.pop();
  if (!raw) return undefined;
  const chord: KeyChord = { key: KeyNames[raw.toLowerCase()] ?? (raw.length === 1 ? raw.toLowerCase() : raw) };
  for (const m of parts) {
    const name = m.toLowerCase();
    if (ModNames.has(name)) chord.mod = true;
    else if (name === 'alt' || name === 'option') chord.alt = true;
    else if (name === 'shift') chord.shift = true;
    else return undefined;
  }
  return chordId(chord);
}

/** A chord id (`mod+shift+z`, `mod++`) back as `@molstar/ui`'s `KeyChord`. */
export function chordOfId(id: string): KeyChord {
  const chord: KeyChord = { key: '' };
  let rest = id;
  for (const [prefix, flag] of [
    ['mod+', 'mod'],
    ['alt+', 'alt'],
    ['shift+', 'shift'],
  ] as const)
    if (rest.startsWith(prefix) && rest.length > prefix.length) {
      chord[flag] = true;
      rest = rest.slice(prefix.length);
    }
  chord.key = rest;
  return chord;
}

/** Whether a key never types (⌘ or Ctrl without Alt, `@molstar/ui` commands §6.1): a refused command still takes it. */
export function typesNoText(id: string): boolean {
  return id.startsWith('mod+') && !id.startsWith('mod+alt+');
}

const asList = (v: string | readonly string[]) => (typeof v === 'string' ? [v] : v);

/** An entry's shape: a key, a list of keys, `null` (none); `undefined` stands for no entry. */
export function isKeyEntry(v: unknown): v is string | readonly string[] | null | undefined {
  return v == null || typeof v === 'string' || (Array.isArray(v) && v.every((k) => typeof k === 'string'));
}

/** The first entry of a table that is no key's shape, as a behavior's `check` says it (plugin › Keys). */
export function keyTableProblem(table: unknown): { field: string; message: string; allowed: string[] } | undefined {
  const allowed = ['a key', 'a list of keys', 'null'];
  if (!table || typeof table !== 'object' || Array.isArray(table))
    return { field: 'params.table', message: '"table" takes an object of command ids.', allowed: ['an object'] };
  for (const [id, v] of Object.entries(table))
    if (!isKeyEntry(v))
      return { field: `params.table.${id}`, message: `"table.${id}" takes a key, a list of keys or null.`, allowed };
  return undefined;
}
const LayerRank: Readonly<Record<KeyLayer, number>> = { table: 0, command: 1, default: 2 };

/**
 * The keymap of `commands` under `table`. `accepts(id)`: a table entry for a command not registered still binds (a
 * generated one, made when its key runs).
 */
export function buildKeymap(
  commands: readonly Pick<CommandDefinition<unknown>, 'id' | 'shortcut' | 'scope'>[],
  table: KeyTable,
  accepts: (id: string) => boolean = () => false,
): Keymap {
  const bindings: KeyBinding[] = [];
  const invalid: string[] = [];
  const read = (texts: readonly string[]) => {
    const out: string[] = [];
    for (const t of texts) {
      const id = keyId(t);
      if (id === undefined) invalid.push(t);
      else if (!out.includes(id)) out.push(id);
    }
    return out;
  };
  const seen = new Set<string>();
  for (const c of commands) {
    seen.add(c.id);
    // an entry of another shape never breaks the keymap: it reads as none given (refused where it was given)
    const raw: unknown = Object.hasOwn(table, c.id) ? table[c.id] : undefined;
    const given = isKeyEntry(raw) ? raw : undefined;
    const fallback = DefaultKeys[c.id];
    const scope = c.scope ?? fallback?.scope ?? 'global';
    if (given === null) continue;
    if (given !== undefined) bindings.push({ command: c.id, keys: read(asList(given)), scope, layer: 'table' });
    else if (c.shortcut) bindings.push({ command: c.id, keys: [chordId(c.shortcut)], scope, layer: 'command' });
    else if (fallback) bindings.push({ command: c.id, keys: read(fallback.keys), scope, layer: 'default' });
  }
  for (const [id, given] of Object.entries(table)) {
    if (seen.has(id) || given == null || !isKeyEntry(given) || !accepts(id)) continue;
    bindings.push({
      command: id,
      keys: read(asList(given)),
      scope: DefaultKeys[id]?.scope ?? 'global',
      layer: 'table',
    });
  }

  // per key, the one that runs first in each scope: the table's over a command's own over a default, then the order
  const byKey = new Map<string, KeyBinding[]>();
  for (const b of bindings) {
    for (const k of b.keys) {
      let list = byKey.get(k);
      if (!list) byKey.set(k, (list = []));
      list.push(b);
    }
  }
  const conflicts: KeyConflict[] = [];
  const shadows: KeyShadow[] = [];
  for (const [key, list] of byKey) {
    list.sort((a, b) => LayerRank[a.layer] - LayerRank[b.layer]);
    const scopes = new Map<string, KeyBinding[]>();
    for (const b of list) {
      let s = scopes.get(b.scope);
      if (!s) scopes.set(b.scope, (s = []));
      s.push(b);
    }
    for (const [scope, s] of scopes)
      if (s.length > 1) conflicts.push({ key, scope, runs: s[0].command, shadowed: s.slice(1).map((b) => b.command) });
    const global = scopes.get('global');
    if (global)
      for (const [scope, s] of scopes)
        if (scope !== 'global')
          shadows.push({ key, scope, runs: s[0].command, shadowed: global.map((b) => b.command) });
  }
  return { bindings, conflicts, shadows, byKey, invalid };
}

/**
 * The commands a key may run in `scope`, nearest first: those of that scope, then the global ones (a scoped command
 * wins inside its scope; one that cannot run never swallows the global one, EC-20).
 */
export function candidates(keymap: Keymap, key: string, scope: string): string[] {
  const list = keymap.byKey.get(key);
  if (!list) return [];
  const out: string[] = [];
  for (const want of scope === 'global' ? ['global'] : [scope, 'global'])
    for (const b of list) if (b.scope === want) out.push(b.command);
  return out;
}
