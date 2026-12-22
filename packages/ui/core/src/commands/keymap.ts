/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Which key runs which command (commands §6): the keymap's three layers, and the per-key index a keydown is looked up
// in. DOM-free: targets are read through `getAttribute`, `tagName`, `parentNode` where they have them.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import {
  attributeOf,
  chordId,
  chordMatches,
  codeKey,
  editsText,
  isFieldChord,
  isPlainChord,
  type KeyChord,
  type KeyEventLike,
  modifiersMatch,
  typesNothing,
  typesText,
} from '../keys/keys.js';
import type { CommandDefinition, KeyBindings, KeymapStore } from './types.js';

/** The attribute that names a key scope on an element around the focus (commands §6.2). */
export const ScopeAttribute = 'data-msui-scope';

export interface KeymapOptions {
  /** The app's keys: replace the commands' own. */
  app?: KeyBindings;
  /** Where the person's remaps are kept; without one they last as long as the keymap. */
  store?: KeymapStore | undefined;
}

export interface KeymapLayers {
  readonly app: KeyBindings;
  readonly user: KeyBindings;
}

/**
 * Commands on one key in one scope and context: the first registered that can run takes it (a refusing one before it
 * hands on to it); refused only when none can run (commands §6.2, §6.4).
 */
export interface KeyConflict<Ctx> {
  chord: KeyChord;
  scope: string;
  /** The key context they share (commands §6.2), if any. */
  context?: string;
  commands: readonly CommandDefinition<Ctx>[];
}

type Keyed = Pick<CommandDefinition<unknown>, 'id' | 'shortcut'>;

/**
 * One key in a scope (or a context) and globally: inside the scope (while the context is active) `runs` takes it first,
 * `shadowed` only elsewhere (commands §6.4).
 */
export interface KeyShadow<Ctx> {
  chord: KeyChord;
  scope: string;
  /** The key context `runs` works in (`scope` then `global`), if the shadow is a context's. */
  context?: string;
  runs: CommandDefinition<Ctx>;
  shadowed: readonly CommandDefinition<Ctx>[];
}

/** Where a command's key works: `global` unless it names a scope. */
export function scopeOf(command: { scope?: string }): string {
  return command.scope && command.scope !== 'global' ? command.scope : 'global';
}

/** The key context a command's key works in (commands §6.2), if any. */
export function contextOf(command: { context?: string }): string | undefined {
  return command.context || undefined;
}

/** A chord as stored, or undefined when it is none (an object with a non-empty string `key`). */
function readChord(v: unknown): KeyChord | undefined {
  if (!v || typeof v !== 'object' || typeof (v as KeyChord).key !== 'string' || !(v as KeyChord).key) return undefined;
  const c = v as KeyChord;
  return {
    key: c.key,
    ...(c.mod ? { mod: true } : {}),
    ...(c.alt ? { alt: true } : {}),
    ...(c.shift ? { shift: true } : {}),
  };
}

/** A stored value read back: chords, lists of chords (those that read; none left is `null`) and `null`, by string ids. */
function readBindings(value: unknown): KeyBindings {
  if (!value || typeof value !== 'object' || Array.isArray(value)) return {};
  const out: Record<string, KeyChord | readonly KeyChord[] | null> = {};
  for (const [id, v] of Object.entries(value)) {
    const read = Array.isArray(v)
      ? v.map(readChord).filter((c): c is KeyChord => !!c)
      : v === null
        ? null
        : readChord(v);
    if (read !== undefined) out[id] = Array.isArray(read) && !read.length ? null : read;
  }
  return out;
}

const None: readonly KeyChord[] = [];

/** A layer's entry as a list: a chord, a list, `null` (none). */
function listOf(v: KeyChord | readonly KeyChord[] | null | undefined): readonly KeyChord[] {
  return v == null ? None : Array.isArray(v) ? (v as readonly KeyChord[]) : [v as KeyChord];
}

/** The keymap (commands §6.3): the person's remaps over the app's over the commands' own `shortcut`s. */
export class Keymap {
  readonly #store: KeymapStore | undefined;
  readonly #layers: State<KeymapLayers>;

  constructor(options: KeymapOptions = {}) {
    this.#store = options.store;
    let user: KeyBindings = {};
    try {
      user = readBindings(options.store?.load());
    } catch {
      user = {};
    }
    this.#layers = new State<KeymapLayers>({ app: readBindings(options.app ?? {}), user });
  }

  /** The app's and the person's layers; a new value on every change (keys shown anywhere follow it). */
  get layers(): ReadonlyState<KeymapLayers> {
    return this.#layers.asReadonly;
  }

  /** Replaces the app's layer. */
  setApp(bindings: KeyBindings): void {
    this.#layers.set({ ...this.#layers.value, app: readBindings(bindings) });
  }

  /** The command's key now: the person's, else the app's, else its own; none when a layer took it away. */
  shortcut(command: Keyed): KeyChord | undefined {
    return this.shortcuts(command)[0];
  }

  /** Every key the command has now (several keys per command), the person's layer over the app's over its own. */
  shortcuts(command: Keyed): readonly KeyChord[] {
    const { user } = this.#layers.value;
    if (Object.hasOwn(user, command.id)) return listOf(user[command.id]);
    return this.defaultShortcuts(command);
  }

  /** The key the command has without the person's remap (what Reset goes back to). */
  defaultShortcut(command: Keyed): KeyChord | undefined {
    return this.defaultShortcuts(command)[0];
  }

  /** Every key the command has without the person's remap. */
  defaultShortcuts(command: Keyed): readonly KeyChord[] {
    const { app } = this.#layers.value;
    if (Object.hasOwn(app, command.id)) return listOf(app[command.id]);
    return command.shortcut ? [command.shortcut] : None;
  }

  /** Did the person remap (or clear) this command's key? */
  isRemapped(id: string): boolean {
    return Object.hasOwn(this.#layers.value.user, id);
  }

  /** The person's key or keys for a command (`null`: none), saved. */
  remap(id: string, keys: KeyChord | readonly KeyChord[] | null): void {
    this.#setUser({ ...this.#layers.value.user, [id]: keys });
  }

  /** Back to the app's or the command's own key. */
  reset(id: string): void {
    if (!this.isRemapped(id)) return;
    const { [id]: _, ...rest } = this.#layers.value.user;
    this.#setUser(rest);
  }

  resetAll(): void {
    this.#setUser({});
  }

  /**
   * Commands sharing a key in one scope and context; a scoped or a context's command over a global one is not a
   * conflict (commands §6.4).
   */
  conflicts<Ctx>(commands: readonly CommandDefinition<Ctx>[]): KeyConflict<Ctx>[] {
    const by = new Map<string, KeyConflict<Ctx> & { commands: CommandDefinition<Ctx>[] }>();
    for (const c of commands) {
      const scope = scopeOf(c);
      const context = contextOf(c);
      for (const chord of this.shortcuts(c)) {
        const k = `${scope} ${context ?? ''} ${chordId(chord)}`;
        const at = by.get(k);
        if (!at) by.set(k, { chord, scope, ...(context ? { context } : {}), commands: [c] });
        else if (!at.commands.includes(c)) at.commands.push(c);
      }
    }
    return [...by.values()].filter((x) => x.commands.length > 1);
  }

  /**
   * Keys a scoped command takes inside its scope, or a context's while it is active, before the global commands on them
   * (not conflicts).
   */
  shadows<Ctx>(commands: readonly CommandDefinition<Ctx>[]): KeyShadow<Ctx>[] {
    const global = new Map<string, CommandDefinition<Ctx>[]>();
    for (const c of commands)
      if (scopeOf(c) === 'global' && !contextOf(c))
        for (const k of this.shortcuts(c)) {
          const id = chordId(k);
          const at = global.get(id);
          if (at) at.push(c);
          else global.set(id, [c]);
        }
    const out: KeyShadow<Ctx>[] = [];
    const seen = new Set<string>();
    for (const c of commands) {
      const scope = scopeOf(c);
      const context = scope === 'global' ? contextOf(c) : undefined;
      if (scope === 'global' && !context) continue;
      for (const chord of this.shortcuts(c)) {
        const id = chordId(chord);
        const shadowed = global.get(id);
        const k = `${scope} ${context ?? ''} ${id}`;
        if (!shadowed || seen.has(k)) continue;
        seen.add(k);
        out.push({ chord, scope, ...(context ? { context } : {}), runs: c, shadowed });
      }
    }
    return out;
  }

  /** The other commands that a key would share with this one, in its scope and context. */
  sharing<Ctx>(id: string, chord: KeyChord, commands: readonly CommandDefinition<Ctx>[]): CommandDefinition<Ctx>[] {
    const self = commands.find((c) => c.id === id);
    const scope = self ? scopeOf(self) : 'global';
    const context = self ? contextOf(self) : undefined;
    const want = chordId(chord);
    return commands.filter((c) => {
      if (c.id === id || scopeOf(c) !== scope || contextOf(c) !== context) return false;
      return this.shortcuts(c).some((k) => chordId(k) === want);
    });
  }

  #setUser(user: KeyBindings): void {
    this.#layers.set({ ...this.#layers.value, user });
    try {
      this.#store?.save(user);
    } catch {
      // A store that cannot save keeps nothing; the remap holds for this session.
    }
  }
}

// --- The per-key index (commands §6.1) ------------------------------------------------------------

interface KeyEntry<Ctx> {
  command: CommandDefinition<Ctx>;
  chord: KeyChord;
  scope: string;
  /** The key context it works in (commands §6.2), if any. */
  context: string | undefined;
  /** Its place in the list of commands: the order among hits of one rank. */
  order: number;
}

/** What a keydown found: the command to open, and its chord. */
export interface KeyHit<Ctx> {
  command: CommandDefinition<Ctx>;
  chord: KeyChord;
}

/**
 * The commands by their key (`chord.key` in lower case, what `chordMatches` compares the event's key and code with),
 * and the app's and person's chords the same way; made again only when the list of commands or the layers change.
 * Why: every keydown in the app comes here, and a lookup must check only the commands on its key and allocate nothing.
 */
export class KeyIndex<Ctx> {
  readonly #keymap: Keymap;
  #of: readonly CommandDefinition<Ctx>[] | undefined;
  #layers: KeymapLayers | undefined;
  #byKey = new Map<string, KeyEntry<Ctx>[]>();
  #bound = new Map<string, KeyChord[]>();
  /** Event keys in lower case, by key: a named key's `toLowerCase` is a new string at every keydown. */
  readonly #lower = new Map<string, string>();

  constructor(keymap: Keymap) {
    this.#keymap = keymap;
  }

  #at(commands: readonly CommandDefinition<Ctx>[]): void {
    const layers = this.#keymap.layers.value;
    if (this.#of === commands && this.#layers === layers) return;
    const byKey = new Map<string, KeyEntry<Ctx>[]>();
    for (let order = 0; order < commands.length; order++) {
      const command = commands[order];
      for (const chord of this.#keymap.shortcuts(command))
        push(byKey, chord.key.toLowerCase(), {
          command,
          chord,
          scope: scopeOf(command),
          context: contextOf(command),
          order,
        });
    }
    const bound = new Map<string, KeyChord[]>();
    for (const layer of [layers.user, layers.app])
      for (const id in layer) for (const chord of listOf(layer[id])) push(bound, chord.key.toLowerCase(), chord);
    this.#of = commands;
    this.#layers = layers;
    this.#byKey = byKey;
    this.#bound = bound;
  }

  #lowerOf(key: string): string {
    let lower = this.#lower.get(key);
    if (lower === undefined) {
      lower = key.toLowerCase();
      // keys are few; a layout that makes many (a dead key's results) only refills it
      if (this.#lower.size >= 512) this.#lower.clear();
      this.#lower.set(key, lower);
    }
    return lower;
  }

  /** Does a chord of the app's or the person's layer match the event (its command may be one not made yet)? */
  bound(commands: readonly CommandDefinition<Ctx>[], e: KeyEventLike, mac: boolean): boolean {
    this.#at(commands);
    const key = this.#lowerOf(e.key);
    const code = codeKey(e, key);
    return (
      matchesAny(this.#bound.get(key), e, mac) || (code !== undefined && matchesAny(this.#bound.get(code), e, mac))
    );
  }

  /**
   * The command the event runs (commands §6.1–6.2): among those on its key that the target allows (a text field takes
   * only ⌘/Ctrl chords without Alt and keeps its editing chords, `fieldKeepsChord`; a control that steps with arrows
   * keeps plain keys), whose scope is around it and whose context is active: element scopes nearest first, then the
   * contexts as `active` lists them (the last entered first), global last, then the first registered. The first that can
   * run takes it. A context's command that cannot run (and does not `yields`) holds its rank: one of a later rank never
   * takes the key, but another of its own rank that can run does; none can, it is refused. A scoped or global one always
   * hands on. None taking it, the nearest (refused). The hit is the index's own entry: a keydown allocates nothing.
   */
  find(
    commands: readonly CommandDefinition<Ctx>[],
    e: KeyEventLike,
    mac: boolean,
    blocked: (c: CommandDefinition<Ctx>) => string | undefined,
    contexts: readonly string[] = NoContexts,
  ): KeyHit<Ctx> | undefined {
    this.#at(commands);
    const key = this.#lowerOf(e.key);
    const code = codeKey(e, key);
    const first = this.#byKey.get(key);
    const second = code !== undefined && code !== key ? this.#byKey.get(code) : undefined;
    // Most keys bind nothing: the target and its path are read only for a key that does.
    if (!first && !second) return undefined;
    const path = e.composedPath?.();
    const target = path?.length ? path[0] : e.target;
    const typing = typesText(target);
    // a text field keeps its editing chords (`fieldKeepsChord`, commands §6.1)
    if (typing && isFieldChord(e, mac) && editsText(target)) return undefined;
    const owns = !typing && usesKeys(target);
    let hit: KeyEntry<Ctx> | undefined;
    let hitRank = 0;
    let runnable: KeyEntry<Ctx> | undefined;
    let runnableRank = 0;
    let refused: KeyEntry<Ctx> | undefined;
    let refusedRank = 0;
    for (let pass = 0; pass < 2; pass++) {
      const bucket = pass === 0 ? first : second;
      if (!bucket) continue;
      for (const at of bucket) {
        const { chord } = at;
        // its key matched by the bucket (the event's key, then its code): the modifiers are left to check
        if ((typing && !typesNothing(chord)) || (owns && isPlainChord(chord)) || !modifiersMatch(chord, e, mac))
          continue;
        const rank = rankOf(at, path, target, contexts);
        if (rank < 0) continue;
        if (!hit || before(rank, at, hitRank, hit)) {
          hit = at;
          hitRank = rank;
        }
        // the walk's whole rank is read: a refusing command never hides a runnable one of its rank (commands §6.2)
        if (runnable && !before(rank, at, runnableRank, runnable)) continue;
        if (!blocked(at.command)) {
          runnable = at;
          runnableRank = rank;
        } else if (
          at.context !== undefined &&
          at.scope === 'global' &&
          !at.command.yields &&
          (!refused || before(rank, at, refusedRank, refused))
        ) {
          refused = at;
          refusedRank = rank;
        }
      }
    }
    if (runnable && (!refused || runnableRank <= refusedRank)) return runnable;
    return refused ?? hit;
  }
}

const NoContexts: readonly string[] = [];

/** Where an entry's scope ranks: nearest scopes from 0, then contexts (the last entered first), global last; -1 not. */
const ContextRanks = 1 << 20;
function rankOf(
  at: KeyEntry<unknown>,
  path: readonly unknown[] | undefined,
  target: unknown,
  contexts: readonly string[],
): number {
  if (at.context !== undefined) {
    const c = contexts.indexOf(at.context);
    if (c < 0) return -1;
    if (at.scope === 'global') return ContextRanks + c;
  }
  return at.scope === 'global' ? Number.POSITIVE_INFINITY : scopeRank(path, target, at.scope);
}

function push<T>(map: Map<string, T[]>, key: string, value: T): void {
  const bucket = map.get(key);
  if (bucket) bucket.push(value);
  else map.set(key, [value]);
}

function matchesAny(chords: readonly KeyChord[] | undefined, e: KeyEventLike, mac: boolean): boolean {
  if (chords) for (const chord of chords) if (chordMatches(chord, e, mac)) return true;
  return false;
}

/** Is `a` at `rank` nearer than `b` at `bRank`: a nearer scope, else registered first. */
function before(rank: number, a: KeyEntry<unknown>, bRank: number, b: KeyEntry<unknown>): boolean {
  return rank < bRank || (rank === bRank && a.order < b.order);
}

/**
 * How near the scope is to the target (commands §6.2): the index of the first element naming it on the event's composed
 * path (across shadow roots), or, without a path, among the target and its ancestors; -1 when it is not around.
 */
function scopeRank(path: readonly unknown[] | undefined, target: unknown, scope: string): number {
  if (path?.length) {
    for (let i = 0; i < path.length; i++) if (attributeOf(path[i], ScopeAttribute) === scope) return i;
    return -1;
  }
  type Up = { parentNode?: unknown; host?: unknown };
  let node = target as Up | null | undefined;
  for (let i = 0; node && i < 256; i++) {
    if (attributeOf(node, ScopeAttribute) === scope) return i;
    node = (node.parentNode ?? node.host) as Up | null | undefined;
  }
  return -1;
}

const KeyRoles = new Set(['slider', 'spinbutton', 'radio', 'tab', 'menuitem', 'option', 'treeitem', 'listbox']);

/** Does the target move with the arrow keys itself (a range or radio input, a widget with a role that does)? */
function usesKeys(target: unknown): boolean {
  if (!target || typeof target !== 'object') return false;
  const t = target as { tagName?: string; type?: string };
  if (t.tagName?.toUpperCase() === 'INPUT') {
    const type = (t.type ?? '').toLowerCase();
    if (type === 'range' || type === 'radio') return true;
  }
  const role = attributeOf(t, 'role');
  return role !== null && KeyRoles.has(role);
}
