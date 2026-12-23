/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Changing keys (commands §6.6): what Help lists, by area and scope, its search and its conflicts, and a remap
// recorded, added, cleared or reset through the keys' edits (the keymap's person layer, or an app's own), with what each
// did said once. DOM-free: the view (`help-view.tsx`) renders it, a test or an agent drives it.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { searchTakes } from '../text/match.js';
import { chordId, chordKeys, formatChord, type KeyChord } from '../keys/keys.js';
import type { Keymap, KeyConflict, KeyShadow } from './keymap.js';
import type { CommandManager } from './manager.js';
import type { CommandDefinition } from './types.js';

/** One way to do something: the keys and a gesture, in order, and where it works. */
export interface InputWay {
  /** ['Shift', 'Click'], ['Right drag']. */
  readonly input: readonly string[];
  /** Where, said after it ("on an axis"); absent: anywhere. */
  readonly on?: string;
}

/** A binding as Help lists it: what it does, and the ways to do it. */
export interface InputBinding extends InputWay {
  readonly action: string;
  /** Another way to do the same (a trackpad gesture, a touch), or several. */
  readonly or?: readonly string[] | readonly InputWay[];
}

/** Bindings that belong together ("Camera", "Selection"): an app (or a mode of it) gives its own. */
export interface InputBindingGroup {
  readonly title: string;
  readonly bindings: readonly InputBinding[];
}

/**
 * Bindings as a table by mode (commands §6.6): one row per input, one column per mode, what the input does in each
 * (`undefined`: nothing). An input whose meaning follows the mode ("Click") is one row, never one row per mode.
 */
export interface InputBindingTable {
  readonly title: string;
  /** The modes' names, the columns ("Interact", "Select"). */
  readonly modes: readonly string[];
  readonly rows: readonly { readonly input: readonly string[]; readonly actions: readonly (string | undefined)[] }[];
}

/** What changing keys says (commands §6.6): strings, or functions for what names a command or a key. */
export interface KeysLabels {
  /** A key recorded: the command, its new keys as shown, the commands it now shares them with. */
  readonly recorded: (command: string, keys: string, sharedWith: readonly string[]) => string;
  readonly cleared: (command: string) => string;
  /** Back to its default key (none: undefined). */
  readonly reset: (command: string, keys: string | undefined) => string;
  readonly resetAll: string;
  /** A key the browser keeps (it never reaches the page), refused. */
  readonly reserved: (keys: string) => string;
}

export const DefaultKeysLabels: KeysLabels = {
  recorded: (command, keys, shared) =>
    `${command}: ${keys}${shared.length ? `, also used by ${shared.join(' and ')}` : ''}.`,
  cleared: (command) => `${command}: no key.`,
  reset: (command, keys) => `${command}: ${keys ?? 'no key'} again.`,
  resetAll: 'Every key is back to its default.',
  reserved: (keys) => `${keys} is the browser’s: pick another key.`,
};

/**
 * Where a change of keys goes (commands §6.6): by default the keymap's person layer (`keymapEdits`); an app whose keys
 * live elsewhere (a plugin's table) gives its own, and feeds what they become back as the keymap's app layer, so what
 * every view shows follows. Edits may be async: what a change says is said once it holds.
 */
export interface KeyEdits {
  /** The commands whose keys the person changed or cleared (Reset shows on them); a new value on each change. */
  readonly remapped: ReadonlyState<ReadonlySet<string>>;
  /** The person's keys for a command: a list (several keys per command) or `null` (none). */
  remap(id: string, keys: readonly KeyChord[] | null): void | Promise<unknown>;
  /** Back to the app's or the command's own keys. */
  reset(id: string): void | Promise<unknown>;
  resetAll(): void | Promise<unknown>;
  /** Commands on one key in one scope, the one that runs first; without it, the keymap's (registration order). */
  readonly conflicts?: ReadonlyState<readonly KeyConflict<any>[]>;
  /** Keys a scoped command takes before the global ones; without it, the keymap's. */
  readonly shadows?: ReadonlyState<readonly KeyShadow<any>[]>;
  /** Where a command's keys work when the app's keymap says so, not the command (`scope`); undefined: the command's. */
  scopeOf?(id: string): string | undefined;
}

/** The keymap's person layer as the keys' edits (saved through its `KeymapStore`). */
export function keymapEdits(keymap: Keymap): KeyEdits {
  return {
    remapped: derive(keymap.layers, (l) => new Set(Object.keys(l.user))),
    remap: (id, keys) => keymap.remap(id, keys === null ? null : keys.length === 1 ? keys[0] : keys),
    reset: (id) => keymap.reset(id),
    resetAll: () => keymap.resetAll(),
  };
}

/** The listed commands of one area (the command's category) in one key scope: what Help draws under a heading. */
export interface KeyArea<Ctx> {
  /** `<category> <scope>`, then ` <context>` for a context's commands. */
  readonly id: string;
  readonly title: string;
  readonly scope: string;
  /** The key context of its commands (commands §6.2), if any. */
  readonly context?: string;
  readonly commands: readonly CommandDefinition<Ctx>[];
}

/** A context's command Help lists under the command that has its key elsewhere, by that key (commands §6.6). */
export interface KeyInContext<Ctx> {
  readonly context: string;
  readonly command: CommandDefinition<Ctx>;
  /** The key they share: only this one is listed under it; the command's other keys stay in its own row. */
  readonly chord: KeyChord;
}

interface Folds<Ctx> {
  readonly under: ReadonlyMap<string, readonly KeyInContext<Ctx>[]>;
  /** By a folded command's id, the ids of its keys listed under another. */
  readonly keys: ReadonlyMap<string, ReadonlySet<string>>;
}

const NoFolds: Folds<any> = { under: new Map(), keys: new Map() };

export interface KeysModelOptions {
  readonly labels?: Partial<KeysLabels>;
  /** Where changes go; default the keymap's person layer. */
  readonly edits?: KeyEdits;
  /** Chord ids the browser keeps (default `ReservedChords`): recording one is refused, said with the reason. */
  readonly reserved?: readonly string[];
  /**
   * Commands that stay reachable without their key, by id, with what says so (`help.show`: "Help still opens from the
   * command menu."): said after a change takes their key away or gives it to another command.
   */
  readonly reachable?: Readonly<Record<string, string>>;
}

/**
 * Chords the browser keeps for itself (close, open or reopen a tab or a window, reload, the address bar, quit): a page
 * never sees them, so a command given one would never run (commands §6.6).
 */
export const ReservedChords: readonly string[] = [
  'mod+w',
  'mod+t',
  'mod+n',
  'mod+q',
  'mod+r',
  'mod+l',
  'mod+shift+w',
  'mod+shift+t',
  'mod+shift+n',
];

/** How a recorded key is taken: in place of the command's keys, or as one more. */
export type RecordMode = 'change' | 'add';

/**
 * The text a search reads for a command (commands §6.6): its title, aliases, area and keys as shown on either platform
 * (`⌘Z`, `⌘ Z`, `Ctrl+Z`).
 */
export function keySearchText(
  c: Pick<CommandDefinition<unknown>, 'title' | 'alias' | 'category'>,
  keys: readonly KeyChord[],
): string {
  const alias = c.alias === undefined ? '' : typeof c.alias === 'string' ? c.alias : c.alias.join(' ');
  const shown = keys.flatMap((k) => [formatChord(k, true), chordKeys(k, true).join(' '), formatChord(k, false)]);
  return `${c.title} ${alias} ${c.category} ${shown.join(' ')}`;
}

/** The keys Help lists and changes: the commands' keys after the keymap, conflicts, the search, the edit in progress. */
export class KeysModel<Ctx> {
  readonly #manager: CommandManager<Ctx>;
  readonly #labels: KeysLabels;
  readonly #edits: KeyEdits;
  readonly #reserved: ReadonlySet<string>;
  readonly #reachable: Readonly<Record<string, string>>;
  readonly #editing = new State(false);
  readonly #recording = new State<{ readonly id: string; readonly mode: RecordMode } | undefined>(undefined);
  readonly #said = new State('');

  /** The search text (commands §6.6): the areas and an app's bindings filtered by it. */
  readonly query = new State('');
  /** The command whose new key is being recorded. */
  readonly recording: ReadonlyState<string | undefined>;
  /** How the key being recorded is taken. */
  readonly recordMode: ReadonlyState<RecordMode | undefined>;
  /** Commands with a key, those the person remapped or cleared (to reset them), and the one being recorded. */
  readonly listed: ReadonlyState<readonly CommandDefinition<Ctx>[]>;
  /**
   * The listed commands the search takes, by area, scope and context, in the order of their first command; a context's
   * command whose every key is listed under another (`inContexts`) is not in them.
   */
  readonly areas: ReadonlyState<readonly KeyArea<Ctx>[]>;
  /**
   * A key listed once (commands §6.6): by a global command's id (a key no global one has: its first context's command),
   * the contexts' commands on one of its keys, listed under it ("Space: Play · in Recording: Mark the take"), by that key only. None while changing keys: every command has its
   * own row then.
   */
  readonly inContexts: ReadonlyState<ReadonlyMap<string, readonly KeyInContext<Ctx>[]>>;
  readonly #folds: ReadonlyState<Folds<Ctx>>;
  /** Commands on one key in one scope (commands §6.4), the one that runs first. */
  readonly conflicts: ReadonlyState<readonly KeyConflict<Ctx>[]>;
  /** Keys a scoped command takes inside its scope before the global ones on them (commands §6.4): said, not conflicts. */
  readonly shadows: ReadonlyState<readonly KeyShadow<Ctx>[]>;
  /** Commands with no key now, by title: what a key can be given to. */
  readonly keyless: ReadonlyState<readonly CommandDefinition<Ctx>[]>;

  constructor(manager: CommandManager<Ctx>, options: KeysModelOptions = {}) {
    this.#manager = manager;
    this.#labels = { ...DefaultKeysLabels, ...options.labels };
    const keymap = manager.keymap;
    const edits = options.edits ?? keymapEdits(keymap);
    this.#edits = edits;
    this.#reserved = new Set(options.reserved ?? ReservedChords);
    this.#reachable = options.reachable ?? {};
    this.recording = derive(this.#recording, (r) => r?.id);
    this.recordMode = derive(this.#recording, (r) => r?.mode);
    this.listed = derive([manager.commands, keymap.layers, edits.remapped, this.recording], (all, _, remapped, rec) =>
      all.filter((c) => manager.shortcuts(c).length > 0 || remapped.has(c.id) || c.id === rec),
    );
    // the keymap's `scopeOf`, inline: Help's chunk then reaches no runtime of the keymap (an app's start budget)
    const scopeOf = (c: CommandDefinition<Ctx>) =>
      edits.scopeOf?.(c.id) ?? (c.scope && c.scope !== 'global' ? c.scope : 'global');
    // the contexts' titles too: a row names them
    this.#folds = derive([this.listed, this.#editing, manager.contexts.registered], (list, editing): Folds<Ctx> => {
      if (editing || !list.some((c) => c.context)) return NoFolds;
      const hosts = new Map<string, CommandDefinition<Ctx>>();
      // a global command hosts its keys; a key no global command has, its first context's command (listed once)
      for (const contextual of [false, true])
        for (const c of list)
          if (!c.context === !contextual && scopeOf(c) === 'global')
            for (const k of manager.shortcuts(c)) if (!hosts.has(chordId(k))) hosts.set(chordId(k), c);
      const under = new Map<string, KeyInContext<Ctx>[]>();
      const keys = new Map<string, Set<string>>();
      for (const c of list) {
        if (!c.context || scopeOf(c) !== 'global') continue;
        for (const chord of manager.shortcuts(c)) {
          const id = chordId(chord);
          const host = hosts.get(id);
          if (!host || host === c) continue;
          const x = { context: c.context, command: c, chord };
          const at = under.get(host.id);
          if (at) at.push(x);
          else under.set(host.id, [x]);
          const k = keys.get(c.id);
          if (k) k.add(id);
          else keys.set(c.id, new Set([id]));
        }
      }
      return { under, keys };
    });
    this.inContexts = derive(this.#folds, (f) => f.under);
    this.areas = derive([this.listed, this.query, this.recording, this.#folds], (list, q, rec, folds) => {
      const inContexts = folds.under;
      const takes = (c: CommandDefinition<Ctx>) => searchTakes(keySearchText(c, manager.shortcuts(c)), q);
      const by = new Map<string, KeyArea<Ctx> & { commands: CommandDefinition<Ctx>[] }>();
      for (const c of list) {
        // every key listed under another: no row of its own
        if (folds.keys.has(c.id) && this.shownKeys(c).length === 0) continue;
        if (c.id !== rec && !takes(c) && !inContexts.get(c.id)?.some((x) => takes(x.command))) continue;
        const scope = scopeOf(c);
        const id = c.context ? `${c.category} ${scope} ${c.context}` : `${c.category} ${scope}`;
        const at = by.get(id);
        if (at) at.commands.push(c);
        else by.set(id, { id, title: c.category, scope, ...(c.context ? { context: c.context } : {}), commands: [c] });
      }
      return [...by.values()];
    });
    this.conflicts = edits.conflicts
      ? (edits.conflicts as ReadonlyState<readonly KeyConflict<Ctx>[]>)
      : derive([manager.commands, keymap.layers], (all) => keymap.conflicts(all), sameList);
    this.shadows = edits.shadows
      ? (edits.shadows as ReadonlyState<readonly KeyShadow<Ctx>[]>)
      : derive([manager.commands, keymap.layers], (all) => keymap.shadows(all));
    this.keyless = derive([manager.commands, keymap.layers], (all) =>
      all.filter((c) => manager.shortcuts(c).length === 0).sort((a, b) => a.title.localeCompare(b.title)),
    );
  }

  get manager(): CommandManager<Ctx> {
    return this.#manager;
  }

  /** The keys a command's own row lists: its keys but those listed under another command (`inContexts`). */
  shownKeys(c: CommandDefinition<Ctx>): readonly KeyChord[] {
    const all = this.#manager.shortcuts(c);
    const folded = this.#folds.value.keys.get(c.id);
    return folded ? all.filter((k) => !folded.has(chordId(k))) : all;
  }
  /** Changing keys: each listed command offers Change, Add, Clear and Reset. */
  get editing(): ReadonlyState<boolean> {
    return this.#editing.asReadonly;
  }
  /** The commands the person changed (Reset shows on them). */
  get remapped(): ReadonlyState<ReadonlySet<string>> {
    return this.#edits.remapped;
  }
  /**
   * What the last change did, to be said once (by the announcer, dom §7): the same text again (Reset all twice) toggles
   * a trailing no-break space, so a follower is told and says it again (as `StatusModel.spoken`).
   */
  get said(): ReadonlyState<string> {
    return this.#said.asReadonly;
  }

  /** Whether the search takes a text (an app's bindings, its Basics): the same rule as the keys'. */
  matches(text: string): boolean {
    return searchTakes(text, this.query.value);
  }

  setEditing(on: boolean): void {
    this.#editing.set(on);
    this.#recording.set(undefined);
  }

  /** Waits for the new key of a command (one without a key too): in place of its keys, or one more (`add`). */
  record(id: string, mode: RecordMode = 'change'): void {
    if (this.#manager.get(id)) this.#recording.set({ id, mode });
  }

  /** Stops waiting, changing nothing. */
  cancel(): void {
    this.#recording.set(undefined);
  }

  /**
   * The recorded key for the command being recorded (or `id`): its keys replaced (or the key added), said with the
   * commands it now shares the key with.
   */
  recorded(chord: KeyChord, id = this.#recording.value?.id): void | Promise<void> {
    const mode = this.#recording.value?.id === id ? (this.#recording.value?.mode ?? 'change') : 'change';
    const c = id ? this.#manager.get(id) : undefined;
    if (c && this.#reserved.has(chordId(chord))) {
      // the recorder stays open: the person picks another key
      this.#say(this.#labels.reserved(formatChord(chord)));
      return;
    }
    this.#recording.set(undefined);
    if (!c) return;
    const want = chordId(chord);
    const keys = mode === 'add' ? [...this.#manager.shortcuts(c).filter((k) => chordId(k) !== want), chord] : [chord];
    return after(this.#edits.remap(c.id, keys), () => {
      const others = this.#manager.keymap.sharing(c.id, chord, this.#manager.commands.value);
      this.#say(
        this.#labels.recorded(
          c.title,
          this.#manager
            .shortcuts(c)
            .map((k) => formatChord(k))
            .join(', ') || formatChord(chord),
          others.map((o) => o.title),
        ) + this.#still(others.map((o) => o.id)),
      );
    });
  }

  /** What says the commands keep a way in once their key is gone or given away (`reachable`), after a space. */
  #still(ids: readonly string[]): string {
    const notes = ids.map((id) => this.#reachable[id]).filter((n): n is string => !!n);
    return notes.length ? ` ${notes.join(' ')}` : '';
  }

  /** Takes the command's keys away (the person's `null`). */
  clear(id: string): void | Promise<void> {
    const c = this.#manager.get(id);
    if (!c) return;
    return after(this.#edits.remap(id, null), () => this.#say(this.#labels.cleared(c.title) + this.#still([id])));
  }

  /** Back to the app's or the command's own keys. */
  reset(id: string): void | Promise<void> {
    const c = this.#manager.get(id);
    if (!c) return;
    return after(this.#edits.reset(id), () => {
      const keys = this.#manager.shortcuts(c);
      this.#say(this.#labels.reset(c.title, keys.length ? keys.map((k) => formatChord(k)).join(', ') : undefined));
    });
  }

  /** Every key back to its default. */
  resetAll(): void | Promise<void> {
    return after(this.#edits.resetAll(), () => this.#say(this.#labels.resetAll));
  }

  #say(text: string) {
    this.#said.set(text === this.#said.value ? `${text} ` : text);
  }
}

/** `then` after an edit: at once for a synchronous one (the keymap's), once it holds for an async one. */
function after(result: void | Promise<unknown>, then: () => void): void | Promise<void> {
  if (result && typeof (result as Promise<unknown>).then === 'function') return (result as Promise<unknown>).then(then);
  then();
}

/** Conflicts as a list: the same chords on the same commands are the same list (nothing is told). */
function sameList<Ctx>(a: readonly KeyConflict<Ctx>[], b: readonly KeyConflict<Ctx>[]): boolean {
  return (
    a.length === b.length &&
    a.every(
      (x, i) =>
        x.scope === b[i].scope &&
        chordId(x.chord) === chordId(b[i].chord) &&
        x.commands.length === b[i].commands.length &&
        x.commands.every((c, j) => c === b[i].commands[j]),
    )
  );
}
