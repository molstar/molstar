/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Changing keys (commands §6.6): what Help lists, by area and scope, its search and its conflicts, and a remap
// recorded, added, cleared or reset through the keys' edits (the keymap's person layer, or an app's own), with what each
// did said once. DOM-free: the view (`help-view.tsx`) renders it, a test or an agent drives it.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { searchTakes } from './match.js';
import { chordId, chordKeys, formatChord } from './keys.js';
import type { Keymap, KeyConflict } from './keymap.js';
import type { CommandManager } from './manager.js';
import type { CommandDefinition, KeyChord } from './types.js';

/** A mouse or touch binding as Help lists it: what it does, and the input (keys and a gesture, in order). */
export interface InputBinding {
  readonly action: string;
  /** ['Shift', 'Click'], ['Right drag']. */
  readonly input: readonly string[];
  /** Another way to do the same (a trackpad gesture, a touch). */
  readonly or?: readonly string[];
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
}

export const DefaultKeysLabels: KeysLabels = {
  recorded: (command, keys, shared) =>
    `${command}: ${keys}${shared.length ? `, also used by ${shared.join(' and ')}` : ''}.`,
  cleared: (command) => `${command}: no key.`,
  reset: (command, keys) => `${command}: ${keys ?? 'no key'} again.`,
  resetAll: 'Every key is back to its default.',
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
  /** `<category> <scope>`. */
  readonly id: string;
  readonly title: string;
  readonly scope: string;
  readonly commands: readonly CommandDefinition<Ctx>[];
}

export interface KeysModelOptions {
  readonly labels?: Partial<KeysLabels>;
  /** Where changes go; default the keymap's person layer. */
  readonly edits?: KeyEdits;
}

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
  /** The listed commands the search takes, by area and scope, in the order of their first command. */
  readonly areas: ReadonlyState<readonly KeyArea<Ctx>[]>;
  /** Commands on one key in one scope (commands §6.4), the one that runs first. */
  readonly conflicts: ReadonlyState<readonly KeyConflict<Ctx>[]>;
  /** Commands with no key now, by title: what a key can be given to. */
  readonly keyless: ReadonlyState<readonly CommandDefinition<Ctx>[]>;

  constructor(manager: CommandManager<Ctx>, options: KeysModelOptions = {}) {
    this.#manager = manager;
    this.#labels = { ...DefaultKeysLabels, ...options.labels };
    const keymap = manager.keymap;
    const edits = options.edits ?? keymapEdits(keymap);
    this.#edits = edits;
    this.recording = derive(this.#recording, (r) => r?.id);
    this.recordMode = derive(this.#recording, (r) => r?.mode);
    this.listed = derive([manager.commands, keymap.layers, edits.remapped, this.recording], (all, _, remapped, rec) =>
      all.filter((c) => manager.shortcuts(c).length > 0 || remapped.has(c.id) || c.id === rec),
    );
    this.areas = derive([this.listed, this.query, this.recording], (list, q, rec) => {
      const by = new Map<string, { id: string; title: string; scope: string; commands: CommandDefinition<Ctx>[] }>();
      for (const c of list) {
        if (c.id !== rec && !searchTakes(keySearchText(c, manager.shortcuts(c)), q)) continue;
        // the keymap's `scopeOf`, inline: Help's chunk then reaches no runtime of the keymap (an app's start budget)
        const scope = edits.scopeOf?.(c.id) ?? (c.scope && c.scope !== 'global' ? c.scope : 'global');
        const id = `${c.category} ${scope}`;
        const at = by.get(id);
        if (at) at.commands.push(c);
        else by.set(id, { id, title: c.category, scope, commands: [c] });
      }
      return [...by.values()];
    });
    this.conflicts = edits.conflicts
      ? (edits.conflicts as ReadonlyState<readonly KeyConflict<Ctx>[]>)
      : derive([manager.commands, keymap.layers], (all) => keymap.conflicts(all), sameList);
    this.keyless = derive([manager.commands, keymap.layers], (all) =>
      all.filter((c) => manager.shortcuts(c).length === 0).sort((a, b) => a.title.localeCompare(b.title)),
    );
  }

  get manager(): CommandManager<Ctx> {
    return this.#manager;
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
   * What the last change did, to be said once (a polite live region): the same text again (Reset all twice) toggles a
   * trailing no-break space, so the region is told and says it again (as `StatusModel.spoken`).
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
        ),
      );
    });
  }

  /** Takes the command's keys away (the person's `null`). */
  clear(id: string): void | Promise<void> {
    const c = this.#manager.get(id);
    if (!c) return;
    return after(this.#edits.remap(id, null), () => this.#say(this.#labels.cleared(c.title)));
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
