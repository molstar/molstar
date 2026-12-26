/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Help's model (viewer › Help), DOM-free: the Basics, the command keys by area and scope with Change keys (`@molstar/ui`'s
// `KeysModel` over the plugin's command manager, its edits the keys behavior's table: plugin › Keys), the canvas's camera
// gestures read from the engine, and what a click does by mode from the active gesture behaviors' `explain`. One search
// (`keys.query`) over all of it. Nothing here is written by hand that the plugin or the engine says.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { Binding } from '@molstar/core/util/binding';
import type { StructPlugin, StructResult } from '@molstar/struct-plugin';
import { personKeys, remapUpdate } from '@molstar/struct-plugin/features/keys/remap';
import { chordId, chordKeys, formatChord, isMac, type KeyChord, parseChord } from '@molstar/ui/keys/keys';
import type { KeyConflict, KeyShadow } from '@molstar/ui/commands/keymap';
import {
  type InputBinding,
  type InputBindingGroup,
  type InputBindingTable,
  type KeyEdits,
  KeysModel,
} from '@molstar/ui/commands/keys-model';
import type { CommandManager } from '@molstar/ui/commands/manager';
import type { CommandDefinition } from '@molstar/ui/commands/types';

/**
 * What Help reads of the engine and the plugin (its button flags, the bindings' reader), handed
 * in by the tab (`help-tab.ts`, loaded at start with them): the chunk reaches no module the start loads, so it adds no
 * shared chunk to the start (viewer › Help).
 */
export interface HelpReaders {
  /** Button flags (`ButtonsType.Flag`) and their test. */
  readonly buttons: {
    has(buttons: number, flag: number): boolean;
    readonly Flag: {
      readonly Primary: number;
      readonly Secondary: number;
      readonly Auxilary: number;
      readonly Forth: number;
    };
  };
  readonly canonicalBinding: (key: string) => string | undefined;
  /** The command a binding runs in this composition (its fallback without the feature). */
  readonly boundCommand: (command: string, has: (id: string) => boolean) => string | undefined;
}

/** What Help's views run: the person's runs (`viewer.run`). */
export type HelpRun = (id: string, args?: object) => Promise<StructResult>;

/** A line of the Basics: what to do first, its keys (a command's, as the keymap has them now) and a button that runs it. */
export interface HelpBasic {
  readonly id: string;
  readonly title: string;
  readonly text: string;
  /** Words the search also takes. */
  readonly alias?: string;
  /** The command it is about, where no button names it: not there without it. */
  readonly needs?: string;
  /** The commands whose keys the line shows (as the keymap has them now). */
  readonly keys?: readonly string[];
  /** The button: its label and the command it runs. */
  readonly action?: { readonly label: string; readonly command: string; readonly args?: object };
}

/** The Basics (load, select, focus, color, show as, image, commands, undo), each through a command (viewer › Help). */
export const HelpBasics: readonly HelpBasic[] = [
  {
    id: 'load',
    title: 'Load',
    text: 'Open a structure from Home, or drop a file on the canvas.',
    alias: 'open file pdb mmcif download fetch',
    action: { label: 'Home', command: 'view.open', args: { view: 'core.tab.home' } },
  },
  {
    id: 'select',
    title: 'Select',
    text: 'Turn on Select mode, then click: a click adds, a click on what is selected removes it, Shift+click adds a range.',
    alias: 'pick',
    action: { label: 'Select mode', command: 'selection.set-mode', args: { mode: 'select' } },
  },
  {
    id: 'focus',
    title: 'Focus',
    text: 'Double-click what to look at: it and its surroundings show; in Interact mode a click focuses too. A click on it again, or on nothing, ends it.',
    alias: 'zoom center surroundings',
    needs: 'focus.set',
  },
  // v5's help sections, each still a line: Coloring, Representations, Create an image
  {
    id: 'color',
    title: 'Color',
    text: 'Select, then Color in the selection bar; a representation’s theme is in Scene.',
    alias: 'coloring colour theme',
    action: { label: 'Scene', command: 'view.open', args: { view: 'core.tab.scene' } },
  },
  {
    id: 'show-as',
    title: 'Show as',
    text: 'Select, then Show as in the selection bar (cartoon, sticks, surface); presets are in Home.',
    alias: 'representation style preset hide',
  },
  {
    id: 'image',
    title: 'Image',
    text: 'Export an image of the canvas at the size you choose.',
    alias: 'screenshot picture png resolution',
    keys: ['view.export'],
    action: { label: 'Export image…', command: 'view.export', args: { section: 'image' } },
  },
  {
    id: 'commands',
    title: 'Commands',
    text: 'Everything here is a command: search them all.',
    alias: 'palette menu search',
    keys: ['view.open-commands'],
    action: { label: 'Search commands', command: 'view.open-commands' },
  },
  {
    id: 'undo',
    title: 'Undo',
    text: 'Undo and redo your changes.',
    alias: 'redo history',
    keys: ['history.undo', 'history.redo'],
    action: { label: 'Undo', command: 'history.undo' },
  },
];

/** The modes a click's meaning follows (`models.selection.mode`), as the table's columns. */
const Modes: readonly (readonly [mode: string, title: string])[] = [
  ['interact', 'Interact'],
  ['select', 'Select'],
];

/** The gestures in the order the table lists them, with their names. */
const Gestures: Readonly<Record<string, string>> = {
  click: 'Click',
  'click-link': 'Click a link',
  dblclick: 'Double click',
  'click-empty': 'Click on nothing',
  'dblclick-empty': 'Double click on nothing',
  drag: 'Drag',
};
const GestureOrder = Object.keys(Gestures);

/** A gesture behavior's line read: on the canvas (or every surface), its gesture, modifiers and mode. */
interface ClickLine {
  readonly surface: string;
  readonly gesture: string;
  readonly mods: readonly string[];
  readonly mode: string | undefined;
}

function readLine(trigger: string, canonicalBinding: HelpReaders['canonicalBinding']): ClickLine | undefined {
  const key = canonicalBinding(trigger);
  if (!key) return undefined;
  const m = /^([^.+@]+)\.([a-z-]+)((?:\+[a-z]+)*)(?:@([a-z]+))?$/.exec(key);
  if (!m || (m[1] !== 'canvas' && m[1] !== '*')) return undefined;
  return { surface: m[1], gesture: m[2], mods: m[3].split('+').filter(Boolean), mode: m[4] };
}

/** A click's caps: its modifiers as the platform shows them (`mod` is ⌘ or Ctrl), then the gesture. */
function clickInput(gesture: string, mods: readonly string[], mac: boolean): string[] {
  const chord: KeyChord = {
    key: Gestures[gesture] ?? gesture,
    ...(mods.includes('mod') ? { mod: true } : {}),
    ...(mods.includes('alt') ? { alt: true } : {}),
    ...(mods.includes('shift') ? { shift: true } : {}),
  };
  return chordKeys(chord, mac);
}

/** The behaviors' rows that act on a canvas gesture, as `{ behavior, lines }` in registration order. */
interface Explained {
  readonly id: string;
  readonly lines: readonly { readonly trigger: string; readonly label: string }[];
}

/**
 * What a click does on the canvas by mode (viewer › Help): from the active gesture behaviors' `explain` (the bindings
 * behavior's table, a replacement's own lines, a tool's), never from a table alone. In one behavior a line for the canvas
 * comes before one for every surface and a mode's before none (the bindings' own order); several behaviors on one
 * gesture are each said. A label that is a command id shows as its title.
 */
export function clickTable(
  explained: readonly Explained[],
  title: (label: string) => string,
  canonicalBinding: HelpReaders['canonicalBinding'],
  mac = isMac(),
): InputBindingTable {
  const rows = new Map<string, { gesture: string; mods: readonly string[]; cells: string[][] }>();
  for (const b of explained) {
    // per row and mode, the line that wins in this behavior: the canvas's over `*`'s, a mode's over none
    const best = new Map<string, { rank: number; label: string }>();
    for (const l of b.lines) {
      const line = readLine(l.trigger, canonicalBinding);
      if (!line) continue;
      const row = `${line.gesture}+${line.mods.join('+')}`;
      if (!rows.has(row)) rows.set(row, { gesture: line.gesture, mods: line.mods, cells: Modes.map(() => []) });
      const rank = (line.surface === 'canvas' ? 0 : 2) + (line.mode ? 0 : 1);
      for (const [mode] of Modes) {
        if (line.mode && line.mode !== mode) continue;
        const k = `${row}@${mode}`;
        const at = best.get(k);
        if (!at || rank < at.rank) best.set(k, { rank, label: l.label });
      }
    }
    for (const [k, { label }] of best) {
      const [row, mode] = k.split('@');
      const i = Modes.findIndex(([m]) => m === mode);
      const cell = rows.get(row)!.cells[i];
      const text = title(label);
      if (!cell.includes(text)) cell.push(text);
    }
  }
  const order = (g: string) => {
    const i = GestureOrder.indexOf(g);
    return i < 0 ? GestureOrder.length : i;
  };
  const sorted = [...rows.values()].sort(
    (a, b) =>
      order(a.gesture) - order(b.gesture) ||
      a.mods.length - b.mods.length ||
      a.mods.join().localeCompare(b.mods.join()),
  );
  return {
    title: 'Clicks on the canvas',
    modes: Modes.map(([, t]) => t),
    rows: sorted
      .filter((r) => r.cells.some((c) => c.length))
      .map((r) => ({
        input: clickInput(r.gesture, r.mods, mac),
        actions: r.cells.map((c) => (c.length ? c.join('; ') : undefined)),
      })),
  };
}

// --- The camera's gestures, the engine's (its trackball's bindings: never copied) ---

/** A trigger's caps, or undefined for one this viewer has no input for (a gamepad's, a headset's). */
function triggerCaps(
  t: Binding.Trigger,
  scroll: boolean,
  mac: boolean,
  B: HelpReaders['buttons'],
): string[] | undefined {
  const caps: string[] = [];
  const m = t.modifiers;
  if (m?.control) caps.push(mac ? '⌃' : 'Ctrl');
  if (m?.alt) caps.push(mac ? '⌥' : 'Alt');
  if (m?.shift) caps.push(mac ? '⇧' : 'Shift');
  if (m?.meta) caps.push(mac ? '⌘' : 'Meta');
  if (t.code !== undefined) {
    const code = t.code;
    if (code.startsWith('Gamepad')) return undefined;
    const name = /^Key([A-Z])$/.exec(code)?.[1] ?? /^Digit([0-9])$/.exec(code)?.[1];
    const arrows: Record<string, string> = {
      PageUp: 'Page Up',
      PageDown: 'Page Down',
      ArrowUp: '↑',
      ArrowDown: '↓',
      ArrowLeft: '←',
      ArrowRight: '→',
    };
    caps.push(name ?? arrows[code] ?? code.replace(/(Left|Right)$/, ''));
    return caps;
  }
  const b = t.buttons;
  if (b === undefined) return undefined;
  if (scroll) caps.push('Wheel');
  else if (B.has(b, B.Flag.Primary)) caps.push('Drag');
  else if (B.has(b, B.Flag.Secondary)) caps.push('Right drag');
  else if (B.has(b, B.Flag.Auxilary)) caps.push('Middle drag');
  else if (B.has(b, B.Flag.Forth)) caps.push('Three-finger drag');
  else return undefined;
  return caps;
}

/**
 * The camera's gestures (rotate, pan, zoom, clip, the movement keys) as the engine's trackball binds them (v5's "Moving
 * in 3D"): its bindings read, each with its first input and another after "or". Not remappable here (the engine's).
 */
export function cameraBindings(
  readers: HelpReaders,
  bindings: Readonly<Record<string, Binding>>,
  mac = isMac(),
): InputBindingGroup {
  const out: InputBinding[] = [];
  for (const [name, binding] of Object.entries(bindings)) {
    // not a binding, or one with no trigger this viewer has an input for (`Binding.Empty`): nothing shown
    if (!Array.isArray(binding?.triggers)) continue;
    const scroll = name.startsWith('scroll');
    const inputs = binding.triggers
      .map((t) => triggerCaps(t, scroll, mac, readers.buttons))
      .filter((c): c is string[] => !!c && c.length > 0);
    if (!inputs.length) continue;
    out.push({ action: binding.action, input: inputs[0], ...(inputs[1] ? { or: inputs[1] } : {}) });
  }
  return { title: 'Camera', bindings: out };
}

// --- Change keys: the plugin's keys behavior as the keys' edits ---

/**
 * The keys' edits over the plugin (plugin › Keys): a remap, a clear and a reset are each one `behavior.update` of the
 * keys behavior's table, run as the person's (kept like any preference); Reset all takes the person's entries away. The
 * person's entries are the keys model's `person`; a conflict is the keymap's, the one that runs first.
 */
export function pluginKeyEdits(plugin: StructPlugin, run: HelpRun, readers: HelpReaders): KeyEdits {
  const keys = plugin.models.keys;
  const person = personKeys(plugin.models.settings);
  const manager = plugin.commands as unknown as CommandManager<object>;
  const update = (entries: Parameters<typeof remapUpdate>[0]) => run('behavior.update', remapUpdate(entries));
  return {
    remapped: derive(person, (t) => new Set(Object.keys(t))),
    remap: (id, chords) => update({ [id]: chords === null ? null : chords.map(chordId) }),
    reset: (id) => update({ [id]: undefined }),
    resetAll: () => update(Object.fromEntries(Object.keys(person.value).map((id) => [id, undefined]))),
    scopeOf: (id) => keys.keymap.value.bindings.find((b) => b.command === id)?.scope,
    conflicts: derive([keys.keymap, manager.commands], (k) =>
      k.conflicts
        .map((c) => ({
          chord: parseChord(c.key),
          scope: c.scope,
          commands: [c.runs, ...c.shadowed]
            .map((id) => manager.get(id))
            .filter((x): x is CommandDefinition<object> => x !== undefined),
        }))
        .filter((c) => c.commands.length > 1),
    ) as ReadonlyState<readonly KeyConflict<object>[]>,
    shadows: derive([keys.keymap, manager.commands], (k) =>
      k.shadows.flatMap((x) => {
        const runs = manager.get(x.runs);
        const shadowed = x.shadowed
          .map((id) => manager.get(id))
          .filter((c): c is CommandDefinition<object> => c !== undefined);
        return runs && shadowed.length ? [{ chord: parseChord(x.key), scope: x.scope, runs, shadowed }] : [];
      }),
    ) as ReadonlyState<readonly KeyShadow<object>[]>,
  };
}

export class HelpModel {
  readonly keys: KeysModel<object>;
  /** The camera's gestures, the engine's. */
  readonly camera: InputBindingGroup;
  /** What a click does on the canvas by mode, from the active gesture behaviors. */
  readonly clicks: ReadonlyState<readonly InputBindingTable[]>;
  /** The Basics the search takes (all with no search). */
  readonly basics: ReadonlyState<readonly HelpBasic[]>;

  constructor(
    readonly plugin: StructPlugin,
    readonly run: HelpRun,
    readers: HelpReaders,
  ) {
    const manager = plugin.commands as unknown as CommandManager<object>;
    // Help keeps a way in without its key (`?`): said when the key is cleared or given away
    const reachable = { 'help.show': 'Help still opens from the command menu.' };
    this.keys = new KeysModel(
      manager,
      'keys' in plugin.models ? { edits: pluginKeyEdits(plugin, run, readers), reachable } : { reachable },
    );
    this.camera = cameraBindings(readers, plugin.config.camera.bindings);
    const title = (label: string) =>
      manager.get(readers.boundCommand(label, (id) => !!manager.get(id)) ?? label)?.title ?? label;
    this.clicks = derive(plugin.models.behaviors, (list) => {
      const explained = list
        .filter((b) => b.state === 'on' && b.triggers.some((t) => 'gesture' in t))
        .map((b) => ({ id: b.id, lines: plugin.behaviors.explain(b.id as never) ?? [] }));
      const table = clickTable(explained, title, readers.canonicalBinding);
      return table.rows.length ? [table] : [];
    });
    this.basics = derive([this.keys.query, manager.keymap.layers], () =>
      HelpBasics.filter((b) => (!b.needs || plugin.commands.get(b.needs)) && this.keys.matches(this.basicText(b))),
    );
  }

  /** Whether a line's button leads anywhere here (a view left out: none). */
  offers(command: string, args?: object): boolean {
    return this.plugin.commands.offers(command, { ...args });
  }

  /** The keys a Basics line shows now (each command's, as the keymap has them). */
  basicKeys(b: HelpBasic): KeyChord[] {
    const manager = this.keys.manager;
    return (b.keys ?? []).flatMap((id) => {
      const c = manager.get(id);
      return c ? [...manager.shortcuts(c)] : [];
    });
  }

  /** What the search reads of a Basics line: its title, text, words and keys as shown. */
  basicText(b: HelpBasic): string {
    const keys = this.basicKeys(b).flatMap((k) => [formatChord(k, true), formatChord(k, false)]);
    return `${b.title} ${b.text} ${b.alias ?? ''} ${keys.join(' ')}`;
  }

  dispose(): void {
    this.keys.cancel();
  }
}
