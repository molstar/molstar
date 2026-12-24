/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { InputBindingGroup, InputWay } from '@molstar/ui/commands/keys-model';
import { chordKeys, formatChord, isMac, type KeyChord } from '@molstar/ui/keys/keys';
import { type GestureBinding, parseChord } from './bindings.js';
import { changeKindOf } from './commands.js';
import type { SeqViewer } from './viewer.js';

// What the view answers to (_spec/behaviors.md "Input", The keys panel), as data: generated from the viewer's commands with
// their keys (`view.keys`, else a command's shortcut, as the input reads them) and from the binding table's gestures,
// never hand-written; grouped (move, zoom, select, edit, view), each entry a command or a method once with every key
// and gesture that runs it. The keys panel draws it; a host draws its own from the same list (`ways`: its caps).

export type KeyGroupId = 'move' | 'zoom' | 'select' | 'edit' | 'view';

/** One thing the view does, with what runs it: its keys as the platform writes them and its gestures. */
export interface KeyEntry {
  /** The command's id, or the method's name (`pan`, `drag-select`). */
  readonly action: string;
  /** What it does: the command's title. */
  readonly name: string;
  readonly keys: readonly string[];
  readonly gestures: readonly string[];
  /** The same as caps, for a list of keys (`InputBinding`): each key, then each gesture once with all it works on. */
  readonly ways: readonly InputWay[];
}

export interface KeyGroup {
  readonly id: KeyGroupId;
  readonly title: string;
  readonly entries: readonly KeyEntry[];
}

const GroupTitles: Readonly<Record<KeyGroupId, string>> = {
  move: 'Move',
  zoom: 'Zoom',
  select: 'Select',
  edit: 'Edit',
  view: 'View',
};

/** The model methods by name (a binding's action that is no command). */
const MethodNames: Readonly<Record<string, string>> = {
  pan: 'Pan',
  zoom: 'Zoom',
  'drag-select': 'Select a range',
  'drag-add': 'Add a range',
  'drag-subtract': 'Remove a range',
  'drag-extend': 'Extend the range',
};

const GestureWords: Readonly<Record<string, string>> = {
  click: 'Click',
  'double-click': 'Double-click',
  drag: 'Drag',
  wheel: 'Wheel',
  pinch: 'Pinch',
  'back-button': 'Back button',
  'forward-button': 'Forward button',
};

const TargetWords: Readonly<Record<string, string>> = {
  any: '',
  cell: 'on data',
  item: 'on an item',
  row: 'on a row',
  column: 'on a column',
  track: 'on a track',
  empty: 'on empty space',
  axis: 'on an axis',
  break: 'on a break',
  'header-slot': 'on a header’s action',
  'header-state': 'on a header’s state',
  'header-label': 'on a track’s label',
  'section-header': 'on a section’s header',
  'section-fold': 'on a section’s chevron',
  window: 'on a window',
  'tree-node': 'on a tree node',
  'tree-toggle': 'on the tree’s toggle',
  'summary-row': 'on a folded clade',
  'column-title': 'on a column title',
  'columns-hidden': 'on the hidden columns',
};

/** The group of a command or a method, by what it changes. */
function groupOf(action: string): KeyGroupId {
  if (
    action === 'pan' ||
    /^(view\.pan-|cursor\.(prev|next|up|down|prev-feature|next-feature)$|window\.pan-)/.test(action)
  )
    return 'move';
  if (action === 'zoom' || /^(view\.(zoom-|fit)|rows\.zoom-|window\.(grow|shrink)|navigator\.zoom)/.test(action))
    return 'zoom';
  if (/^drag-|^selection\.(?!bookmark|copy)|^cursor\.|^clades\.select/.test(action) && action !== 'cursor.focus')
    return 'select';
  if (changeKindOf(action) === 'patch' || changeKindOf(action) === 'preview') return 'edit';
  return 'view';
}

/** A gesture's modifiers and word, and what it works on (none: anywhere). */
function gestureOf(b: GestureBinding): { chord: KeyChord; space: boolean; where: string } {
  const word = GestureWords[b.gesture] ?? b.gesture;
  const mods = b.modifiers === '*' ? [] : (b.modifiers ?? []);
  const chord: KeyChord = {
    key: word,
    ...(mods.includes('shift') ? { shift: true } : {}),
    ...(mods.includes('mod') ? { mod: true } : {}),
    ...(mods.includes('alt') ? { alt: true } : {}),
  };
  return { chord, space: mods.includes('space'), where: TargetWords[b.target] ?? `on ${b.target}` };
}

/** What several gestures alike work on, as one: `on data, an item`; empty when one works anywhere. */
function joinWhere(all: readonly string[]): string {
  if (all.includes('')) return '';
  return all.map((w, i) => (i && w.startsWith('on ') ? w.slice(3) : w)).join(', ');
}

/** The view's keys and gestures, grouped; empty groups left out. */
export function describeKeys(viewer: SeqViewer, mac = isMac()): KeyGroup[] {
  interface Entry {
    action: string;
    name: string;
    keys: string[];
    gestures: string[];
    ways: { input: string[]; where: string[] }[];
  }
  const entries = new Map<string, Entry>();
  const entry = (action: string, name: string) => {
    let e = entries.get(action);
    if (!e) entries.set(action, (e = { action, name, keys: [], gestures: [], ways: [] }));
    return e;
  };
  // the commands' keys, as the input matches them: the configured chords, else the shortcut
  const configured = viewer.config.view.keys;
  for (const c of viewer.commands) {
    const listed = configured[c.id];
    const chords = listed
      ? listed.map(parseChord).filter((k): k is KeyChord => k !== undefined)
      : c.shortcut
        ? [c.shortcut]
        : [];
    if (!chords.length) continue;
    const e = entry(c.id, c.title);
    for (const k of chords) {
      const text = formatChord(k, mac);
      if (e.keys.includes(text)) continue;
      e.keys.push(text);
      e.ways.push({ input: chordKeys(k, mac), where: [''] });
    }
  }
  // the gestures: what each binding runs (the hover is the pointer itself: left out)
  for (const b of viewer.bindings.bindings) {
    if (!b.action || b.action === 'hover') continue;
    const name = MethodNames[b.action] ?? viewer.commands.find((c) => c.id === b.action)?.title ?? b.action;
    const e = entry(b.action, name);
    const { chord, space, where } = gestureOf(b);
    const text = `${space ? 'Space+' : ''}${formatChord(chord, mac)}${where ? ` ${where}` : ''}`;
    if (e.gestures.includes(text)) continue;
    e.gestures.push(text);
    const input = [...(space ? ['Space'] : []), ...chordKeys(chord, mac)];
    const same = e.ways.find((w) => w.input.join(' ') === input.join(' '));
    if (same) same.where.push(where);
    else e.ways.push({ input, where: [where] });
  }
  const groups: KeyGroup[] = [];
  for (const id of ['move', 'zoom', 'select', 'edit', 'view'] as const) {
    const of = [...entries.values()]
      .filter((e) => groupOf(e.action) === id)
      .map((e) => ({
        ...e,
        ways: e.ways.map((w): InputWay => {
          const on = joinWhere(w.where);
          return { input: w.input, ...(on ? { on } : {}) };
        }),
      }));
    if (of.length) groups.push({ id, title: GroupTitles[id], entries: of });
  }
  return groups;
}

/** The same, as the library's list of bindings reads it (`BindingGroups`). */
export const keyBindings = (viewer: SeqViewer, mac = isMac()): InputBindingGroup[] =>
  describeKeys(viewer, mac).map((g) => ({
    title: g.title,
    bindings: g.entries.map((e) => ({ action: e.name, ...e.ways[0], or: e.ways.slice(1) })),
  }));
