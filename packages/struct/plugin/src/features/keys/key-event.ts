/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// One key path (plugin › Keys): `@molstar/ui`'s `manager.handleKey(event)` reads a keydown as the plugin's key input,
// so a viewer that calls it runs a key once, through `core.behavior.keys`. The keydown is read as ui reads it (commands
// §6.1–6.2): repeats, IME and handled events ignored; in a text field only ⌘/Ctrl chords without Alt; a control that
// steps with arrows keeps plain keys; a control a press activates (a button, a link, a check) keeps Space and Enter;
// the scope the nearest `data-msui-scope` around the target. DOM-free: an event is
// the fields it has. (ui keeps these readers private; exported, this would reuse them.)

import { chordFromEvent, chordId, type KeyEventLike } from '@molstar/ui/commands/keys';
import { ScopeAttribute } from '@molstar/ui/commands/keymap';
import type { ModifierKeys } from '../../behaviors/types.js';

const NotText = /* @__PURE__ */ new Set([
  'button',
  'checkbox',
  'radio',
  'range',
  'color',
  'file',
  'image',
  'reset',
  'submit',
]);
const KeyRoles = /* @__PURE__ */ new Set([
  'slider',
  'spinbutton',
  'radio',
  'tab',
  'menuitem',
  'option',
  'treeitem',
  'listbox',
]);

const PressRoles = /* @__PURE__ */ new Set([
  'button',
  'link',
  'checkbox',
  'switch',
  'menuitemcheckbox',
  'menuitemradio',
]);

interface NodeLike {
  getAttribute?(name: string): string | null;
  tagName?: string;
  type?: string;
  isContentEditable?: boolean;
  parentNode?: unknown;
  host?: unknown;
}

const attribute = (n: unknown, name: string) => {
  const node = n as NodeLike | null | undefined;
  return node && typeof node.getAttribute === 'function' ? node.getAttribute(name) : null;
};

function typesText(target: unknown): boolean {
  const t = target as NodeLike | null | undefined;
  if (!t || typeof t !== 'object') return false;
  if (t.isContentEditable) return true;
  const editable = attribute(t, 'contenteditable');
  if (editable !== null && editable !== 'false') return true;
  const tag = t.tagName?.toUpperCase();
  if (tag === 'TEXTAREA' || tag === 'SELECT') return true;
  return tag === 'INPUT' && !NotText.has((t.type ?? 'text').toLowerCase());
}

function usesKeys(target: unknown): boolean {
  const t = target as NodeLike | null | undefined;
  if (!t || typeof t !== 'object') return false;
  if (t.tagName?.toUpperCase() === 'INPUT' && /^(range|radio)$/i.test(t.type ?? '')) return true;
  const role = attribute(t, 'role');
  return role !== null && KeyRoles.has(role);
}

/** A control that Space or Enter presses: the press is its own, never a key's command. */
function pressedByKeys(target: unknown): boolean {
  const t = target as NodeLike | null | undefined;
  if (!t || typeof t !== 'object') return false;
  const tag = t.tagName?.toUpperCase();
  if (tag === 'BUTTON' || tag === 'SUMMARY' || (tag === 'A' && attribute(t, 'href') !== null)) return true;
  if (tag === 'INPUT' && NotText.has((t.type ?? '').toLowerCase())) return true;
  const role = attribute(t, 'role');
  return role !== null && PressRoles.has(role);
}

/** The nearest scope around the event's target: its composed path, else its ancestors; `global` without one. */
function scopeOf(e: KeyEventLike): string {
  const path = e.composedPath?.();
  if (path?.length) {
    for (const n of path) {
      const s = attribute(n, ScopeAttribute);
      if (s) return s;
    }
    return 'global';
  }
  let node = e.target as NodeLike | null | undefined;
  for (let i = 0; node && i < 256; i++) {
    const s = attribute(node, ScopeAttribute);
    if (s) return s;
    node = (node.parentNode ?? node.host) as NodeLike | null | undefined;
  }
  return 'global';
}

/** A keydown as the plugin's key input: the chord, its modifiers and scope; `undefined` when it is not one to run. */
export function keyInputOf(
  e: KeyEventLike,
  mac: boolean,
): { key: string; modifiers: ModifierKeys; scope: string } | undefined {
  if (e.defaultPrevented || e.repeat || e.isComposing || e.key === 'Process') return undefined;
  const chord = chordFromEvent(e, mac);
  if (!chord) return undefined;
  const target = e.composedPath?.()[0] ?? e.target;
  const plain = !chord.mod && !chord.alt && !chord.shift;
  if (typesText(target) && !(chord.mod && !chord.alt)) return undefined;
  if (plain && usesKeys(target)) return undefined;
  if (plain && (chord.key === ' ' || chord.key.toLowerCase() === 'enter') && pressedByKeys(target)) return undefined;
  const modifiers = { shift: !!e.shiftKey, alt: !!e.altKey, control: !!e.ctrlKey, meta: !!e.metaKey };
  return { key: chordId(chord), modifiers, scope: scopeOf(e) };
}
