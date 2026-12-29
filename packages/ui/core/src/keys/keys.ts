/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Chords (keys §1): written once with `mod`, shown per platform, compared by id, matched against key events,
// recorded from them. DOM-free: an event is anything with the fields read.

import { isApplePlatform } from '@molstar/core/util/browser';

/** A key with its modifiers, e.g. `{ key: 't', alt: true }`. */
export interface KeyChord {
  key: string;
  alt?: boolean;
  shift?: boolean;
  /** ⌘ on macOS, Ctrl elsewhere. */
  mod?: boolean;
}

/** The fields of a keydown the key layer reads. */
export interface KeyEventLike {
  key: string;
  altKey?: boolean;
  shiftKey?: boolean;
  metaKey?: boolean;
  ctrlKey?: boolean;
  /** Layout-independent key, e.g. "KeyT": read when `key` is not a plain letter (⌥T on macOS is "†"). */
  code?: string;
  /** Where the key went; a text-entry target keeps keys that type. */
  target?: unknown;
  /** A DOM event's composed path: across a shadow root `target` is its host, the path's first item the real one. */
  composedPath?(): EventTarget[];
  isComposing?: boolean;
  repeat?: boolean;
  defaultPrevented?: boolean;
}

/**
 * The platform the keys are for (keys §1): `mac` (⌘ is `mod`) or not (Ctrl is). Detected once from the browser
 * (core's `isApplePlatform`, false outside one); a host may set it (tests, a forced platform). Every default of `mac`
 * below reads it.
 */
export const KeyPlatform: { mac: boolean } = { mac: isApplePlatform() };

/** Is ⌘ the command key here? Elsewhere `mod` is Ctrl. */
export function isMac(): boolean {
  return KeyPlatform.mac;
}

const MacKeys = { mod: '⌘', alt: '⌥', shift: '⇧' };
const OtherKeys = { mod: 'Ctrl', alt: 'Alt', shift: 'Shift' };
const Named: Readonly<Record<string, string>> = {
  arrowup: '↑',
  arrowdown: '↓',
  arrowleft: '←',
  arrowright: '→',
  escape: 'Esc',
  enter: '↵',
  backspace: '⌫',
  delete: '⌦',
  ' ': 'Space',
};

/** The key caps of a chord for this platform: `['⌘', 'K']` on macOS, `['Ctrl', 'K']` elsewhere (a `kbd` each). */
export function chordKeys(chord: KeyChord, mac = isMac()): string[] {
  const names = mac ? MacKeys : OtherKeys;
  const keys: string[] = [];
  // macOS order is ⌥⇧⌘; elsewhere Ctrl+Alt+Shift.
  if (mac) {
    if (chord.alt) keys.push(names.alt);
    if (chord.shift) keys.push(names.shift);
    if (chord.mod) keys.push(names.mod);
  } else {
    if (chord.mod) keys.push(names.mod);
    if (chord.alt) keys.push(names.alt);
    if (chord.shift) keys.push(names.shift);
  }
  const key = chord.key.toLowerCase();
  keys.push(Named[key] ?? (key.length === 1 ? key.toUpperCase() : chord.key));
  return keys;
}

/** A chord as text: `⌘K` on macOS, `Ctrl+K` elsewhere. */
export function formatChord(chord: KeyChord, mac = isMac()): string {
  return chordKeys(chord, mac).join(mac ? '' : '+');
}

/**
 * A key hint written as text (`mod+S`, `Alt+↑`, `Shift+mod+Z`, ARIA's `Control+Shift+Z`) as this platform shows it
 * (`⌘S`, `⌥↑`, `⇧⌘Z`, `⌃⇧Z` on macOS; `Ctrl+S`, `Alt+↑`, `Ctrl+Shift+Z` elsewhere): every shown key goes through here or
 * `formatChord`, so "mod" is never shown (keys §1). `mod` is ⌘ on macOS and Ctrl elsewhere; Control is ⌃ on
 * macOS, Meta ⌘ (a real Control chord never shows as ⌘). The key `+` is written last (`mod++`). Text that is no chord is
 * kept (`F2`, `⌘K`), a named key as its symbol (`ArrowUp`: `↑`). Only key hints come here: a value is shown as it is.
 */
export function keyHint(text: string, mac = isMac()): string {
  const plus = text.endsWith('++');
  const parts = (plus ? text.slice(0, -2) : text).split('+');
  const key = plus ? '+' : parts.pop()!;
  if (!plus && parts.length === 0) return Named[text.toLowerCase()] ?? text;
  if (!key || parts.some((p) => !p)) return text;
  let ctrl = false;
  let alt = false;
  let shift = false;
  let meta = false;
  for (const p of parts) {
    const m = p.toLowerCase();
    if (m === 'mod') mac ? (meta = true) : (ctrl = true);
    else if (m === 'ctrl' || m === 'control') ctrl = true;
    else if (m === 'meta' || m === 'cmd' || m === 'command') meta = true;
    else if (m === 'alt' || m === 'option' || m === 'opt') alt = true;
    else if (m === 'shift') shift = true;
    else return text;
  }
  const k = key.toLowerCase();
  const cap = Named[k] ?? (key.length === 1 ? key.toUpperCase() : key);
  if (mac) return `${ctrl ? '⌃' : ''}${alt ? '⌥' : ''}${shift ? '⇧' : ''}${meta ? '⌘' : ''}${cap}`;
  return [
    ...(ctrl ? ['Ctrl'] : []),
    ...(alt ? ['Alt'] : []),
    ...(shift ? ['Shift'] : []),
    ...(meta ? ['Meta'] : []),
    cap,
  ].join('+');
}

/** ARIA's names of the keys `Named` shows as symbols (`aria-keyshortcuts` uses `KeyboardEvent.key`). */
const AriaNamed: Readonly<Record<string, string>> = {
  // `+` separates keys in `aria-keyshortcuts`: the plus key is named
  '+': 'Plus',
  arrowup: 'ArrowUp',
  arrowdown: 'ArrowDown',
  arrowleft: 'ArrowLeft',
  arrowright: 'ArrowRight',
  escape: 'Escape',
  esc: 'Escape',
  enter: 'Enter',
  backspace: 'Backspace',
  delete: 'Delete',
  ' ': 'Space',
};

/**
 * A chord in `aria-keyshortcuts`' syntax for this platform: `Meta+Shift+Z` on macOS, `Control+Shift+Z` elsewhere
 * (modifiers first, the key last; the plus key `Plus`, as `+` separates keys). Every control with a chord writes it so.
 */
export function ariaKeyShortcut(chord: KeyChord, mac = isMac()): string {
  const keys: string[] = [];
  if (chord.mod) keys.push(mac ? 'Meta' : 'Control');
  if (chord.alt) keys.push('Alt');
  if (chord.shift) keys.push('Shift');
  const key = chord.key.toLowerCase();
  keys.push(AriaNamed[key] ?? (key.length === 1 ? key.toUpperCase() : chord.key));
  return keys.join('+');
}

/** The symbols `formatChord` and `keyHint` show, back as ARIA's key names. */
const MacModifiers: Readonly<Record<string, string>> = { '⌃': 'Control', '⌥': 'Alt', '⇧': 'Shift', '⌘': 'Meta' };
const OtherModifiers: Readonly<Record<string, string>> = { ctrl: 'Control', alt: 'Alt', shift: 'Shift', meta: 'Meta' };
const AriaOfShown: Readonly<Record<string, string>> = {
  '↑': 'ArrowUp',
  '↓': 'ArrowDown',
  '←': 'ArrowLeft',
  '→': 'ArrowRight',
  esc: 'Escape',
  '↵': 'Enter',
  '⌫': 'Backspace',
  '⌦': 'Delete',
  space: 'Space',
  tab: 'Tab',
  home: 'Home',
  end: 'End',
  pageup: 'PageUp',
  pagedown: 'PageDown',
  '+': 'Plus',
};

/**
 * A key hint as shown (`formatChord`'s, `keyHint`'s: `⌘K`, `⇧⌘Z`, `Ctrl+Shift+Z`, `Alt+↑`) in `aria-keyshortcuts`'
 * syntax (`Meta+K`, `Control+Shift+Z`); undefined for text that is not a chord with a modifier (a word, a count, a key
 * alone: a caption of one letter reads as a word). Why: a key shown as a caption is not words to read; a reader hears
 * it as the control's shortcut (styles §10, a name holds the visible words).
 */
export function keyShortcutOf(text: string): string | undefined {
  const t = text.trim();
  const keyOf = (k: string) => {
    if (!k) return undefined;
    const named = AriaOfShown[k.toLowerCase()];
    if (named) return named;
    if (/^F([1-9]|1[0-9]|2[0-4])$/.test(k)) return k;
    return [...k].length === 1 && !/\s/.test(k) ? k.toUpperCase() : undefined;
  };
  // macOS: modifier symbols, then the key (`⇧⌘Z`)
  const mac = /^([⌃⌥⇧⌘]+)(.+)$/u.exec(t);
  if (mac) {
    const key = keyOf(mac[2]);
    return key && [...[...mac[1]].map((m) => MacModifiers[m]), key].join('+');
  }
  // elsewhere: modifiers joined by `+`, then the key (`Ctrl+Shift+Z`, `Ctrl++`: the plus key, `Control+Plus`)
  const plus = t.endsWith('++');
  const parts = (plus ? t.slice(0, -2) : t).split('+');
  const last = plus ? '+' : parts.pop()!;
  if (parts.length === 0 || parts.some((p) => !OtherModifiers[p.toLowerCase()])) return undefined;
  const key = keyOf(last);
  return key && [...parts.map((p) => OtherModifiers[p.toLowerCase()]), key].join('+');
}

/** A key as a control shows it, and as `aria-keyshortcuts` has it. */
export interface KeysLook {
  readonly shown: string;
  readonly aria?: string;
}

/** A key written once (`mod+E`, `Alt+↑`, `Esc`, `M`) as a chord; none for text that is no key. */
function chordOf(text: string): KeyChord | undefined {
  const [, modifiers, last] = /^((?:(?:mod|alt|shift)\+)*)(.+)$/i.exec(text) ?? ['', '', ''];
  const lower = last.toLowerCase();
  const key = Object.keys(Named).find((k) => k === lower || Named[k].toLowerCase() === lower);
  if (!key && [...last].length > 1 && !/^F\d\d?$/.test(last)) return undefined;
  const has = (m: string) => modifiers.toLowerCase().includes(m);
  return { key: key ?? last, mod: has('mod'), alt: has('alt'), shift: has('shift') };
}

/**
 * A control's key, a chord or written once, for this platform: as shown and in `aria-keyshortcuts`' syntax (keys §1);
 * text that is no key is shown as it is and has no ARIA one.
 */
export function keysLook(keys: string | KeyChord, mac = isMac()): KeysLook {
  const chord = typeof keys === 'string' ? chordOf(keys) : keys;
  return chord ? { shown: formatChord(chord, mac), aria: ariaKeyShortcut(chord, mac) } : { shown: keys as string };
}

/** A single character that is not a letter, a digit or a space: it implies its Shift (`?` is Shift+/ on most layouts). */
export function isSymbolKey(key: string): boolean {
  return /^[^\p{L}\p{N}\s]$/u.test(key);
}

/** A chord's identity: two chords with the same id are the same keys (a symbol's Shift is part of the symbol). */
export function chordId(chord: KeyChord): string {
  const key = chord.key.toLowerCase();
  const shift = !!chord.shift && !isSymbolKey(chord.key);
  return `${chord.mod ? 'mod+' : ''}${chord.alt ? 'alt+' : ''}${shift ? 'shift+' : ''}${key}`;
}

/**
 * A chord id back as its chord (keys §1): the inverse of `chordId` (`mod+shift+z`, `alt+arrowleft`, `mod++`), the
 * key in lower case as the id has it; `chordId(parseChord(id)) === id` for every id `chordId` writes.
 */
export function parseChord(id: string): KeyChord {
  let rest = id;
  let mod = false;
  let alt = false;
  let shift = false;
  // the modifiers in `chordId`'s order; one left with nothing after it is the key (`shift` alone, `+`)
  if (rest.startsWith('mod+') && rest.length > 4) {
    mod = true;
    rest = rest.slice(4);
  }
  if (rest.startsWith('alt+') && rest.length > 4) {
    alt = true;
    rest = rest.slice(4);
  }
  if (rest.startsWith('shift+') && rest.length > 6) {
    shift = true;
    rest = rest.slice(6);
  }
  return { key: rest, ...(mod ? { mod: true } : {}), ...(alt ? { alt: true } : {}), ...(shift ? { shift: true } : {}) };
}

/** No modifier at all (an arrow, a letter alone). */
export function isPlainChord(chord: KeyChord): boolean {
  return !chord.mod && !chord.alt && !chord.shift;
}

/** ⌘ or Ctrl without Alt never types a character (Alt does on macOS; Ctrl+Alt is AltGr). */
export function typesNothing(chord: KeyChord): boolean {
  return !!chord.mod && !chord.alt;
}

type Node = {
  tagName?: string;
  type?: string;
  isContentEditable?: boolean;
  getAttribute?(name: string): string | null;
};

/** An element's attribute where the node has `getAttribute` (DOM-free), else null. */
export function attributeOf(node: unknown, name: string): string | null {
  const n = node as Node | null | undefined;
  return n && typeof n.getAttribute === 'function' ? n.getAttribute(name) : null;
}

const NotText = new Set(['button', 'checkbox', 'radio', 'range', 'color', 'file', 'image', 'reset', 'submit']);

/** Does the target take typed text (a text input, a textarea, a select, an editable element)? */
export function typesText(target: unknown): boolean {
  if (!target || typeof target !== 'object') return false;
  const t = target as Node;
  if (t.isContentEditable) return true;
  const editable = attributeOf(t, 'contenteditable');
  if (editable !== null && editable !== 'false') return true;
  const tag = t.tagName?.toUpperCase();
  if (tag === 'TEXTAREA' || tag === 'SELECT') return true;
  return tag === 'INPUT' && !NotText.has((t.type ?? 'text').toLowerCase());
}

const SteppingRoles = new Set(['slider', 'spinbutton', 'radio', 'tab', 'menuitem', 'option', 'treeitem', 'listbox']);
/** The parts of a list, whose rows go up and down: ← → are not theirs (one laid out across prevents what it takes). */
const ListRoles = new Set(['option', 'listbox']);
const SteppingKeys = new Set([
  'arrowup',
  'arrowdown',
  'arrowleft',
  'arrowright',
  'home',
  'end',
  'pageup',
  'pagedown',
  ' ',
  'enter',
]);

const isSideways = (key: string) => key === 'arrowleft' || key === 'arrowright';

/** Does the key move or scroll what has the focus where nothing takes it (an arrow, Home, End, Page, Space, Enter)? */
export function isSteppingKey(key: string): boolean {
  return SteppingKeys.has(key.toLowerCase());
}

/** Does the focused element scroll sideways itself (a wide table, a block of code)? */
function scrollsSideways(target: unknown): boolean {
  const el = target as Element;
  if (typeof Element === 'undefined' || !(target instanceof Element) || el.scrollWidth <= el.clientWidth) return false;
  return /auto|scroll/.test(getComputedStyle(el).overflowX);
}

/**
 * Does the focused part keep this plain key for itself (commands §6.1): one that steps (a slider, a radio, a tab, a tree
 * row, an option, a menu item) the arrows, Home, End, Page, Space and Enter, but a list's ← and →; one that scrolls
 * sideways ← and →; what is in an open menu, or in a list that floats, every plain key. `path`: the event's composed path, if it has one; `key` in lower case. What types is
 * `typesText`'s.
 */
export function partKeepsKey(target: unknown, path: readonly unknown[] | undefined, key: string): boolean {
  if (!target || typeof target !== 'object') return false;
  if (SteppingKeys.has(key)) {
    const { tagName, type } = target as Node;
    if (tagName?.toUpperCase() === 'INPUT' && /^(range|radio)$/i.test(type ?? '')) return true;
    const role = attributeOf(target, 'role') ?? '';
    const sideways = isSideways(key);
    if (SteppingRoles.has(role) && !(sideways && ListRoles.has(role))) return true;
    if (sideways && scrollsSideways(target)) return true;
  }
  let inList = false;
  let node: unknown = target;
  for (let i = 0; node && i < 256; i++) {
    const role = attributeOf(node, 'role');
    if (role === 'menu') return true;
    inList ||= role === 'listbox';
    if (inList && attributeOf(node, 'popover') !== null) return true;
    const up = node as { parentNode?: unknown; host?: unknown };
    node = path?.length ? path[i + 1] : (up.parentNode ?? up.host);
  }
  return false;
}

/**
 * Is the event an editing chord a text field keeps, wherever it went: exactly Mod+Z, Mod+Shift+Z, Mod+Y (not on macOS,
 * where redo is ⇧⌘Z), Mod+A, Mod+C, Mod+X, Mod+V, Mod+Shift+V (paste as plain text), with no other modifier (⇧⌘A runs
 * its command). The letter by `key`, else by `code` (a non-Latin layout).
 */
export function isFieldChord(e: KeyEventLike, mac = isMac()): boolean {
  const mod = mac ? !!e.metaKey : !!e.ctrlKey;
  if (!mod || e.altKey || (mac ? e.ctrlKey : e.metaKey)) return false;
  const lower = e.key.toLowerCase();
  const key = PlainKey.test(lower) ? lower : (codeKey(e, lower) ?? lower);
  if (e.shiftKey) return key === 'z' || key === 'v';
  return key === 'z' || key === 'a' || key === 'c' || key === 'x' || key === 'v' || (key === 'y' && !mac);
}

/** Does the target edit text with those chords: a text field, not a `<select>` (it keeps none of them)? */
export function editsText(target: unknown): boolean {
  return typesText(target) && (target as { tagName?: string }).tagName?.toUpperCase() !== 'SELECT';
}

/**
 * Does a text field keep this chord (commands §6.1): an editing chord (`isFieldChord`) whose target edits text
 * (`editsText`). A host forwarding keys leaves it to the field; `handleKey` never runs a command on it. The target is
 * the composed path's first (across shadow roots), else `target`.
 */
export function fieldKeepsChord(e: KeyEventLike, mac = isMac()): boolean {
  if (!isFieldChord(e, mac)) return false;
  const path = e.composedPath?.();
  return editsText(path?.length ? path[0] : e.target);
}

const PlainKey = /^[a-z0-9]$/;
const CodeKey = /^(?:Key([A-Z])|Digit([0-9]))$/;

/**
 * The letter or digit of the event's `code`, where the key itself is not one (⌥F on macOS is "ƒ"; a non-Latin
 * layout); `key` is the event's key in lower case.
 */
export function codeKey(e: KeyEventLike, key: string): string | undefined {
  if (!e.code || PlainKey.test(key)) return undefined;
  const m = CodeKey.exec(e.code);
  return m ? (m[1] ?? m[2] ?? '').toLowerCase() : undefined;
}

/**
 * Does the event press the chord? The modifiers exactly (the platform's other modifier never: commands do not use it);
 * the key by `key` first, then by `code` when the key is not a plain letter or digit.
 */
export function chordMatches(chord: KeyChord, e: KeyEventLike, mac: boolean): boolean {
  if (!modifiersMatch(chord, e, mac)) return false;
  const want = chord.key.toLowerCase();
  const key = e.key.toLowerCase();
  return key === want || codeKey(e, key) === want;
}

/** Does the event hold the chord's modifiers (`chordMatches` without the key: the per-key index matched it)? */
export function modifiersMatch(chord: KeyChord, e: KeyEventLike, mac: boolean): boolean {
  const mod = mac ? !!e.metaKey : !!e.ctrlKey;
  const other = mac ? !!e.ctrlKey : !!e.metaKey;
  if (!!chord.mod !== mod || other || !!chord.alt !== !!e.altKey) return false;
  // A symbol (`?` is Shift+/ on most layouts) already implies its modifiers; letters and digits match Shift strictly.
  return !(!!chord.shift !== !!e.shiftKey && (chord.shift || !isSymbolKey(chord.key)));
}

/** Does the event ask for the menu of what has the focus: the menu key, or Shift+F10 with no other modifier? */
export function isMenuKey(e: KeyEventLike): boolean {
  return e.key === 'ContextMenu' || (e.key === 'F10' && !!e.shiftKey && !e.altKey && !e.ctrlKey && !e.metaKey);
}

/** Keys that are only modifiers, or that a chord cannot be (Tab moves the focus). */
const NotChordKeys = new Set([
  'Shift',
  'Control',
  'Alt',
  'Meta',
  'OS',
  'CapsLock',
  'Dead',
  'Unidentified',
  'Process',
  'Tab',
]);

/**
 * The chord a keydown is, for recording a remap (commands §6.3): none for a modifier alone, Tab, or the platform's other
 * modifier (Ctrl on macOS, ⊞ elsewhere). ⌥T on macOS types "†": its letter is read from `code`.
 */
export function chordFromEvent(e: KeyEventLike, mac = isMac()): KeyChord | undefined {
  if (NotChordKeys.has(e.key)) return undefined;
  if (mac ? e.ctrlKey : e.metaKey) return undefined;
  const mod = mac ? !!e.metaKey : !!e.ctrlKey;
  let key = e.key;
  const code = CodeKey.exec(e.code ?? '');
  if (code && (e.altKey || mod) && !/^[a-z0-9]$/i.test(key)) key = code[1] ?? code[2] ?? key;
  if (key.length === 1) key = key.toLowerCase();
  const shift = !!e.shiftKey && !isSymbolKey(key);
  return { key, ...(mod ? { mod: true } : {}), ...(e.altKey ? { alt: true } : {}), ...(shift ? { shift: true } : {}) };
}
