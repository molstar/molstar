/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A captioned button's name (styles §10, a name holds the visible words; WCAG 2.5.3): a toolbar's and the rail's. Its
// own module, so the rail loads it on its first caption only (the shell view's size).

/** ARIA's names (`aria-keyshortcuts`) of what `formatChord` and `keyHint` show: modifiers, then named keys. */
const Aria: Readonly<Record<string, string>> = {
  '⌃': 'Control',
  '⌥': 'Alt',
  '⇧': 'Shift',
  '⌘': 'Meta',
  ctrl: 'Control',
  alt: 'Alt',
  shift: 'Shift',
  meta: 'Meta',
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
};

/** One chord as shown: its modifiers (macOS's symbols, or words each with its `+`), then its key. */
const Chord = /^((?:[⌃⌥⇧⌘]|(?:ctrl|alt|shift|meta)\+)+)(\S+)$/iu;

/**
 * A key hint as shown (`⌘K`, `⇧⌘Z`, `Ctrl+Shift+Z`, `Alt+↑`) in `aria-keyshortcuts`' syntax (`Meta+K`,
 * `Control+Shift+Z`); undefined for text that is not a chord with a modifier (a word, a count, a key alone: a caption
 * of one letter reads as a word).
 */
export function keyShortcutOf(text: string): string | undefined {
  const m = Chord.exec(text.trim());
  const k = m?.[2] ?? '';
  const key = Aria[k.toLowerCase()] ?? (/^(.|F\d\d?)$/u.test(k) ? k.toUpperCase() : undefined);
  return key && [...m![1].match(/[⌃⌥⇧⌘]|\w+/gu)!.map((x) => Aria[x.toLowerCase()]), key].join('+');
}

/** A captioned button's accessible name and the shortcut its caption shows, if it shows one. */
export interface CaptionName {
  readonly name: string;
  /** `aria-keyshortcuts`: the caption is a key (`⌘K`), not words to read; undefined otherwise. */
  readonly keys: string | undefined;
}

/**
 * The name of a button titled `title` showing `caption`: a key (`⌘T`) is its shortcut, out of the name ("Theme");
 * words are in it, whole: the title alone when it says them as shown, else the caption, ", ", the title ("12 picked,
 * Pick"). A title that holds its caption reads best; the prefix is for one that does not.
 */
export function captionName(title: string, caption = ''): CaptionName {
  const keys = keyShortcutOf(caption);
  const name = keys || title.toLocaleLowerCase().includes(caption.toLocaleLowerCase()) ? title : `${caption}, ${title}`;
  return { name, keys };
}
