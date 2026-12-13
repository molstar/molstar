/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A captioned button's name (styles §10, a name holds the visible words; WCAG 2.5.3): a toolbar's and the rail's.

import { keyShortcutOf } from '../../commands/keys.js';

/** A captioned button's accessible name and the shortcut its caption shows, if it shows one. */
export interface CaptionName {
  readonly name: string;
  /**
   * `aria-keyshortcuts`: the caption is a key (`⌘K`), not words to read, drawn as a hint (`data-key-hint`: no text of
   * the button's); undefined otherwise.
   */
  readonly keys: string | undefined;
}

/**
 * The name of a button titled `title` showing `caption`: a key (`⌘T`) is its shortcut, out of the name, which is the
 * title, its action's ("Theme"), the key drawn as a hint;
 * words are in it, whole: the title alone when it says them as shown, else the caption, ", ", the title ("12 picked,
 * Pick"). A title that holds its caption reads best; the prefix is for one that does not.
 */
export function captionName(title: string, caption: string | undefined): CaptionName {
  if (!caption) return { name: title, keys: undefined };
  const keys = keyShortcutOf(caption);
  if (keys) return { name: title, keys };
  if (title.toLocaleLowerCase().includes(caption.toLocaleLowerCase())) return { name: title, keys: undefined };
  return { name: `${caption}, ${title}`, keys: undefined };
}
