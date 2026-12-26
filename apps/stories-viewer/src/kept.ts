/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a reader set, kept in the browser under the page's own keys (never a viewer's); a storage that refuses keeps
// nothing, and nothing throws.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { TextSize } from '@molstar/mvs-stories/view';
import { type ThemeName, type ThemeStorage, themeStore } from '@molstar/ui/styles/theme';

/** The page's inline script reads this key before the first paint (`index.html`; `_test/start.test.ts` runs it). */
export const ThemeKey = 'stories-viewer/theme';
export const TextKey = 'stories-viewer/text';

export interface ReaderSettings {
  readonly theme: ReadonlyState<ThemeName>;
  readonly text: ReadonlyState<TextSize>;
  setTheme(theme: ThemeName): void;
  setText(size: TextSize): void;
}

const isTextSize = (v: unknown): v is TextSize => v === 'small' || v === 'medium' || v === 'large';

function pageStorage(): ThemeStorage | undefined {
  try {
    return globalThis.localStorage;
  } catch {
    return undefined;
  }
}

/**
 * The reader's settings: `theme` what the address asks for, for this visit; `keep` off (a story in somebody's page):
 * nothing read, nothing kept.
 */
export function readerSettings(
  options: { readonly theme?: ThemeName; readonly keep?: boolean; readonly storage?: ThemeStorage } = {},
): ReaderSettings {
  const storage = options.keep === false ? undefined : (options.storage ?? pageStorage());
  const themes = storage && themeStore(ThemeKey, storage);
  const theme = new State<ThemeName>(options.theme ?? themes?.read() ?? 'auto');
  let size: unknown;
  try {
    size = storage?.getItem(TextKey);
  } catch {
    // (refused)
  }
  const text = new State<TextSize>(isTextSize(size) ? size : 'medium');
  return {
    theme: theme.asReadonly,
    text: text.asReadonly,
    setTheme(t) {
      theme.set(t);
      themes?.write(t);
    },
    setText(s) {
      text.set(s);
      try {
        storage?.setItem(TextKey, s);
      } catch {
        // (refused: it lasts the visit)
      }
    },
  };
}
