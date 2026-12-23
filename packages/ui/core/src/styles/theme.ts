/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';

// The themes (styles §1): their names, which are dark, the one an element shows, and a person's choice kept in the
// browser. An app says only where a choice is kept and which theme shows without one.

/** The attribute that sets a theme on an element and what is in it. */
export const ThemeAttribute = 'data-msui-theme';

/** The themes of the foundations; `auto` is the system's light or dark. */
export type ThemeName = 'auto' | 'light' | 'dark' | 'blue' | 'contrast';

/** Every theme, in the order a menu lists them. */
export const ThemeNames: readonly ThemeName[] = ['auto', 'light', 'dark', 'blue', 'contrast'];

/** The themes' names as a person reads them. */
export const ThemeLabels: Readonly<Record<ThemeName, string>> = {
  auto: 'Auto (system)',
  light: 'Light',
  dark: 'Dark',
  blue: 'Blue',
  contrast: 'High contrast',
};

export const isThemeName = (v: unknown): v is ThemeName =>
  typeof v === 'string' && (ThemeNames as readonly string[]).includes(v);

/** The theme after `theme` in the list, around its end. */
export function nextTheme(theme: ThemeName): ThemeName {
  return ThemeNames[(ThemeNames.indexOf(theme) + 1) % ThemeNames.length];
}

/** Whether the system is set to dark (`prefers-color-scheme`); false where nothing says. */
export function systemDark(view: Window | null | undefined = globalThis.window): boolean {
  return typeof view?.matchMedia === 'function' && !!view.matchMedia('(prefers-color-scheme: dark)')?.matches;
}

/** Whether a theme is light or dark: `blue` and `contrast` are dark, `auto` is the system's, a name of no theme light. */
export function themeKind(theme: string | null | undefined, dark: boolean = systemDark()): 'light' | 'dark' {
  if (theme === 'auto') return dark ? 'dark' : 'light';
  return theme === 'dark' || theme === 'blue' || theme === 'contrast' ? 'dark' : 'light';
}

/** The parent of an element, out of a shadow root to its host. */
export function outward(el: Element): Element | undefined {
  return el.parentElement ?? (el.getRootNode() as Partial<ShadowRoot>).host ?? undefined;
}

/** The nearest element with a theme set, `el` itself included, out through the shadow roots it is in. */
export function themedElement(el: Element): Element | undefined {
  for (let at: Element | undefined = el; at; at = (at.getRootNode() as Partial<ShadowRoot>).host) {
    const themed = at.closest(`[${ThemeAttribute}]`);
    if (themed) return themed;
  }
  return undefined;
}

/** The theme set around an element (its nearest, else the page's); `light` where none is. */
export function themeOf(el: Element): string {
  const page = el.ownerDocument?.documentElement;
  return themedElement(el)?.getAttribute(ThemeAttribute) || page?.getAttribute(ThemeAttribute) || 'light';
}

/**
 * Whether an element shows light or dark: by its color scheme as the CSS computes it (so by what is drawn, whatever set
 * it), where the CSS says one; else by the name of the theme around it (a page without the UI's styles).
 */
export function themeKindOf(el: Element): 'light' | 'dark' {
  const view = el.ownerDocument.defaultView;
  const scheme = (view?.getComputedStyle(el).colorScheme ?? '').split(/\s+/);
  const light = scheme.includes('light');
  const dark = scheme.includes('dark');
  if (light && dark) return systemDark(view) ? 'dark' : 'light';
  if (light || dark) return dark ? 'dark' : 'light';
  return themeKind(themeOf(el), systemDark(view));
}

/** What keeping a theme needs of `localStorage`. */
export type ThemeStorage = Pick<Storage, 'getItem' | 'setItem' | 'removeItem'>;

/** A person's theme, kept under a key of the app's. Nothing here throws: a storage that refuses keeps nothing. */
export interface ThemeStore {
  readonly key: string;
  /** The theme kept; none where nothing is, or what is there is no theme. */
  read(): ThemeName | undefined;
  /** Keeps it; false when the storage refused (the theme then lasts the visit). */
  write(theme: ThemeName): boolean;
  /** Forgets it; false when the storage refused. */
  forget(): boolean;
  /** Keeps each theme `picked` holds from now (none writes nothing: a theme forgotten stays so); returns what stops it. */
  follow(picked: ReadonlyState<ThemeName | undefined>): () => void;
}

/** The page's `localStorage`, or none (absent, or its access throws: a blocked or private browser). */
function pageStorage(): ThemeStorage | undefined {
  try {
    return typeof localStorage === 'undefined' ? undefined : localStorage;
  } catch {
    return undefined;
  }
}

/** Where the app `key` names keeps the person's theme: `storage`, by default the page's `localStorage`. */
export function themeStore(key: string, storage: ThemeStorage | undefined = pageStorage()): ThemeStore {
  const change = (fn: (s: ThemeStorage) => void): boolean => {
    try {
      if (!storage) return false;
      fn(storage);
      return true;
    } catch {
      return false;
    }
  };
  const store: ThemeStore = {
    key,
    read() {
      try {
        const v = storage?.getItem(key);
        return isThemeName(v) ? v : undefined;
      } catch {
        return undefined;
      }
    },
    write: (theme) => change((s) => s.setItem(key, theme)),
    forget: () => change((s) => s.removeItem(key)),
    follow(picked) {
      const sub = picked.subscribe((t) => void (t && store.write(t)));
      return () => sub.unsubscribe();
    },
  };
  return store;
}
