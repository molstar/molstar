/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { DomHost } from '../dom/host.js';
import { requireScope } from '../dom/scope.js';
import { outward, ThemeAttribute } from './theme.js';

// A theme switch around an element, for what reads computed colors once and draws with them (a canvas, a stage's ink):
// told when they may differ, so nothing is read between switches (styles §1.1).

/** The colors a theme sets (styles §1): every other color of the UI derives from them. */
export const ThemeColors: readonly string[] = [
  '--msui-bg',
  '--msui-fg',
  '--msui-accent',
  '--msui-danger',
  '--msui-success',
  '--msui-warning',
  '--msui-info',
  '--msui-on-accent',
  '--msui-shade',
];

/** What the system sets that changes a theme's colors: light or dark, more contrast, its own colors. */
const Media = ['(prefers-color-scheme: dark)', '(prefers-contrast: more)', '(forced-colors: active)'];

export interface WatchThemeOptions {
  /** Custom properties read besides the theme's own colors: a host that sets one in a `style` is followed. */
  readonly tokens?: readonly string[];
}

const watches = new Set<{ readonly doc: Document; tell(): void }>();
let told: Set<Document> | undefined;

/**
 * Says that the colors of a page may have changed, where no attribute shows it (a host's style sheet added or edited):
 * each watch in the document reads again, once, however many calls came before. The UI's own styles say it as they are
 * adopted.
 */
export function themeChanged(doc: Document = document): void {
  if (watches.size === 0) return;
  if (told) {
    told.add(doc);
    return;
  }
  told = new Set([doc]);
  DomHost.queueMicrotask(() => {
    const docs = told!;
    told = undefined;
    for (const w of [...watches]) if (docs.has(w.doc)) w.tell();
  });
}

/**
 * Calls `fn` when the theme `el` shows may have changed, until the returned function stops it:
 * - a `data-msui-theme` set on it or around it, out through the shadow roots it is in;
 * - a host's own change on it or around it: a class, or a color of the theme's (or one of `tokens`) in a `style`. Every
 *   other property written there is told apart by its name, so a layout written each frame tells nothing;
 * - the system's light or dark, contrast or forced colors;
 * - the UI's styles adopted after it, or `themeChanged`;
 * - `el` put in the page, where it was out of it as the watch started (it has a box then): out of it no color computes.
 *
 * What is around it is found as the watch starts and again at each change: an element moved elsewhere follows its new
 * place's themes at once, its new parents' classes and styles from the next change.
 */
export function watchTheme(el: Element, fn: () => void, options: WatchThemeOptions = {}): () => void {
  const doc = el.ownerDocument;
  const view = doc.defaultView;
  const names = new Set([...ThemeColors, ...(options.tokens ?? [])]);

  /** The followed properties a `style` attribute declares. */
  const declared = (style: string | null): string => {
    if (!style?.includes('--')) return '';
    let out = '';
    for (const m of style.matchAll(/(--[\w-]+)\s*:\s*([^;]*)/g)) if (names.has(m[1])) out += `${m[1]}:${m[2]};`;
    return out;
  };

  let around: Element[] = [];
  const observer =
    typeof MutationObserver === 'undefined'
      ? undefined
      : new MutationObserver((records) => {
          let line: Set<Node> | undefined;
          for (const r of records) {
            const target = r.target as Element;
            if (r.attributeName === 'style' && declared(r.oldValue) === declared(target.getAttribute('style')))
              continue;
            // its own descendants' themes (a stage's ink) are not its theme
            line ??= new Set(lineOf(el));
            if (!line.has(target)) continue;
            tell();
            return;
          }
        });
  /** Observes the elements around `el` and the trees they are in, where they are now. */
  const look = () => {
    if (!observer) return;
    const line = lineOf(el);
    if (line.length === around.length && line.every((e, i) => e === around[i])) return;
    around = line;
    observer.disconnect();
    // a theme anywhere in each tree: an element moved is under other ones, unseen
    const trees = new Set<Node>([doc, ...line.map((e) => e.getRootNode())]);
    for (const tree of trees)
      observer.observe(tree, { attributes: true, attributeFilter: [ThemeAttribute], subtree: true });
    for (const e of line)
      observer.observe(e, {
        attributes: true,
        attributeFilter: [ThemeAttribute, 'class', 'style'],
        attributeOldValue: true,
      });
  };
  const tell = () => {
    look();
    fn();
  };
  look();

  const queries: MediaQueryList[] = [];
  if (typeof view?.matchMedia === 'function')
    for (const m of Media) {
      const q = view.matchMedia(m);
      if (typeof q?.addEventListener !== 'function') continue;
      q.addEventListener('change', tell);
      queries.push(q);
    }
  // a view is often mounted into an element its host adds after: its first box, told before it is painted
  let placed: ResizeObserver | undefined;
  if (!el.isConnected && typeof ResizeObserver !== 'undefined') {
    placed = new ResizeObserver(() => {
      if (!el.isConnected) return;
      placed?.disconnect();
      placed = undefined;
      tell();
    });
    placed.observe(el);
  }
  const watch = { doc, tell };
  watches.add(watch);

  return () => {
    watches.delete(watch);
    placed?.disconnect();
    observer?.disconnect();
    for (const q of queries.splice(0)) q.removeEventListener('change', tell);
  };
}

/** An element and those around it, out through the shadow roots it is in. */
function lineOf(el: Element): Element[] {
  const out: Element[] = [];
  for (let e: Element | undefined = el; e; e = outward(e)) out.push(e);
  return out;
}

/**
 * `watchTheme` in the current scope: while it is active (a switch while paused is told as it resumes), ended with it.
 */
export function onThemeChange(el: Element, fn: () => void, options?: WatchThemeOptions): void {
  const scope = requireScope('onThemeChange');
  let stop: (() => void) | undefined;
  let paused = false;
  scope.onActive((active) => {
    stop?.();
    stop = undefined;
    if (!active) {
      paused = true;
      return;
    }
    stop = watchTheme(el, fn, options);
    if (paused) {
      paused = false;
      fn();
    }
  });
  scope.onCleanup(() => {
    stop?.();
    stop = undefined;
  });
}
