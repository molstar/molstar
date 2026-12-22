/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { DomHost } from '../dom/host.js';
import { requireScope } from '../dom/scope.js';
import { readAllTokenValues, type TokenValues } from './drawing.js';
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

/** One caller's watch: its element, what it follows in a `style`, what it is told by. */
interface Watch {
  readonly el: Element;
  readonly names: ReadonlySet<string>;
  /** The tokens read for it, with every other watch told at once; none: it reads its own. */
  readonly read?: readonly string[];
  readonly fn: (values: TokenValues) => void;
  /** The element's computed color scheme when it was last told. */
  scheme: string;
}

const NoValues: TokenValues = { text: {}, colors: {} };
const schemeOf = (el: Element) => el.ownerDocument.defaultView?.getComputedStyle(el).colorScheme ?? '';

/**
 * The one watcher of a document, shared by every watch in it and gone with the last: a page of many canvases observes
 * once, and a switch reads the colors of all of them in the style passes of one.
 */
class DocumentWatcher {
  readonly watches = new Set<Watch>();
  /** What is observed: added to as elements join, never taken from (an element left behind tells nobody). */
  private readonly observed = new WeakSet<Node>();
  private readonly observer: MutationObserver | undefined;
  private readonly queries: MediaQueryList[] = [];
  /** Where watches begun out of the page wait for their first box in it. */
  private placing: ResizeObserver | undefined;
  private readonly waiting = new Set<Watch>();
  private readonly all = () => this.tell([...this.watches]);

  constructor(private readonly doc: Document) {
    if (typeof MutationObserver !== 'undefined') this.observer = new MutationObserver((r) => this.changed(r));
    const view = doc.defaultView;
    if (typeof view?.matchMedia !== 'function') return;
    for (const m of Media) {
      const q = view.matchMedia(m);
      if (typeof q?.addEventListener !== 'function') continue;
      q.addEventListener('change', this.all);
      this.queries.push(q);
    }
  }

  add(w: Watch): void {
    this.watches.add(w);
    this.look(w.el);
    if (w.el.isConnected || typeof ResizeObserver === 'undefined') return;
    // a view is often mounted into an element its host adds after: told by its first box, before it is painted
    this.placing ??= new ResizeObserver(() => {
      const placed = [...this.watches].filter((x) => this.waiting.has(x) && x.el.isConnected);
      for (const x of placed) this.placed(x);
      if (placed.length > 0) this.tell(placed);
    });
    this.waiting.add(w);
    this.placing.observe(w.el);
  }
  private placed(w: Watch): void {
    // one placed before the others stays observed until they are: its sizes tell nobody
    if (!this.waiting.delete(w) || this.waiting.size > 0) return;
    this.placing?.disconnect();
    this.placing = undefined;
  }

  remove(w: Watch): void {
    if (!this.watches.delete(w)) return;
    this.placed(w);
    if (this.watches.size > 0) return;
    this.observer?.disconnect();
    for (const q of this.queries) q.removeEventListener('change', this.all);
    if (watchers.get(this.doc) === this) watchers.delete(this.doc);
  }

  /** Calls each of `due`, its tokens read: every one's before the first is called, so a call's writes force no pass. */
  tell(due: readonly Watch[]): void {
    const live = due.filter((w) => this.watches.has(w) && (w.read === undefined || w.el.isConnected));
    if (live.length === 0) return;
    for (const w of live) {
      this.look(w.el);
      w.scheme = schemeOf(w.el);
    }
    const reading = live.filter((w) => w.read !== undefined);
    const values = new Map<Watch, TokenValues>();
    readAllTokenValues(reading.map((w) => ({ el: w.el, names: w.read! }))).forEach((v, i) => values.set(reading[i], v));
    for (const w of live) {
      // one told before may have ended it
      if (!this.watches.has(w)) continue;
      try {
        w.fn(values.get(w) ?? NoValues);
      } catch (e) {
        // as an event's listener's: reported, and the others are told
        if (typeof reportError === 'function') reportError(e);
        else
          queueMicrotask(() => {
            throw e;
          });
      }
    }
  }

  /** Observes the elements around `el` and the trees they are in, those not yet. */
  private look(el: Element): void {
    if (!this.observer) return;
    const line = lineOf(el);
    // a theme anywhere in each tree: an element moved is under other ones, unseen
    for (const tree of [this.doc, ...line.map((e) => e.getRootNode())]) {
      if (this.observed.has(tree) || line.includes(tree as Element)) continue;
      this.observed.add(tree);
      this.observer.observe(tree, { attributes: true, attributeFilter: [ThemeAttribute], subtree: true });
    }
    for (const e of line) {
      if (this.observed.has(e)) continue;
      this.observed.add(e);
      this.observer.observe(e, { attributes: true, attributeOldValue: true });
    }
  }

  private changed(records: readonly MutationRecord[]): void {
    // by element: what a `style` changed, or that any color may have (a theme, a class), or its own attribute changed
    const styles = new Map<Node, Set<string>>();
    const sure = new Set<Node>();
    const maybe = new Set<Node>();
    for (const r of records) {
      const target = r.target as Element;
      const name = r.attributeName!;
      if (name === ThemeAttribute || name === 'class') sure.add(target);
      else if (name === 'style') {
        const names = changedNames(r.oldValue, target.getAttribute('style'));
        if (names.size > 0) styles.set(target, new Set([...(styles.get(target) ?? []), ...names]));
      } else if (!name.startsWith('aria-')) maybe.add(target);
    }
    if (sure.size + styles.size + maybe.size === 0) return;
    const due: Watch[] = [];
    const ask: Watch[] = [];
    for (const w of this.watches) {
      // its own descendants' themes (a stage's ink) are not its theme
      const line = lineOf(w.el);
      if (
        line.some((e) => {
          const names = styles.get(e);
          return sure.has(e) || (names && [...names].some((n) => w.names.has(n)));
        })
      )
        due.push(w);
      else if (line.some((e) => maybe.has(e))) ask.push(w);
    }
    // an attribute of the host's own: only its computed scheme says whether it was a theme's
    for (const w of ask) if (schemeOf(w.el) !== w.scheme) due.push(w);
    this.tell(due);
  }
}

const watchers = new Map<Document, DocumentWatcher>();
let told: Set<Document> | undefined;

/** The names of the custom properties, and `color-scheme`, that two `style` texts do not say alike. */
function changedNames(before: string | null, after: string | null): Set<string> {
  const [a, b] = [declared(before), declared(after)];
  const out = new Set<string>();
  for (const [n, v] of a) if (b.get(n) !== v) out.add(n);
  for (const n of b.keys()) if (!a.has(n)) out.add(n);
  return out;
}
const Declared = /(?:^|[;\s])(--[\w-]+|color-scheme)\s*:\s*([^;]*)/g;
function declared(style: string | null): Map<string, string> {
  const out = new Map<string, string>();
  if (style && (style.includes('--') || style.includes('color-scheme')))
    for (const m of style.matchAll(Declared)) out.set(m[1], m[2]);
  return out;
}

/**
 * Says that the colors of a page may have changed, where nothing `watchTheme` follows shows it: a host's style sheet
 * added, edited or swapped, or an attribute of its own that sets colors and no color scheme. Each watch in the document
 * reads again, once, however many calls came before. The UI's own styles say it as they are adopted.
 */
export function themeChanged(doc: Document = document): void {
  if (watchers.size === 0) return;
  if (told) {
    told.add(doc);
    return;
  }
  told = new Set([doc]);
  DomHost.queueMicrotask(() => {
    const docs = told!;
    told = undefined;
    for (const d of docs) {
      const w = watchers.get(d);
      if (w) w.tell([...w.watches]);
    }
  });
}

function start(el: Element, names: readonly string[], read: readonly string[] | undefined, fn: Watch['fn']) {
  const doc = el.ownerDocument;
  let watcher = watchers.get(doc);
  if (!watcher) watchers.set(doc, (watcher = new DocumentWatcher(doc)));
  const of = watcher;
  const watch: Watch = {
    el,
    names: new Set(['color-scheme', ...ThemeColors, ...names]),
    read,
    fn,
    scheme: schemeOf(el),
  };
  of.add(watch);
  return () => of.remove(watch);
}

/**
 * Calls `fn` when the theme `el` shows may have changed, until the returned function stops it:
 * - a `data-msui-theme` set on it or around it, out through the shadow roots it is in;
 * - a host's own change on it or around it: a class; a color of the theme's (or one of `tokens`) or `color-scheme` in a
 *   `style`; any other attribute that changes the computed `color-scheme`. Every other property written in a `style` is
 *   told apart by its name, so a layout written each frame tells nothing;
 * - the system's light or dark, contrast or forced colors;
 * - the UI's styles adopted after it, or `themeChanged`;
 * - `el` put in the page, where it was out of it as the watch started (it has a box then): out of it no color computes.
 *
 * What is around it is found as the watch starts and again at each change: an element moved elsewhere follows its new
 * place's themes at once, its new parents' classes and styles from the next change.
 *
 * What draws with tokens takes `watchTokens`: a page of many drawings reads them together.
 */
export function watchTheme(el: Element, fn: () => void, options: WatchThemeOptions = {}): () => void {
  return start(el, options.tokens ?? [], undefined, () => fn());
}

/**
 * `watchTheme` with what a drawing reads: `fn` is called with the tokens `names` as `el` has them then, never while it is
 * out of the page. Those of every element told of the same change are read together, before the first `fn` is called.
 */
export function watchTokens<N extends string>(
  el: Element,
  names: readonly N[],
  fn: (values: TokenValues<N>) => void,
): () => void {
  return start(el, names, names, fn as (values: TokenValues) => void);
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
