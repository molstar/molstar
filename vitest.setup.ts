/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, vi } from 'vitest';
import { flattenSheet } from './packages/ui/core/src/testing/flatten.js';

// The root scopes of the DOM runtime (`@molstar/ui/dom`) a file leaves are disposed when it
// ends, and the document emptied: the worker's next files share the document, and a view left listening on it wakes up
// on their events (it renders, attaches listeners, sets state). After the file, not each test: a file keeps views across
// its tests (a viewer made in `beforeAll`), and makes root scopes inside them. `MOLSTAR_REPORT_ROOTS=1` lists where the
// roots left were made.
const TestRootScopes = Symbol.for('molstar.test.rootScopes');
const rootScopes = new Map<{ dispose(): void }, string | undefined>();
const reportRoots = !!process.env.MOLSTAR_REPORT_ROOTS;
(globalThis as Record<symbol, unknown>)[TestRootScopes] = {
  add: (scope: { dispose(): void }) => rootScopes.set(scope, reportRoots ? new Error().stack : undefined),
  delete: (scope: { dispose(): void }) => rootScopes.delete(scope),
};

// The module state a file leaves that the libraries reset themselves (the announcer's unsaid words): a module adds its
// reset when it loads, once a worker (the set is kept on the global, as this module runs again for each file), and each
// runs when a file ends.
const TestResets = Symbol.for('molstar.test.resets');
const testResets = ((globalThis as Record<symbol, Set<() => void> | undefined>)[TestResets] ??= new Set<() => void>());

// jsdom has no popover API, and its own sheet hides a popover that is not open: nothing in one takes the focus. What a
// menu, a tip or a list floats in is one (`@molstar/ui`'s `float`), so showing and hiding one is stood in for: an
// attribute and a rule that shows it, there before the document's baseline is read.
if (typeof HTMLElement !== 'undefined' && !HTMLElement.prototype.showPopover) {
  const Open = 'data-test-popover-open';
  Object.assign(HTMLElement.prototype, {
    showPopover(this: HTMLElement) {
      this.setAttribute(Open, '');
    },
    hidePopover(this: HTMLElement) {
      this.removeAttribute(Open);
    },
  });
  const style = document.createElement('style');
  style.textContent = `[popover][${Open}]:not([hidden]) { display: block !important; }`;
  document.head.append(style);
}

// Every icon by its name at once, as an app that imports the set has them: else it loads when a name first needs it, and
// the files of a worker, which share it, would find icons drawn or not by the order they run in.
if (typeof document !== 'undefined') await import('./packages/ui/core/src/components/icon/set.js');

// The document a worker's DOM files share (vitest.config.ts: one project of DOM files, a worker kept across them), as
// the first file found it: what a file leaves on it is put back when the file ends (below). Kept on the global, as the
// worker's files share it and this module runs again for each.
type DomBaseline = {
  root: Map<string, string>;
  body: Map<string, string>;
  head: Set<Node>;
  own: Set<PropertyKey>;
  matchMedia: PropertyDescriptor | undefined;
};
const DomBaselineKey = Symbol.for('molstar.test.domBaseline');
const attributes = (el: Element) => new Map([...el.attributes].map((a) => [a.name, a.value]));
const domBaseline = (): DomBaseline | undefined => {
  if (typeof document === 'undefined' || !document.body) return undefined;
  const g = globalThis as Record<symbol, DomBaseline | undefined>;
  g[DomBaselineKey] ??= {
    root: attributes(document.documentElement),
    body: attributes(document.body),
    head: new Set(document.head.childNodes),
    own: new Set(Reflect.ownKeys(document)),
    matchMedia: Object.getOwnPropertyDescriptor(window, 'matchMedia'),
  };
  return g[DomBaselineKey];
};
domBaseline();

// jsdom's parser refuses the nested rules of `@molstar/ui`'s stylesheets whose selector does not begin with `&`
// (`[data-x] > &`, `.a:hover &`: valid CSS nesting, read by every browser) and applies no rule inside a layer. The
// registry's sheet (it starts with its layer order) is written flat for jsdom where a `<style>` takes it, so the
// computed styles hold every rule and the parser has nothing to refuse; the shipped CSS is unchanged. Only the
// `textContent` setter is wrapped (what the registry writes): `innerHTML`, an appended text node and `replaceSync` of a
// constructed sheet bypass it. Once per environment: the prototype is the worker's, kept across files.
const UiSheetsFlattened = Symbol.for('molstar.test.uiSheetsFlattened');
if (typeof HTMLStyleElement !== 'undefined') {
  const proto = HTMLStyleElement.prototype as unknown as Record<symbol, boolean>;
  const own = Object.getOwnPropertyDescriptor(Node.prototype, 'textContent');
  if (!proto[UiSheetsFlattened] && own?.set) {
    proto[UiSheetsFlattened] = true;
    Object.defineProperty(HTMLStyleElement.prototype, 'textContent', {
      configurable: true,
      enumerable: own.enumerable,
      get: own.get,
      set(this: HTMLStyleElement, value: string | null) {
        own.set!.call(
          this,
          typeof value === 'string' && value.startsWith('@layer msui.reset') ? flattenSheet(value) : value,
        );
      },
    });
  }
}

function restoreAttributes(el: Element, base: Map<string, string>) {
  for (const a of [...el.attributes]) if (!base.has(a.name)) el.removeAttribute(a.name);
  for (const [name, value] of base) if (el.getAttribute(name) !== value) el.setAttribute(name, value);
}

/**
 * The shared document as the worker's first file found it: the root's and the body's attributes (a theme, a class, an
 * inline style and its custom properties, color-scheme), the body emptied, the head's nodes a file added (a `<style>`,
 * a `<link>`) taken out and those it took out put back (the rule that shows a popover: without it no menu takes the
 * focus), what it defined on the document itself (`hidden`), the focus, a `matchMedia` set by hand. Not the UI's
 * styles: `@molstar/ui`'s registry counts who adopted them (`adoptStyles`, `releaseStyles`; its
 * `<style data-msui-styles>` and its adopted sheet), and a view disposed above releases its own; taken away here, the
 * registry would think them still there.
 */
function resetDocument() {
  const base = domBaseline();
  if (!base) return;
  document.body.replaceChildren();
  restoreAttributes(document.documentElement, base.root);
  restoreAttributes(document.body, base.body);
  for (const node of [...document.head.childNodes])
    if (!base.head.has(node) && !(node instanceof Element && node.hasAttribute('data-msui-styles'))) node.remove();
  for (const node of base.head) if (node.parentNode !== document.head) document.head.append(node);
  for (const name of Reflect.ownKeys(document)) if (!base.own.has(name)) Reflect.deleteProperty(document, name);
  (document.activeElement as HTMLElement | null)?.blur?.();
  if (base.matchMedia) Object.defineProperty(window, 'matchMedia', base.matchMedia);
  else delete (window as { matchMedia?: unknown }).matchMedia;
}

// Files share their worker's module registry (vitest.config.ts): what a file changed of it is put back when the file
// ends, so the next file in the worker starts as it would alone. Mocked modules are not undone here: a file that mocks
// or resets modules runs in a registry of its own.
afterAll(async () => {
  // A lazy chunk a file started loading (a view's, Seq*'s bridge chunk) lands before the file ends: a module fetch
  // still pending then is refused (EnvironmentTeardownError) and the module stays failed in the worker's registry, so
  // a later file there that needs it fails
  await vi.dynamicImportSettled();
  if (rootScopes.size) {
    if (reportRoots) {
      const sites = [...rootScopes.values()].map((s) =>
        s
          ?.split('\n')
          .find((l) => l.includes('.test.'))
          ?.trim(),
      );
      // to stderr: the console of a passing file is not shown
      process.stderr.write(`${rootScopes.size} root scopes left, disposed:\n${sites.join('\n')}\n`);
    }
    // newest first, each on its own: a failing cleanup does not keep the others from running
    for (const scope of [...rootScopes.keys()].reverse()) {
      try {
        scope.dispose();
      } catch (e) {
        console.error(e);
      }
    }
    rootScopes.clear();
  }
  vi.restoreAllMocks();
  vi.unstubAllGlobals();
  resetDocument();
  for (const reset of testResets) reset();
  vi.unstubAllEnvs();
  vi.useRealTimers();
});
