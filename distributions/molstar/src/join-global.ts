/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The global `molstar` of more than one script: 5.x's (`build/viewer/molstar.js`) and this one, in either order. What a
// script really has is there; a name it has not is a placeholder that says which file has it.

import { PanelsInModule } from './import-words.js';

/** Marks a placeholder, for the classic viewer's script too (`apps/viewer/src/former-global.ts`). */
const Placeholder = Symbol.for('molstar.placeholder');

type Names = Record<string, unknown>;

function placeholder(message: string, methods: readonly string[] = []): unknown {
  const say = () => {
    throw new Error(`[molstar] ${message}`);
  };
  // called, or made with `new`
  const it = Object.assign(
    function () {
      say();
    },
    Object.fromEntries(methods.map((m) => [m, say])),
  );
  return Object.defineProperty(it, Placeholder, { value: true });
}

/** One for an object: what is read of it says so (its symbols do not: a debugger's, a page's `if (molstar.lib)`). */
function objectPlaceholder(message: string): unknown {
  return new Proxy(placeholder(message) as () => void, {
    get(it, key) {
      if (typeof key === 'symbol') return Reflect.get(it, key);
      return it();
    },
  });
}

const Classic = "is the classic viewer's, another file: build/viewer/molstar.js of this package";

const placeholders = (): Names => ({
  ...Object.fromEntries(
    ['PluginExtensions', 'ExtensionMap', 'ViewerAutoPreset', 'lib'].map((n) => [
      n,
      objectPlaceholder(`${n} ${Classic}`),
    ]),
  ),

  Viewer: placeholder(
    "Viewer is the classic viewer's, another file: build/viewer/molstar.js and molstar.css of this package. Here: molstar.mount('app', molstar.structure('1cbs'))",
    ['create'],
  ),
  panels: placeholder(PanelsInModule),
  createView: placeholder("There is no createView: molstar.mount('app', molstar.structure('1cbs'))"),
  createViewer: placeholder("There is no createViewer: molstar.mount('app', molstar.structure('1cbs'))"),
});

const isMissing = (held: Names, name: string) =>
  !(name in held) || !!(held[name] as { [Placeholder]?: true } | undefined)?.[Placeholder];

/** `names` in the global, beside what another script put there. */
export function joinGlobal(names: Names, scope: { molstar?: Names } = globalThis as { molstar?: Names }): Names {
  // an element with the id `molstar` is `window.molstar` too, by the window's prototype: never written to
  if (!Object.hasOwn(scope, 'molstar') || !scope.molstar || (scope.molstar as { nodeType?: unknown }).nodeType)
    Object.defineProperty(scope, 'molstar', { value: {}, enumerable: true, configurable: true, writable: true });
  const held = scope.molstar!;
  for (const [from, isReal] of [
    [names, true],
    [placeholders(), false],
  ] as const)
    for (const name of Object.keys(from))
      if (isReal ? isMissing(held, name) : !(name in held))
        Object.defineProperty(held, name, { value: from[name], enumerable: true, configurable: true, writable: true });
  return held;
}
