/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The classic viewer's script beside `molstar`'s own (`build/view/molstar-view.global.js`), loaded before it: this one
// makes a new global `molstar`, so what was there is put into it.

const Placeholder = Symbol.for('molstar.placeholder');

export function keepFormerGlobal() {
  const scope = globalThis as { molstar?: Record<string, any> };
  const former = scope.molstar;
  // (an element with the id `molstar` is no global of ours)
  if (!former || typeof former !== 'object' || 'nodeType' in former) return;
  // the script assigns its global once it has run: after it, and before the page's next script
  queueMicrotask(() => {
    const own = scope.molstar;
    if (!own || own === former) return;
    for (const name of Object.keys(former))
      if (!(name in own) && !former[name]?.[Placeholder])
        Object.defineProperty(own, name, { value: former[name], enumerable: true, configurable: true, writable: true });
  });
}

keepFormerGlobal();
