/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */
import { type DependencyList, useEffect } from 'react';
import { runInScope, ViewScope } from '../dom/scope.js';

/**
 * `useEffect` for what the UI installs on an element of the page (react §4): `installTooltips`, `rootKeys`, `on`, which
 * belong to a scope. The effect runs in one of its own, disposed with it; what it returns runs then too.
 */
export function useScopeEffect(effect: () => void | (() => void), deps?: DependencyList): void {
  useEffect(() => {
    const scope = new ViewScope();
    try {
      const cleanup = runInScope(scope, effect);
      if (cleanup) scope.onCleanup(cleanup);
    } catch (e) {
      scope.dispose();
      throw e;
    }
    return () => scope.dispose();
  }, deps);
}
