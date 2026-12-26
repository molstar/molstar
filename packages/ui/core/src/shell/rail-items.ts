/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { listen, type ReadonlyState, State } from '@molstar/core/reactive';
import { type ActionSource, isCommandAction, readAction } from '../components/action/action.js';
import { createRoot, onCleanup } from '../dom/index.js';
import type { RailItem } from './shell-model.js';

/**
 * The rail items that draw something, in the current scope: not one whose command nobody registered (action §2). It takes
 * no place in the rail, so a group of them draws no section and More holds none, the compact bar's too (shell §3.2, §3.7).
 */
export function drawnItems(
  items: ReadonlyState<readonly RailItem[]>,
  source: ActionSource | undefined,
): ReadonlyState<readonly RailItem[]> {
  const out = new State<readonly RailItem[]>([], (a, b) => a.length === b.length && a.every((x, i) => x === b[i]));
  let stop = () => {};
  const read = () => {
    stop();
    createRoot((dispose) => {
      stop = dispose;
      const list = items.value;
      const readers = list.map((i) => (isCommandAction(i) ? readAction(i, source) : undefined));
      const tell = () => out.set(list.filter((_, i) => !readers[i] || !!readers[i]!.now()));
      for (const r of readers) for (const s of r?.sources ?? []) onCleanup(listen(s, tell));
      tell();
    });
  };
  read();
  const off = listen(items, read);
  onCleanup(() => {
    off();
    stop();
  });
  return out.asReadonly;
}
