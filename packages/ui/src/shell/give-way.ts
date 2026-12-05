/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { listen, type ReadonlyState } from '@molstar/core/reactive';
import { allGroups, setGroupState, type ShellLayout, type ViewRef } from './layout.js';
import { viewIdOf } from './shell-types.js';

/** How many views a group remembers having shown. */
const History = 8;

/**
 * A conditional view gives way (shell §2, Conditional views): when the active view of a group is absent (its `visible`
 * flag false), the group shows the view it showed before that is still there, else its first. A folded group stays
 * folded; a group whose every view is absent is left as it is. The history is per group and for the session. Follows
 * the layout and `absent` until the returned function is called.
 */
export function giveWay(
  layout: ReadonlyState<ShellLayout>,
  absent: ReadonlyState<ReadonlySet<string>>,
  setLayout: (l: ShellLayout) => void,
): () => void {
  const shown = new Map<string, ViewRef[]>();
  const run = () => {
    const l = layout.value;
    const gone = absent.value;
    const here = (l: ShellLayout, ref: ViewRef) => !gone.has(viewIdOf(ref)) && !l.hidden.includes(ref);
    let next = l;
    for (const g of allGroups(l)) {
      const was = shown.get(g.id) ?? [];
      if (g.active !== undefined && was[was.length - 1] !== g.active) {
        was.push(g.active);
        shown.set(g.id, was.length > History ? was.slice(-History) : was);
      }
      if (g.active === undefined || here(l, g.active)) continue;
      const history = shown.get(g.id) ?? [];
      let to: ViewRef | undefined;
      for (let i = history.length - 1; i >= 0 && to === undefined; i--) {
        if (history[i] !== g.active && g.views.includes(history[i]) && here(l, history[i])) to = history[i];
      }
      to ??= g.views.find((v) => here(l, v));
      if (to !== undefined) next = setGroupState(next, g.id, to, g.fold);
    }
    if (next !== l) setLayout(next);
  };
  run(); // the layout it starts with is what the first group showed
  const stops = [listen(layout, run), listen(absent, run)];
  return () => {
    for (const stop of stops) stop();
  };
}
