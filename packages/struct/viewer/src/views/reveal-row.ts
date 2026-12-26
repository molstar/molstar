/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { State } from '@molstar/core/reactive';
import type { VirtualListHandle } from '@molstar/ui/components/virtual-list/virtual-list';
import { frames, watch } from '@molstar/ui/dom';

/** The row to bring into view, until it is (`revealRow` takes it away). */
export type Reveal = State<{ readonly key: string } | undefined>;

/**
 * A tree's row picked from elsewhere, brought into view (viewer › Scene › Between the two trees): the `ref` of a `Tree`
 * whose rows scroll to the key `reveal` names, a frame later (the rows laid out: a tree just shown has no height yet).
 * Once: a tree shown again later keeps its scroll. Never on a press, which keeps the scroll (ui tree §1).
 */
export function revealRow(reveal: Reveal, keys: () => readonly string[]): (tree: VirtualListHandle) => void {
  let handle: VirtualListHandle | undefined;
  const frame = frames(() => {
    const key = reveal.value?.key;
    if (key === undefined) return;
    reveal.set(undefined);
    const at = keys().indexOf(key);
    if (at >= 0) handle?.scrollToIndex(at);
  });
  watch([reveal], () => {
    if (reveal.value) frame.request();
  });
  return (tree) => {
    handle = tree;
  };
}
