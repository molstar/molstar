/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A ring beside the linear section it leads (_spec/README.md "Render", Section layouts, Beside): `beside` stands on a
// rings section that a tracks section follows, `height: follower` on such a section only; otherwise the section is
// stacked and the height read as absent (`seq.lang.section.beside`, a warning: the view still draws).

import { exactAddress, type Node } from '@molstar/core/repr/tree';
import type { Placed, Report } from './check.js';
import { refsAsText } from './refs.js';

/** A section's layout as the view resolves it: its own, else its view's, else tracks. */
function layoutOf(section: Node, view: Node | undefined): unknown {
  return section.params?.layout ?? view?.params?.layout ?? 'tracks';
}

/** The tracks section of `view` that follows the section at `address` (its first in the view), if any. */
export function besideFollower(view: Node | undefined, address: string): Node | undefined {
  for (const c of view?.children ?? []) {
    if (c.kind !== 'section' || layoutOf(c, view) !== 'tracks') continue;
    if (exactAddress(refsAsText(c.params?.follow)) === address) return c;
  }
  return undefined;
}

export function checkBeside(at: Placed, report: Report): void {
  const n = at.node;
  if (n.kind !== 'section' || !at.address) return;
  const beside = n.params?.beside !== undefined;
  const follower = n.params?.height === 'follower';
  if (!beside && !follower) return;
  const key = beside ? 'beside' : 'height';
  if (layoutOf(n, at.parent) !== 'rings')
    report('seq.lang.section.beside', 'Only a rings section lies beside its follower: it is stacked', at, key);
  else if (!besideFollower(at.parent, at.address))
    report('seq.lang.section.beside', 'No tracks section follows the ring: it is stacked', at, key);
  else if (!beside)
    report('seq.lang.section.beside', '`height: follower` is a beside ring’s: read as absent', at, 'height');
}
