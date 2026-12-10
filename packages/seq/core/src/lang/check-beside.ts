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
const layoutOf = (s: Node, view: Node | undefined) => s.params?.layout ?? view?.params?.layout ?? 'tracks';

export function checkBeside(at: Placed, report: Report): void {
  const n = at.node;
  const view = at.parent;
  const p = n.params;
  if (n.kind !== 'section' || !at.address || (p?.beside === undefined && p?.height !== 'follower')) return;
  const followed =
    layoutOf(n, view) === 'rings' &&
    view?.children?.some(
      (c) =>
        c.kind === 'section' &&
        layoutOf(c, view) === 'tracks' &&
        exactAddress(refsAsText(c.params?.follow)) === at.address,
    );
  if (!followed || p?.beside === undefined)
    report(
      'seq.lang.section.beside',
      'Not a ring a tracks section follows: stacked',
      at,
      p?.beside === undefined ? 'height' : 'beside',
    );
}
