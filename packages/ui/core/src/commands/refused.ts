/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { OpenResult } from './manager.js';

/** Tells `fn` why an open was refused, now or once its part loaded (commands §4.2.1); one left meanwhile has nothing to say. Apart: a button takes no manager. */
export function onRefused(r: OpenResult<any>, fn: (reason: string) => void): void {
  if (r.kind === 'blocked') fn(r.reason);
  else if (r.kind === 'loading') void r.result.then((then) => then.kind === 'blocked' && fn(then.reason));
}
