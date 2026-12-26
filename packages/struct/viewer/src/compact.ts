/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { ShellModel } from '@molstar/ui/shell/shell-model';

/** Whether the shell is in its narrow layout (`StructViewContext.compact`): one state a shell. */
const compactOf = new WeakMap<ShellModel, ReadonlyState<boolean>>();
export function isCompact(shell: ShellModel): ReadonlyState<boolean> {
  let s = compactOf.get(shell);
  if (!s) compactOf.set(shell, (s = derive(shell.mode, (m) => m === 'compact')));
  return s;
}
