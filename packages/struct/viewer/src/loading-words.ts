/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { loadSubject, type StructPlugin } from '@molstar/struct-plugin';

/**
 * "Loading 1TQN…" while the first load is in flight, whoever ran it, for what says "Nothing loaded" otherwise (Home; the
 * canvas's name; Scene for a session, which has no row); none while none is.
 */
export function loadingWords(plugin: Pick<StructPlugin, 'commands' | 'models'>): ReadonlyState<string | undefined> {
  return derive([plugin.models.loads.state, plugin.commands.runs], (loads, runs) => {
    const load = loads.find((l) => l.state !== 'failed');
    if (load) return `Loading ${load.label}…`;
    const session = runs.find((r) => r.command.id === 'session.open');
    return session && `Loading ${loadSubject((session.args ?? {}) as object)}…`;
  });
}
