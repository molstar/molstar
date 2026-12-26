/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin, StructResult } from '@molstar/struct-plugin';

/** How a view's edit runs its command: its gesture (one step), and its signal (pressed again, cancelled, undone). */
export interface EditRunOptions {
  readonly gesture?: string;
  readonly signal?: AbortSignal;
}

/** A run of the person's, by an id held as text (viewer › Hosts › One host): what a host's `run` is, and a model's own. */
export const asPerson =
  (plugin: Pick<StructPlugin, 'commands'>) =>
  (id: string, args: object = {}, options?: EditRunOptions): Promise<StructResult> =>
    (plugin.commands as unknown as { run(id: string, args: object, o: object): Promise<StructResult> }).run(id, args, {
      origin: 'person',
      ...options,
    });
