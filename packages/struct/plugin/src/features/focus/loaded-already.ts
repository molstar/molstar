/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `focus.behavior.loaded-already` (plugin › Loading, Loaded already): a load a person made that found it all there
// focuses its structures.

import type { BehaviorParams, StructBehavior } from '../../behaviors/types.js';
import type { LoadResult } from '../../load/types.js';

declare module '../../behaviors/types.js' {
  interface StructBehaviorTable {
    /** On: a person's load of what is loaded already and shown runs `focus.set` on its structures. */
    'focus.behavior.loaded-already': Record<never, never>;
  }
}

export const FocusLoadedAlready: StructBehavior<BehaviorParams<'focus.behavior.loaded-already'>> = {
  id: 'focus.behavior.loaded-already',
  label: 'Focus what is loaded already',
  description: 'When you load a structure that is loaded already, bring it into view',
  params: {},
  triggers: [{ event: 'command' }],
  register(ctx) {
    ctx.event('command', (e) => {
      // a script's or a page's call only gets the answer; one that showed or loaded something changed the scene
      if (e.by !== 'press' || !e.result.ok || e.result.result.changed !== false) return;
      const skipped = (e.result.value as Partial<LoadResult> | undefined)?.skipped;
      const { scene } = ctx.models;
      const structures = [...new Set(skipped?.flatMap((s) => s.refs ?? []))].filter((ref) => {
        const n = scene.get(ref);
        return n?.kind === 'structure' && n.visible;
      });
      if (structures.length) void ctx.run('focus.set', { target: { structures, select: { all: true } } });
    });
    return { update: () => {}, unregister: () => {} };
  },
};
