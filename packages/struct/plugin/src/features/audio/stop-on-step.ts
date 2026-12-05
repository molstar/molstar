/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `audio.behavior.stop-on-step` (plugin › Behaviors › Default behaviors; off): a step shown (the `snapshot` occurrence,
// `applied`) runs `audio.stop` while audio plays or loads. Off by default: a narration may span steps.

import type { BehaviorParams, StructBehavior } from '../../behaviors/types.js';

declare module '../../behaviors/types.js' {
  interface StructBehaviorTable {
    /** Off: a step shown stops the audio playing. */
    'audio.behavior.stop-on-step': Record<never, never>;
  }
}

export const StopOnStep: StructBehavior<BehaviorParams<'audio.behavior.stop-on-step'>> = {
  id: 'audio.behavior.stop-on-step',
  label: 'Stop audio on a step',
  description: 'Stop the audio playing when another step of the story is shown',
  params: {},
  enabled: false,
  triggers: [{ event: 'snapshot' }],
  explain: () => [{ trigger: 'snapshot', label: 'Stop audio when a step is shown' }],
  register(ctx) {
    ctx.event('snapshot', (e) => {
      const state = ctx.models.audio.state.value;
      if (e.kind === 'applied' && (state === 'playing' || state === 'loading')) void ctx.run('audio.stop', {});
    });
    return { update: () => {}, unregister: () => {} };
  },
};
