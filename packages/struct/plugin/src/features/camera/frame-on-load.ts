/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `camera.behavior.frame-on-load` (plugin › Behaviors › Default behaviors): a load that made something and did not set
// the camera itself (a session, a MolViewSpec file that keeps its own) runs `camera.frame` on everything: the first
// load into an empty scene by default, every load when asked; and a person's load that is out of view.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { BehaviorParams, StructBehavior } from '../../behaviors/types.js';

declare module '../../behaviors/types.js' {
  interface StructBehaviorTable {
    /** On: a load that did not set the camera itself runs `camera.frame`; `first-load` (into an empty scene) or every. */
    'camera.behavior.frame-on-load': { when: 'first-load' | 'every-load' };
  }
}

export const FrameOnLoad: StructBehavior<BehaviorParams<'camera.behavior.frame-on-load'>> = {
  id: 'camera.behavior.frame-on-load',
  label: 'Frame on load',
  description: 'Frame everything after a load that did not set the camera itself',
  params: {
    when: PD.Select<'first-load' | 'every-load'>('first-load', [
      ['first-load', 'The first load into an empty scene, and yours that are out of view'],
      ['every-load', 'Every load'],
    ]),
  },
  triggers: [{ event: 'loaded' }],
  explain: (p) => [{ trigger: 'loaded', label: p.when === 'every-load' ? 'Frame every load' : 'Frame the first load' }],
  register(ctx, params) {
    let when = params.when;
    ctx.event('loaded', (e) => {
      if (e.camera || !e.made.length || (when === 'first-load' && !e.first && e.outOfView !== 'shown')) return;
      void ctx.run('camera.frame', {});
    });
    return { update: (p) => (when = p.when), unregister: () => {} };
  },
};
