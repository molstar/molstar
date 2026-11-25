/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `particles.behavior.tiles-follow-camera` (plugin › Behaviors › Default behaviors): a view's camera moved (the camera
// model, mirrored at most once a frame) runs `particles.stream-tiles` (transient, unrecorded): each following list's
// tiles picked again within its budget. At most one run in flight: a move while one runs asks for one more after it.
// Nothing is allocated per move but the run itself.

import type { BehaviorParams, StructBehavior } from '../../behaviors/types.js';

declare module '../../behaviors/types.js' {
  interface StructBehaviorTable {
    /** On: each move of the view's camera, at most once a frame, runs `particles.stream-tiles`. */
    'particles.behavior.tiles-follow-camera': Record<never, never>;
  }
}

export const TilesFollowCamera: StructBehavior<BehaviorParams<'particles.behavior.tiles-follow-camera'>> = {
  id: 'particles.behavior.tiles-follow-camera',
  label: 'Tiles follow the camera',
  description: "Pick a tiled particle list's tiles again as the camera moves",
  params: {},
  triggers: [{ state: 'camera' }],
  explain: () => [{ trigger: 'camera', label: 'Stream the tiles in view' }],
  register(ctx) {
    let running = false;
    let again = false;
    let first = true;
    const stream = () => {
      if (running) {
        again = true;
        return;
      }
      running = true;
      void ctx.run('particles.stream-tiles', {}).finally(() => {
        running = false;
        if (again) {
          again = false;
          stream();
        }
      });
    };
    ctx.state(
      'camera',
      (m) => m.camera.view(),
      () => {
        // the state replays its value at register: no move yet
        if (first) {
          first = false;
          return;
        }
        if (ctx.hasCommand('particles.stream-tiles')) stream();
      },
    );
    return { update: () => {}, unregister: () => {} };
  },
};
