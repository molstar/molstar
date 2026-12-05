/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `particles.behavior.tiles-follow-camera` (plugin › Behaviors › Default behaviors): a view's camera moved (the camera
// model, mirrored at most once a frame) runs `particles.stream-tiles` (transient, unrecorded): each following list's
// tiles picked again within its budget. Only while `models.particles` holds a list read by tiles: otherwise a move
// runs nothing, loads no chunk and allocates nothing of the behavior's. At most one run in flight: a move while one
// runs asks for one more after it; `unregister` drops that.

import type { BehaviorParams, StructBehavior } from '../../behaviors/types.js';

declare module '../../behaviors/types.js' {
  interface StructBehaviorTable {
    /** On: each move of the view's camera, at most once a frame, runs `particles.stream-tiles` (a tiled list only). */
    'particles.behavior.tiles-follow-camera': Record<never, never>;
  }
}

const NoArgs = {};

export const TilesFollowCamera: StructBehavior<BehaviorParams<'particles.behavior.tiles-follow-camera'>> = {
  id: 'particles.behavior.tiles-follow-camera',
  label: 'Tiles follow the camera',
  description: "Pick a tiled particle list's tiles again as the camera moves",
  params: {},
  triggers: [{ state: 'camera' }, { state: 'particles' }],
  explain: () => [{ trigger: 'camera', label: 'Stream the tiles in view' }],
  register(ctx) {
    let tiled = false;
    let running = false;
    let again = false;
    let live = true;
    const done = () => {
      running = false;
      if (again && live) {
        again = false;
        stream();
      }
    };
    const stream = () => {
      if (running) {
        again = true;
        return;
      }
      running = true;
      void ctx.run('particles.stream-tiles', NoArgs).finally(done);
    };
    const moved = () => {
      if (tiled && live && ctx.hasCommand('particles.stream-tiles')) stream();
    };
    ctx.state(
      'particles',
      (m) => m.particles,
      (lists) => {
        tiled = false;
        for (let i = 0; i < lists.length; i++) if (lists[i].tiled) tiled = true;
      },
    );
    // the state replays its value at register: a tiled list there streams at once
    ctx.state('camera', (m) => m.camera.view(), moved);
    return {
      update: () => {},
      unregister: () => {
        live = false;
        again = false;
      },
    };
  },
};
