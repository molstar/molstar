/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { now } from '@molstar/core/util/now';

/** How long after its last cull a view is at rest (ms): longer than the frames of a moving view take, slow ones too */
export const ViewRestTimes = { restMs: 250 };

export interface ViewRest {
  /** A view culled just now */
  note(): void;
  destroy(): void;
}

/**
 * Calls `run` once no cull was noted for `ViewRestTimes.restMs`: for what pays off at rest alone and changes no image, so
 * that no frame is drawn for it. A frame of the same view after the last may never come, and passes that cull nothing
 * (marks over it, a pick) draw what it culled. One timer while views are culled, not one a cull
 */
export function createViewRest(run: () => void): ViewRest {
  let notedAt = 0;
  let timer: ReturnType<typeof setTimeout> | undefined;
  const wait = (ms: number) => {
    timer = setTimeout(() => {
      timer = undefined;
      const left = notedAt + ViewRestTimes.restMs - now();
      if (left > 0) wait(left);
      else run();
    }, ms);
    // not keeping Node (headless rendering, tests) alive: its timers are objects, browsers' numbers
    if (typeof timer === 'object') (timer as { unref?: () => void }).unref?.();
  };
  return {
    note() {
      notedAt = now();
      if (timer === undefined) wait(ViewRestTimes.restMs);
    },
    destroy() {
      clearTimeout(timer);
      timer = undefined;
    },
  };
}
