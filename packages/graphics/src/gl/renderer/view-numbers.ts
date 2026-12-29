/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { arrayEqual } from '@molstar/core/util/array';

/** views kept by their values, of a frame and the one before it all: several cameras alternate (the scene's, a pick's) */
const KeptViews = 16;

/** of all renderers: an object drawn by several never takes one's view for another's. 0: no view */
let views = 0;

/**
 * The number of a culling view by its values (`LodView.version`): the same values as one of the last views the same
 * number, others a new one. Compared by value here, once a view set, by number wherever something was made for a view.
 * Two apart: the one after a view's is its ghost's (`LodView.getGhostVersion`). `frame`, a count of them: a view of this
 * one or the one before is never let go. Why: each screen object has a camera of its own, and a pass that sets a view
 * again draws what was culled for it, by its number
 */
export function createViewNumbers() {
  /** the last views, the latest last */
  const kept: { version: number; frame: number; readonly values: Float64Array }[] = [];
  return (values: Float64Array, frame: number) => {
    let i = kept.length - 1;
    while (i >= 0 && !arrayEqual(kept[i].values, values)) --i;
    if (i < 0) {
      while (kept.length >= KeptViews && kept[0].frame < frame - 1) kept.shift();
      views += 2;
      kept.push({ version: views, frame, values: values.slice() });
    } else if (i < kept.length - 1) {
      kept.push(kept.splice(i, 1)[0]);
    }
    const view = kept[kept.length - 1];
    view.frame = frame;
    return view.version;
  };
}
