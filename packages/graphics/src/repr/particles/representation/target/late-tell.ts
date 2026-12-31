/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { MergedWantsTimes } from '@molstar/graphics/gl/renderable/merged-wants';

/** A view not looked at for its wants (a moving one's once a while), told again if no later one is (`MergedWants.late`) */
export interface LateTell {
  /** told again after `MergedWantsTimes.retellMs`, at once where the pending work is waited for (`whenReady`) */
  soon(): void;
  /** a later view told, or none to come */
  clear(): void;
}

export function createLateTell(getGraphics: () => GraphicsContext | undefined, tell: () => void): LateTell {
  let timer: ReturnType<typeof setTimeout> | undefined;
  let settle: (() => void) | undefined;

  function clear() {
    if (timer !== undefined) clearTimeout(timer);
    timer = undefined;
    settle?.();
    settle = undefined;
  }
  function run() {
    if (timer === undefined) return;
    clear();
    tell();
  }

  return {
    soon() {
      if (timer !== undefined) return;
      timer = setTimeout(run, MergedWantsTimes.retellMs);
      // quiet: a frame that waited for it would tell a view that moves at each
      const work = new Promise<void>((resolve) => (settle = resolve));
      void getGraphics()?.resources.pending.track(work, 'late tell', { quiet: true, hurry: run });
    },
    clear,
  };
}
