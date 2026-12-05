/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import type { GraphicsContext } from '../../../gl/context.js';
import { PassTargets } from '../pass-targets.js';

/** a context whose render targets have a color texture that tells whether its storage is held */
function context() {
  const createRenderTarget = (width: number, height: number) => {
    let bytes = width * height * 4;
    const texture = {
      getWidth: () => width,
      getHeight: () => height,
      getDepth: () => 0,
      getByteCount: () => bytes,
      define() {},
      releaseStorage() {
        bytes = 0;
      },
      destroyed: false,
      destroy() {
        texture.destroyed = true;
      },
    };
    return { texture, getWidth: () => width, getHeight: () => height };
  };
  return { createRenderTarget } as unknown as GraphicsContext;
}

describe('PassTargets', () => {
  it("releases the passes' targets and a view's own unused by its plan, not another view's", () => {
    const targets = new PassTargets(context());
    const a = {};
    const b = {};
    const shared = targets.createRenderTarget(4, 4);
    const ofA = targets.ownedBy(a, () => targets.createRenderTarget(4, 4));
    const ofB = targets.ownedBy(b, () => targets.createRenderTarget(4, 4));
    // nested: the inner owner's, the outer's again after it
    const [inner, outer] = targets.ownedBy(a, () => [
      targets.ownedBy(b, () => targets.createRenderTarget(4, 4)),
      targets.createRenderTarget(4, 4),
    ]);
    const held = () => [shared, ofA, ofB, inner, outer].map((t) => t.texture.getByteCount() > 0);

    // a's plan uses none of them: the passes' and a's released, b's kept
    targets.releaseUnused(new Set(), a);
    expect(held()).toEqual([false, false, true, true, false]);
    // b's plan: b's released
    targets.releaseUnused(new Set(), b);
    expect(held()).toEqual([false, false, false, false, false]);
  });

  it("keeps every view's targets where the release names no view", () => {
    const targets = new PassTargets(context());
    const ofA = targets.ownedBy({}, () => targets.createRenderTarget(4, 4));
    const shared = targets.createRenderTarget(4, 4);
    targets.releaseUnused(new Set());
    expect([shared, ofA].map((t) => t.texture.getByteCount() > 0)).toEqual([false, true]);
    // all released (an image pass between renders)
    targets.releaseAll();
    expect(ofA.texture.getByteCount()).toBe(0);
  });

  it('destroys every target it made (`destroyAll`), none counted after', () => {
    const targets = new PassTargets(context());
    const made = [targets.createRenderTarget(4, 4), targets.ownedBy({}, () => targets.createRenderTarget(4, 4))];
    targets.destroyAll();
    expect(made.map((t) => (t.texture as unknown as { destroyed: boolean }).destroyed)).toEqual([true, true]);
    expect(targets.getByteCount()).toBe(0);
  });
});
