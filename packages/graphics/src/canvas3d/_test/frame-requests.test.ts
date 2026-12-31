/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { FrameRequests } from '../frame-requests.js';

describe('the frames asked of a canvas', () => {
  /** the ticks that draw the scene, each asking for one to follow; the last of them told to be */
  const drawFollowed = (requests: FrameRequests) => {
    let count = 0;
    while (requests.takeScene(false)) {
      if (++count > 100) throw new Error('no end');
      expect(requests.isPending).toBe(false);
      requests.requestFollowUp();
      expect(requests.isPending).toBe(!requests.isLastFollowUp);
    }
    return count;
  };

  it('draws the scene once asked for, or where the tick found it changed', () => {
    const requests = new FrameRequests();
    expect(requests.isPending).toBe(false);
    expect(requests.takeScene(false)).toBe(false);
    expect(requests.takeScene(true)).toBe(true);
    requests.request();
    expect(requests.isPending).toBe(true);
    expect(requests.takeScene(false)).toBe(true);
    expect(requests.isPending).toBe(false);
    expect(requests.takeScene(false)).toBe(false);
  });

  it('draws an output asked for alone, or with the scene', () => {
    const requests = new FrameRequests();
    requests.requestOutput();
    expect(requests.isPending).toBe(true);
    expect(requests.isScenePending).toBe(false);
    expect(requests.takeScene(false)).toBe(false);
    expect(requests.takeOutput()).toBe(true);
    expect(requests.takeOutput()).toBe(false);
  });

  it('ends frames that only follow one another, from anew where something else asks', () => {
    const requests = new FrameRequests();
    requests.request();
    const count = drawFollowed(requests);
    // the levels of the GPU's test, twice those of the CPU's, and the last by none
    expect(count).toBe(1 + 4);
    expect(requests.isLastFollowUp).toBe(true);
    // further samples of the last: still by none
    expect(requests.takeScene(false)).toBe(false);
    expect(requests.isLastFollowUp).toBe(true);

    requests.request();
    expect(drawFollowed(requests)).toBe(count);
    // asked for in between, by a camera that moves
    for (let i = 0; i < 10; ++i) {
      requests.requestFollowUp();
      expect(requests.takeScene(true)).toBe(true);
      expect(requests.isLastFollowUp).toBe(false);
    }
  });
});
