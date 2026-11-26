// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { mock } from '../src/_stories/support/mock-frame.js';
import { isStacked, StackBelowPx } from '../src/_stories/support/real-stage.js';

// The stories' stage at phone width: the panel stacks under the canvas below 600 px (the panel's 360 px took ~95 % of a
// phone's row, the structure a sliver). The rule is `isStacked`; the layout follows it in `RealStage`.

describe('the stage stacks its panel under the canvas', () => {
  it('below the width, and only there', () => {
    expect(StackBelowPx).toBe(600);
    expect(isStacked(375, StackBelowPx)).toBe(true);
    expect(isStacked(599, StackBelowPx)).toBe(true);
    expect(isStacked(600, StackBelowPx)).toBe(false);
    expect(isStacked(1280, StackBelowPx)).toBe(false);
  });

  it('never without a width to stack at, nor before the frame is measured', () => {
    expect(isStacked(375, undefined)).toBe(false);
    expect(isStacked(0, StackBelowPx)).toBe(false);
  });
});

describe('the stage observes its frame only while it is in the document', () => {
  it('observes the frame when stacking is on, and disconnects the observer when the stage is removed', async () => {
    const log: string[] = [];
    class Observer {
      observe() {
        log.push('observe');
      }
      disconnect() {
        log.push('disconnect');
      }
    }
    vi.stubGlobal('ResizeObserver', Observer);
    const { RealStage } = await import('../src/_stories/support/real-stage.js');
    const el = mock(() => RealStage({ stackBelowPx: StackBelowPx }));
    document.body.append(el);
    await Promise.resolve();
    expect(log).toEqual(['observe']);
    el.remove();
    await Promise.resolve();
    expect(log).toEqual(['observe', 'disconnect']);
  });
});
