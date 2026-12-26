/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The animation port's default adapter (_spec/composition.md "Ports", Animation): one frame callback at a time, however
// requests are made from inside its tick (a plan's `done` starting the next, a `progress` requesting another).

import { State } from '@molstar/core/reactive';
import { createSeqSpec } from '@molstar/seq-core/lang';
import { plan } from '@molstar/seq-core/story';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { frameAnimation } from '../animation.js';
import type { SeqAnimationParticipant } from '../ports/index.js';
import { type Frames, installFrames } from './frames.js';

let frames: Frames | undefined;
afterEach(() => {
  frames?.restore();
  frames = undefined;
  vi.useRealTimers();
});

function participant(onProgress: (t: number) => void = () => {}): SeqAnimationParticipant {
  return {
    progress: (_p, t) => onProgress(t),
    show: () => {},
    clear: () => {},
    draw: () => {},
    drawn: new State(0),
    durationOf: (p) => p.duration,
  };
}

describe('frameAnimation', () => {
  it('a request made in a plan’s `done` asks for one tick, not two', () => {
    vi.useFakeTimers({ toFake: ['Date', 'performance'] });
    frames = installFrames();
    const root = createSeqSpec().build();
    const p = plan({ root }, { root }, { duration: 100 });
    const anim = frameAnimation()(participant());
    let chained = false;
    anim.request(p, {
      duration: 100,
      done: () => {
        chained = true;
        anim.request(p, { duration: 100 });
      },
    });
    vi.advanceTimersByTime(50);
    frames.flushOnce();
    vi.advanceTimersByTime(60);
    // run the one queued tick: the plan ends, its `done` requests the next
    const before = frames.callbacks;
    expect(before).toBe(1);
    frames.flushOnce();
    expect(chained).toBe(true);
    expect(frames.callbacks).toBe(1);
    anim.dispose?.();
  });

  it('work that holds the page up pauses a motion: a long frame moves it on by 50 ms, never to its end', () => {
    vi.useFakeTimers({ toFake: ['Date', 'performance'] });
    frames = installFrames();
    const root = createSeqSpec().build();
    const at: number[] = [];
    const anim = frameAnimation()(participant((t) => at.push(t)));
    // time before the request is nobody's
    vi.advanceTimersByTime(5000);
    anim.request(plan({ root }, { root }, { duration: 100 }), { duration: 100 });
    for (const ms of [600, 25, 400]) {
      vi.advanceTimersByTime(ms);
      frames.flushOnce();
    }
    expect(at).toEqual([0.5, 0.75, 1]);
    anim.dispose?.();
  });
});
