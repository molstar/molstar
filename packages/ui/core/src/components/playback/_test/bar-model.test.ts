/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { clipAction, clipShown, playbackBarShown, pressClip, ReferenceStory } from '../bar-model.js';

// The playback bar's models (playback §4), in Node with fake timers: what the bar shows, what the clip's button does,
// the reference story's steps and clips; no timer while nothing plays.

afterEach(() => {
  vi.useRealTimers();
});

const story = (o: { loopToggle?: boolean; keepClip?: boolean } = {}) =>
  new ReferenceStory({
    steps: [
      { title: 'Overview' },
      { title: 'Opening', clip: 1, autoplay: false },
      { title: 'Spin', clip: 2, loop: true },
    ],
    intervalMs: 1000,
    fps: 10,
    ...o,
  });

describe('the playback bar model', () => {
  it('shows with two steps or a clip; the clip part shows on a step without one only when kept (`keepClip`)', () => {
    const one = new ReferenceStory({ steps: [{ title: 'Only' }] });
    expect(playbackBarShown(one.sequence, one.clip)).toBe(false);
    const clipOnly = new ReferenceStory({ steps: [{ title: 'Only', clip: 1, autoplay: false }] });
    expect(playbackBarShown(clipOnly.sequence, clipOnly.clip)).toBe(true);
    const s = story();
    expect(s.clip.duration.value).toBe(0);
    expect(clipShown(s.clip)).toBe(false);
    const kept = story({ keepClip: true });
    expect(clipShown(kept.clip)).toBe(true);
    expect(clipShown(undefined)).toBe(false);
  });

  it("the clip's button: play from here, pause while it plays, replay at the end (not looping)", () => {
    vi.useFakeTimers();
    const s = story();
    s.goTo(1);
    expect(clipAction(s.clip)).toBe('play');
    pressClip(s.clip);
    expect(clipAction(s.clip)).toBe('pause');
    vi.advanceTimersByTime(1500);
    expect(s.clip.playing.value).toBe(false);
    expect(s.clip.time.value).toBe(1);
    expect(clipAction(s.clip)).toBe('replay');
    pressClip(s.clip);
    expect(s.clip.time.value).toBe(0);
    expect(s.clip.playing.value).toBe(true);
    pressClip(s.clip);
    expect(s.clip.playing.value).toBe(false);
    expect(vi.getTimerCount()).toBe(0);
  });

  it('a step shows its clip from the start, playing when it autoplays; a looping clip wraps', () => {
    vi.useFakeTimers();
    const s = story();
    s.sequence.goTo(2);
    expect(s.clip.playing.value).toBe(true);
    expect(s.clip.loop.value).toBe(true);
    vi.advanceTimersByTime(2500);
    expect(s.clip.playing.value).toBe(true);
    expect(s.clip.time.value).toBeLessThan(2);
    expect(clipAction(s.clip)).toBe('pause');
    s.dispose();
    expect(vi.getTimerCount()).toBe(0);
  });

  it('a scrub stops what plays and holds to the length; playing the story steps and wraps', () => {
    vi.useFakeTimers();
    const s = story();
    s.sequence.togglePlay();
    expect(s.sequence.playing.value).toBe(true);
    vi.advanceTimersByTime(1000);
    expect(s.sequence.index.value).toBe(1);
    vi.advanceTimersByTime(2000);
    expect(s.sequence.index.value).toBe(0);
    vi.advanceTimersByTime(2000);
    expect(s.sequence.index.value).toBe(2);
    s.clip.seek(9);
    expect(s.sequence.playing.value).toBe(false);
    expect(s.clip.playing.value).toBe(false);
    expect(s.clip.time.value).toBe(2);
    s.clip.seek(Number.NaN);
    expect(s.clip.time.value).toBe(2);
    expect(vi.getTimerCount()).toBe(0);
  });

  it('the loop is a toggle only when the model offers one', () => {
    expect(story().clip.setLoop).toBeUndefined();
    const s = story({ loopToggle: true });
    s.goTo(1);
    s.clip.setLoop!(true);
    expect(s.clip.loop.value).toBe(true);
    s.clip.seek(1);
    expect(clipAction(s.clip)).toBe('play');
  });
});
