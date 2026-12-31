/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { TracingParams, type TracingProps } from '../params.js';
import { TraceQuality, type TraceWork } from '../trace-quality.js';

const Defaults = PD.getDefaultValues(TracingParams);
/** a frame at the default rate (ms) */
const Frame = 1000 / Defaults.targetFps;
const LeastSteps = 12;

/** A GPU that takes `ray` ms a ray at full steps, a share of it whatever the steps, and `fixed` ms a frame */
function createGpu(ray: number, fixed = 3) {
  return ({ rendersPerFrame, steps }: TraceWork) => fixed + rendersPerFrame * ray * (0.5 + steps / Defaults.steps / 2);
}
type Gpu = ReturnType<typeof createGpu>;

/** A view turned for a frame, then `n` iterations at rest: what each traced, with its time */
function rest(quality: TraceQuality, gpu: Gpu, n = 31, props: TracingProps = Defaults) {
  const moving = quality.next(props, true, false);
  const iterations = Array.from({ length: n }, () => {
    const work = quality.next(props, false, false);
    const time = gpu(work);
    quality.takeTimer()!(time, true);
    return { ...work, time };
  });
  return { moving, iterations, last: iterations.at(-1)! };
}

const isLeast = (w: TraceWork) => w.rendersPerFrame === 1 && w.steps === LeastSteps;

describe('trace quality', () => {
  // by a ray's time, from a fast GPU and a small model to a weak one
  const Rays = [0.2, 0.5, 1, 2, 4, 7, 10, 15, 22, 30, 50, 90, 200];

  it('has no iteration at rest over the time of a frame, but one that traces the least, or two a rest by a bit', () => {
    for (const fixed of [0, 3, 10]) {
      for (const ray of [...Rays, 17, 18]) {
        const quality = new TraceQuality();
        for (let k = 0; k < 3; ++k) {
          const { iterations } = rest(quality, createGpu(ray, fixed));
          const over = iterations.filter((i) => !isLeast(i) && i.time > Frame).map((i) => i.time);
          expect(over.length, `${fixed} ms and ${ray} a ray, rest ${k}`).toBeLessThanOrEqual(2);
          for (const time of over) expect(time).toBeLessThan(1.12 * Frame);
        }
      }
    }
  });

  it('traces as much as fits in it', () => {
    const at = (ray: number) => {
      const { rendersPerFrame, steps } = rest(new TraceQuality(), createGpu(ray)).last;
      return [rendersPerFrame, steps];
    };
    expect(at(0.2)).toEqual([16, 32]);
    expect(at(2)).toEqual([12, 32]);
    expect(at(4)).toEqual([6, 32]);
    // where one takes a bit more than half the time
    expect(at(15)).toEqual([2, 32]);
    // a ray with all its steps, one with some, one with the fewest
    expect(at(22)).toEqual([1, 32]);
    expect(at(30)[0]).toBe(1);
    expect(at(30)[1]).toBeGreaterThan(LeastSteps);
    expect(at(90)).toEqual([1, LeastSteps]);
  });

  it('settles', () => {
    for (const ray of [...Rays, 17, 18]) {
      const { iterations } = rest(new TraceQuality(), createGpu(ray));
      const works = iterations.slice(-12).map((i) => `${i.rendersPerFrame} ${i.steps}`);
      expect(new Set(works).size, `${ray} ms a ray`).toBe(1);
    }
  });

  it('traces a moving view with all steps where a ray has time for them, the first with the least', () => {
    const moving = (ray: number) => {
      const quality = new TraceQuality();
      const first = rest(quality, createGpu(ray)).moving;
      expect(first).toEqual({ rendersPerFrame: 1, steps: LeastSteps, refineSteps: 1, isQuarter: false });
      return rest(quality, createGpu(ray)).moving;
    };
    expect(moving(1)).toEqual({ rendersPerFrame: 4, steps: 32, refineSteps: 1, isQuarter: false });
    expect(moving(3)).toEqual({ rendersPerFrame: 2, steps: 32, refineSteps: 1, isQuarter: false });
    expect(moving(7)).toEqual({ rendersPerFrame: 1, steps: 32, refineSteps: 1, isQuarter: false });
    expect(moving(15).steps).toBeLessThan(32);
    expect(moving(70)).toEqual({ rendersPerFrame: 1, steps: LeastSteps, refineSteps: 1, isQuarter: true });
    expect(moving(40)).toEqual({ rendersPerFrame: 1, steps: LeastSteps, refineSteps: 1, isQuarter: false });
  });

  it('traces less of a moving view that comes to take far too long, by two frames on end', () => {
    const quality = new TraceQuality();
    const { last } = [rest(quality, createGpu(1)), rest(quality, createGpu(1))][1];
    const move = (ms: number) => {
      const work = quality.next(Defaults, true, false);
      quality.takeTimer()!(ms, false);
      return work;
    };
    const full = move(20);
    expect(full.rendersPerFrame).toBe(4);
    // slow, but not far too: the scene may be what takes its time; and single ones, the page's
    for (const ms of [1.9 * Frame, 1.9 * Frame, 5 * Frame, 20, 5 * Frame, 20]) expect(move(ms)).toEqual(full);
    move(5 * Frame);
    move(5 * Frame);
    expect(isLeast(move(3 * Frame))).toBe(true);
    // till a rest tells the time of a ray again
    expect(isLeast(move(20))).toBe(true);
    expect(rest(quality, createGpu(1)).last.rendersPerFrame).toBe(last.rendersPerFrame);
    expect(move(20)).toEqual(full);
    // a frame of before `reset` tells nothing of what is drawn after
    move(5 * Frame);
    quality.next(Defaults, true, false);
    const late = quality.takeTimer()!;
    quality.reset();
    late(5 * Frame, false);
    expect(rest(quality, createGpu(1), 0).moving).toEqual({
      rendersPerFrame: 1,
      steps: LeastSteps,
      refineSteps: 1,
      isQuarter: false,
    });
  });

  it('traces one pixel in four of a moving view where the least of all takes more than a frame', () => {
    // (the least at rest takes 3 ms and 11/16 of a ray's)
    const least = (ms: number) => createGpu((ms - 3) / (0.5 + LeastSteps / Defaults.steps / 2));
    const quality = new TraceQuality();
    const isQuarter = (ms: number) => {
      const { iterations } = rest(quality, least(ms));
      expect(iterations.some((i) => i.isQuarter)).toBe(false);
      return quality.next(Defaults, true, false).isQuarter;
    };
    expect(isQuarter(0.9 * Frame)).toBe(false);
    expect(isQuarter(1.1 * Frame)).toBe(true);
    // about a frame: as before, so that turns do not differ
    expect(isQuarter(0.9 * Frame)).toBe(true);
    expect(isQuarter(0.7 * Frame)).toBe(false);
    expect(isQuarter(0.9 * Frame)).toBe(false);
    // not the input of another sample, which the average keeps
    expect(isQuarter(2 * Frame)).toBe(true);
    quality.next(Defaults, false, false);
    expect(quality.next(Defaults, false, true).isQuarter).toBe(false);
    quality.reset();
    expect(quality.next(Defaults, true, false).isQuarter).toBe(false);
  });

  it('is not told by one iteration that took longer', () => {
    // (0.9 of a frame, and once in a while the page's time as well)
    const quality = new TraceQuality();
    const time = (k: number) => (k % 5 === 2 ? 1.3 : 0.9) * Frame;
    quality.next(Defaults, true, false);
    for (let k = 0; k < 31; ++k) {
      quality.next(Defaults, false, false);
      quality.takeTimer()!(time(k), true);
    }
    expect(quality.next(Defaults, true, false).isQuarter).toBe(false);
  });

  describe('of a moving view whose frames take far too long', () => {
    /** The next frame of a view that moves, which takes `ms` */
    const frame = (quality: TraceQuality, ms: number | ((work: TraceWork) => number), isKept = false) => {
      const work = quality.next(Defaults, true, false, isKept);
      quality.takeTimer()!(typeof ms === 'number' ? ms : ms(work), false);
      return work;
    };
    /** `n` of them, by the time of its scene and of the least that all pixels trace */
    const move = (quality: TraceQuality, scene: number, trace: number, n = 12, isKept = false) =>
      Array.from({ length: n }, () =>
        frame(
          quality,
          (w) => scene + (trace * w.rendersPerFrame * w.steps) / LeastSteps / (w.isQuarter ? 4 : 1),
          isKept,
        ),
      );
    const countQuarter = (works: readonly TraceWork[]) => works.filter((w) => w.isQuarter).length;

    it('traces one pixel in four where that saves enough, before the time of a ray is known too', () => {
      const works = move(new TraceQuality(), 28, 83);
      expect(works.map((w) => w.isQuarter).indexOf(true)).toBe(2);
      expect(countQuarter(works)).toBe(10);
    });

    it('goes on with all pixels where the scene takes the time, tried once till frames take longer yet', () => {
      const quality = new TraceQuality();
      const works = move(quality, 100, 20, 30);
      expect(countQuarter(works)).toBe(3);
      expect(isLeast(works.at(-1)!)).toBe(true);
      // the next turns, a rest between that tells no more
      rest(quality, createGpu(20));
      expect(countQuarter(move(quality, 100, 20))).toBe(0);
      expect(move(quality, 28, 180).at(-1)!.isQuarter).toBe(true);
      // (not by two that the page added to)
      const held = new TraceQuality();
      move(held, 100, 20);
      for (const ms of [250, 220]) frame(held, ms);
      expect(countQuarter(move(held, 100, 20))).toBe(0);
      // or till they were fast between
      const other = new TraceQuality();
      move(other, 100, 20);
      move(other, 15, 5, 3);
      expect(move(other, 20, 90).at(-1)!.isQuarter).toBe(true);
    });

    it('traces less of all pixels first, as when it gets closer than it was at rest', () => {
      const quality = new TraceQuality();
      rest(quality, createGpu(3));
      expect(move(quality, 10, 3)[0].steps).toBe(32);
      const works = move(quality, 28, 83);
      const first = works.findIndex((w) => w.isQuarter);
      expect(isLeast(works[first - 1])).toBe(true);
      expect(works.slice(first).every((w) => w.isQuarter)).toBe(true);
    });

    it('is told by most of the frames on trial: one late, or two that ended at once', () => {
      // 111 ms for all pixels, 65 for one in four
      for (const times of [
        [65, 130, 1],
        [130, 1, 65],
        [65, 65, 130],
        [130, 65, 65],
      ]) {
        const quality = new TraceQuality();
        move(quality, 28, 83, 2);
        for (const ms of times) expect(frame(quality, ms).isQuarter).toBe(true);
        expect(frame(quality, 65).isQuarter, times.join()).toBe(true);
      }
      // 120 for all pixels, 105 for one in four
      for (const times of [
        [105, 209, 1],
        [209, 1, 105],
      ]) {
        const quality = new TraceQuality();
        move(quality, 100, 20, 2);
        for (const ms of times) expect(frame(quality, ms).isQuarter).toBe(true);
        expect(frame(quality, 120).isQuarter, times.join()).toBe(false);
      }
    });

    it('is not told by what the page took', () => {
      // two frames held up, on a GPU that has time for all pixels
      for (const [scene, trace] of [
        [4, 10],
        [17, 4],
      ]) {
        const quality = new TraceQuality();
        for (const ms of [150, 120]) frame(quality, ms);
        expect(countQuarter(move(quality, scene, trace, 30))).toBe(3);
        // which says nothing of a view that does take long
        expect(move(quality, 28, 83).at(-1)!.isQuarter).toBe(true);
      }
      // one of two before a trial, where the scene is what takes the time
      const quality = new TraceQuality();
      for (const ms of [85, 400]) frame(quality, ms);
      expect(countQuarter(move(quality, 80, 5, 30))).toBe(3);
    });

    it('goes back to all pixels without a rest where they surely have time', () => {
      const quality = new TraceQuality();
      rest(quality, createGpu(90));
      expect(countQuarter(move(quality, 28, 83))).toBe(12);
      // two that ended at once are not that fast
      for (const ms of [14, 27, 1, 14, 14]) expect(frame(quality, ms).isQuarter).toBe(true);
      // the view goes far away
      expect(countQuarter(move(quality, 2, 3).slice(2))).toBe(0);
    });

    it('traces all pixels where no iteration replaces what it traces', () => {
      const quality = new TraceQuality();
      expect(countQuarter(move(quality, 28, 83, 12, true))).toBe(0);
      expect(countQuarter(move(quality, 28, 83))).toBe(12 - 1);
      rest(quality, createGpu(90));
      expect(countQuarter(move(quality, 28, 83, 12, true))).toBe(0);
      expect(countQuarter(move(quality, 28, 83))).toBe(12);
    });
  });

  it('raises by two times that agree, not by one that was too short', () => {
    const quality = new TraceQuality();
    const slow = createGpu(90);
    rest(quality, slow, 2);
    // an iteration drawn without its trace (its pipeline compiles), or that ended with the one before
    quality.next(Defaults, false, false);
    quality.takeTimer()!(1, true);
    expect(isLeast(quality.next(Defaults, false, false))).toBe(true);
    quality.takeTimer()!(slow({ rendersPerFrame: 1, steps: LeastSteps, refineSteps: 1, isQuarter: false }), true);
    expect(isLeast(quality.next(Defaults, false, false))).toBe(true);
    expect(isLeast(rest(quality, slow, 0).moving)).toBe(true);
  });

  it('does not come down for one that was too long, as with a page that is busy', () => {
    const quality = new TraceQuality();
    const { last } = rest(quality, createGpu(2));
    for (const time of [last.time, 1.8 * Frame, last.time, last.time]) {
      expect(quality.next(Defaults, false, false).rendersPerFrame).toBe(last.rendersPerFrame);
      quality.takeTimer()!(time, true);
    }
  });

  it('goes on after one that was far too long, as with a page that stood still', () => {
    const quality = new TraceQuality();
    const gpu = createGpu(2);
    const { last } = rest(quality, gpu);
    const { moving } = rest(quality, gpu, 0);
    quality.next(Defaults, false, false);
    quality.takeTimer()!(5 * Frame, true);
    // less at first
    const time = (work: TraceWork) => quality.takeTimer()!(gpu(work), true);
    const next = quality.next(Defaults, false, false);
    expect(next.rendersPerFrame).toBeLessThan(moving.rendersPerFrame);
    time(next);
    for (let i = 0; i < 20; ++i) time(quality.next(Defaults, false, false));
    expect(quality.next(Defaults, false, false).rendersPerFrame).toBe(last.rendersPerFrame);
  });

  it('does not judge a ray by a time that another does not agree with', () => {
    const quality = new TraceQuality();
    const { moving } = [rest(quality, createGpu(1)), rest(quality, createGpu(1))][1];
    const last = quality.next(Defaults, false, false);
    quality.takeTimer()!(300, true);
    expect(quality.next(Defaults, false, false)).toEqual(last);
    expect(quality.next(Defaults, true, false)).toEqual(moving);
  });

  it('draws the input of another sample with what a moving view traces, and is as before after', () => {
    const quality = new TraceQuality();
    const { last } = rest(quality, createGpu(1));
    const { rendersPerFrame, steps } = quality.next(Defaults, false, true);
    expect([rendersPerFrame, steps]).toEqual([4, 32]);
    expect(quality.takeTimer()).toBeUndefined();
    expect(quality.next(Defaults, false, false).rendersPerFrame).toBe(last.rendersPerFrame);
  });

  it('comes down at once from what another scene afforded', () => {
    const quality = new TraceQuality();
    rest(quality, createGpu(1));
    const { iterations } = rest(quality, createGpu(60));
    // one that took far too long is enough
    expect(iterations[0].time).toBeGreaterThan(200);
    for (const i of iterations.slice(1)) expect(i.time).toBeLessThan(2 * Frame);
    expect(isLeast(iterations[4])).toBe(true);
    // `reset`: not even one
    rest(quality, createGpu(1));
    quality.reset();
    expect(rest(quality, createGpu(60)).iterations.every(isLeast)).toBe(true);
  });

  it('takes the time of an iteration alone, and of the one it was', () => {
    const quality = new TraceQuality();
    quality.next(Defaults, true, false);
    // its input as well: another sample of the view
    quality.next(Defaults, false, true);
    expect(quality.takeTimer()).toBeUndefined();
    quality.next(Defaults, false, false);
    quality.takeTimer()!(1, false);
    quality.next(Defaults, false, false);
    quality.takeTimer()!(1, false);
    // (neither ran alone)
    expect(isLeast(quality.next(Defaults, false, false))).toBe(true);
    const early = quality.takeTimer()!;
    // marks drawn over the image next
    expect(quality.takeTimer()).toBeUndefined();
    // answered once the view moved on: no time of this rest's
    const { moving } = rest(quality, createGpu(90), 1);
    early(1, true);
    early(1, true);
    expect(isLeast(moving)).toBe(true);
    expect(isLeast(quality.next(Defaults, false, false))).toBe(true);
  });

  it('stays within the rays and steps given', () => {
    const props: TracingProps = { ...Defaults, rendersPerFrame: [2, 3], steps: 4, refineSteps: 0 };
    for (const ray of Rays) {
      const quality = new TraceQuality();
      for (let k = 0; k < 2; ++k) {
        const { moving, iterations } = rest(quality, createGpu(ray), 20, props);
        for (const w of [moving, ...iterations]) {
          expect([2, 3]).toContain(w.rendersPerFrame);
          expect([2, 3, 4]).toContain(w.steps);
          expect(w.refineSteps).toBe(0);
        }
      }
    }
  });
});
