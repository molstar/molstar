/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { clamp } from '@molstar/core/math/interpolate';
import type { TracingProps } from './params.js';

/** How much a frame traces */
export interface TraceWork {
  /** the rays a pixel */
  readonly rendersPerFrame: number;
  readonly refineSteps: number;
  readonly steps: number;
  /** one pixel of each 2 x 2 is traced, the others are filled in (`DenoisePass.fill`) */
  readonly isQuarter: boolean;
}

type Props = Pick<TracingProps, 'rendersPerFrame' | 'refineSteps' | 'steps' | 'targetFps'>;

/** The share of a frame at `targetFps` that an iteration at rest may take: what is left is for the view taken over */
const RestShare = 5 / 6;
/** and the trace of a view that moves, whose frame draws the scene as well */
const MovingShare = 1 / 4;
/** The most rays a pixel of a view that moves: more show less than they cost */
const MaxMovingRays = 4;
/** One pixel in four is traced till the least that all of them trace takes less than this share of a frame */
const QuarterEndShare = 3 / 4;
/** and on trial, where a frame, its scene too, takes at most this share of one that traces all pixels */
const TrialShare = 3 / 4;
/** A failed trial is made again where a frame takes this many times as long */
const NextTrial = 1.5;

/**
 * How much each frame of a view traces, by the times of its iterations on the GPU (`effects.md §4`). A view at rest is
 * taken over at any time, so no iteration may be long: more is traced only once two in a row were fast enough for it
 */
export class TraceQuality {
  /** the frame traced last */
  private work: TraceWork | undefined;
  /** what that frame's time tells of: an iteration's trace, a view that moves (with its scene), or nothing */
  private timed: { readonly props: Props; readonly isMoving: boolean; readonly isKept: boolean } | undefined;
  /** the times of the iterations with that work */
  private times: number[] = [];
  /** the time of a ray a pixel at full `steps`, by the last times known: also from an earlier rest */
  private rayTime: number | undefined;
  /** the most rays an iteration of this rest may have: one with more took too long */
  private mostRays = Infinity;
  /** the last frames on end of a view that moves, at most three, that traced the same, with their times */
  private moves: { readonly work: TraceWork; readonly times: readonly number[] } | undefined;
  /**
   * Whether one pixel in four is traced while a view moves: on trial, as the trial told, or as a ray's time at rest did.
   * Undefined: all are
   */
  private quarter: 'trial' | 'tried' | 'known' | undefined;
  /** the time of a frame that traced all pixels before the last trial, and before the last that failed */
  private wholeTime = 0;
  private failedTime = 0;
  /** bumped by `reset`: the times of frames before are not taken */
  private generation = 0;

  /** Another scene or size: nothing known of its times */
  reset() {
    this.work = undefined;
    this.timed = undefined;
    this.times = [];
    this.rayTime = undefined;
    this.mostRays = Infinity;
    this.moves = undefined;
    this.quarter = undefined;
    this.failedTime = 0;
    this.generation += 1;
  }

  /**
   * What the next frame traces: `isMoving` a view's first, `isSample` the first of a further sample at rest; `isKept`
   * where no iteration goes on with what it traces, so that all pixels are
   */
  next(props: Props, isMoving: boolean, isSample: boolean, isKept = false): TraceWork {
    // the scene is drawn too, as where the view moves, once in many iterations
    if (isSample) {
      this.timed = undefined;
      this.moves = undefined;
      return this.getMoving(props, true);
    }
    const work = isMoving || !this.work ? this.getMoving(props, isKept) : this.getResting(props, this.work);
    if (isMoving || !this.work || !isSameWork(this.work, work)) {
      this.work = work;
      this.times = [];
    }
    if (isMoving) this.mostRays = Infinity;
    else this.moves = undefined;
    this.timed = { props, isMoving, isKept };
    return this.work!;
  }

  /**
   * Takes the time (ms) of the frame traced last, and whether none was unfinished before it; undefined where that tells
   * nothing. Once a frame: the canvas may draw others over its image, which trace nothing (marks)
   */
  takeTimer(): ((ms: number, isAlone: boolean) => void) | undefined {
    const { work, timed, generation } = this;
    this.timed = undefined;
    if (!work || !timed) return;
    if (timed.isMoving) {
      return (ms) => {
        if (this.generation === generation) this.takeMovingTime(ms, work, timed.props, timed.isKept);
      };
    }
    return (ms, isAlone) => {
      if (isAlone && this.work === work) this.times.push(ms);
    };
  }

  /**
   * A view that moves may come to take several times as long before it rests (closer up). Its scene is in the time, so
   * two far too long on end (one may be the page's) tell only how long a ray takes at the most: less is traced, then one
   * pixel in four, but that on trial, as it saves nothing where the scene is what takes the time
   */
  private takeMovingTime(ms: number, work: TraceWork, props: Props, isKept: boolean) {
    const { moves } = this;
    const times = moves && isSameWork(moves.work, work) ? [...moves.times.slice(-2), ms] : [ms];
    this.moves = { work, times };
    if (times.length < 2) return;
    const frame = 1000 / props.targetFps;
    // the page may add to one, and of two that the GPU ended at once one has the time of both
    const [before] = times.slice(-2);
    const shorter = Math.min(before, ms);
    const longer = Math.max(before, ms);
    if (work.isQuarter) {
      if (this.quarter === 'trial') {
        if (times.length < 3) return;
        const [, median] = [...times].sort((a, b) => a - b);
        const isFaster = median <= TrialShare * this.wholeTime;
        if (!isFaster) this.failedTime = this.wholeTime;
        // (it saves three quarters at the most: where more, what took the time was the page's, and is over)
        this.quarter = isFaster && median >= this.wholeTime / 4 ? 'tried' : undefined;
      } else if (longer < frame / 4) {
        // all pixels, at most four times as long, have time too
        this.quarter = undefined;
      }
    } else if (shorter > 2 * frame) {
      if (work.steps > getLeastSteps(props.steps) || work.rendersPerFrame > props.rendersPerFrame[0]) {
        const rayTime = (ms / work.rendersPerFrame) * (props.steps / work.steps);
        this.rayTime = Math.max(this.rayTime ?? 0, rayTime);
      } else if (!this.quarter && !isKept) {
        // again only by three on end: in a long turn the page adds to two of them now and then
        if (this.failedTime && (times.length < 3 || Math.min(...times) < NextTrial * this.failedTime)) return;
        this.quarter = 'trial';
        this.wholeTime = shorter;
      }
    } else if (longer < frame) {
      // (what comes to take long after that is another view)
      this.failedTime = 0;
    }
  }

  /** What a view that moves traces: all steps, whose number changes how bright it is, as soon as a ray has time for it */
  private getMoving(
    { rendersPerFrame: [least, most], refineSteps, steps, targetFps }: Props,
    isKept: boolean,
  ): TraceWork {
    const rays = this.rayTime === undefined ? 0 : (MovingShare * 1000) / targetFps / this.rayTime;
    return {
      rendersPerFrame: clamp(Math.floor(rays), least, Math.max(least, Math.min(most, MaxMovingRays))),
      refineSteps: Math.min(1, refineSteps),
      steps: clamp(Math.floor(steps * rays), getLeastSteps(steps), steps),
      isQuarter: !!this.quarter && !isKept,
    };
  }

  private getResting(props: Props, last: TraceWork): TraceWork {
    const [least, most] = props.rendersPerFrame;
    const frame = 1000 / props.targetFps;
    let { rendersPerFrame: rays, steps } = last;

    const { times } = this;
    const latest = times.at(-1);
    // two that agree: one alone may be no trace's (its pipeline not compiled yet) or the page's; for one far too
    // long less is traced already, and more again if it was the page's
    if (latest !== undefined && (times.length > 1 || latest > 2 * frame)) {
      const isAgreed = times.length > 1;
      const before = times.at(-2) ?? latest;
      const longer = Math.max(latest, before);
      const shorter = Math.min(latest, before);
      if (isAgreed && longer < 2 * shorter) {
        this.rayTime = (longer / rays) * (props.steps / steps);
        // the least that all pixels trace, without the scene here; where it takes about a frame as before, and one of the
        // two too long (the page's) changes nothing, so that turns do not differ
        const share = (least / rays) * (getLeastSteps(props.steps) / steps);
        if (share * shorter > frame) this.quarter = 'known';
        else if (share * longer < QuarterEndShare * frame) this.quarter = undefined;
      }
      if (longer < RestShare * frame) {
        const more = Math.min(2, (RestShare * frame) / longer);
        if (steps < props.steps) steps = Math.floor(steps * more);
        // to the nearest: more rays take less than their share, as the denoise takes the same (and an idle GPU's clock
        // rises), so a second ray fits where one takes a bit more than half the time
        else rays = Math.min(Math.round(rays * more), Math.max(rays, this.mostRays));
      } else if (shorter > frame) {
        const share = (RestShare * frame) / shorter;
        if (isAgreed) this.mostRays = rays - 1;
        // what the fewest rays do not save, fewer steps do
        const fewer = Math.max(least, Math.floor(rays * share));
        steps = Math.floor(steps * Math.min(1, (rays * share) / fewer));
        rays = fewer;
      }
    }
    steps = clamp(steps, getLeastSteps(props.steps), props.steps);
    return {
      rendersPerFrame: clamp(rays, least, most),
      refineSteps: steps < props.steps ? Math.min(1, props.refineSteps) : props.refineSteps,
      steps,
      isQuarter: false,
    };
  }
}

function isSameWork(a: TraceWork, b: TraceWork) {
  return (
    a.rendersPerFrame === b.rendersPerFrame &&
    a.steps === b.steps &&
    a.refineSteps === b.refineSteps &&
    a.isQuarter === b.isQuarter
  );
}

/** (the light of a view in motion is mostly noise: more looks at each ray show less than they cost a slow GPU) */
function getLeastSteps(steps: number) {
  return Math.ceil((steps * 3) / 8);
}
