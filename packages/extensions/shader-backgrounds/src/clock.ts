/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * The background's time of a view, in s: its speed's (`offsetClock`, `offsetTime`: where the speed last changed, so
 * that the time goes on from there, not jumps), and the clock of its last frame
 */
interface ViewClock {
  last: number;
  speed: number;
  offsetClock: number;
  offsetTime: number;
}

/**
 * The background's time on a context, in s since it first drew there (a view's clock is absolute: its ms since the
 * page or process started, past single precision's steps in a shader after a while): its origin, shared by the views
 * so that those at one speed show one time; each view's own speed; and the time of the last view frame, which an image
 * pass (no view) draws at, and where an image pass's frames have a time of their own (a video's), the time its first
 * frame started from
 */
interface ContextClock {
  origin: number | undefined;
  time: number;
  imageStart: number;
  views: WeakMap<object, ViewClock>;
}

/** The background's clocks, by context (any key: a `GraphicsContext`) */
export class BackgroundClocks {
  private readonly contexts = new WeakMap<object, ContextClock>();

  private contextOf(graphics: object) {
    let clock = this.contexts.get(graphics);
    if (!clock)
      this.contexts.set(graphics, (clock = { origin: undefined, time: 0, imageStart: 0, views: new WeakMap() }));
    return clock;
  }

  /** the background's time of a frame of `view` on `graphics` at `viewTime` (the view's, in ms) and `speed` */
  viewTime(graphics: object, view: object, viewTime: number, speed: number) {
    const context = this.contextOf(graphics);
    if (context.origin === undefined) context.origin = viewTime;
    const last = (viewTime - context.origin) / 1000;
    let clock = context.views.get(view);
    if (!clock) context.views.set(view, (clock = { last, speed, offsetClock: 0, offsetTime: 0 }));
    // the time until now at the speed it had: since the last frame too (a view at speed 0 asks for none, so that frame
    // may be long ago), not the new speed over that gap
    if (clock.speed !== speed) {
      clock.offsetTime += (last - clock.offsetClock) * clock.speed;
      clock.offsetClock = last;
      clock.speed = speed;
    }
    clock.last = last;
    context.time = clock.offsetTime + (last - clock.offsetClock) * speed;
    return context.time;
  }

  /**
   * the background's time of an image pass's frame on `graphics`: the last view frame's, 0 before any; with a time of
   * the frame's own (`frameTime`, in s: a video's), from the time at its first frame (`frameTime` 0), so that a canvas
   * drawing meanwhile does not move it on
   */
  imageTime(graphics: object, frameTime?: number) {
    const context = this.contexts.get(graphics);
    const time = context?.time ?? 0;
    if (frameTime === undefined) return time;
    if (!context) return frameTime;
    if (frameTime === 0) context.imageStart = time;
    return context.imageStart + frameTime;
  }
}
