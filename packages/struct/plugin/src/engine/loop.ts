/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { PluginContext } from '@molstar/plugin/context';
import type { StructClock } from './ports.js';

/**
 * The clock port driving the engine's animation loop (plugin › Ports): a frame asked for runs the loop's `tick` at the
 * clock's frame time, synchronously (commits drawn in the frame), and asks again while the canvas has work or a state
 * animation runs. The engine's own loop (`animationLoop.start`, the global animation frames) is never started.
 */
export class EngineLoop {
  private cancel: (() => void) | undefined = undefined;
  private disposed = false;
  private ticking: Promise<void> | undefined = undefined;

  constructor(
    private readonly engine: PluginContext,
    private readonly clock: StructClock,
  ) {}

  /** A frame is asked for and has not run. */
  get frameRequested() {
    return this.cancel !== undefined;
  }

  /** The canvas has work for the next frame, or a state animation runs. */
  get hasWork() {
    const canvas3d = this.engine.canvas3d;
    return (!!canvas3d && !canvas3d.isIdle) || this.engine.managers.animation.isAnimating;
  }

  /** Asks the clock for a frame (once until it runs). */
  requestFrame() {
    if (this.disposed || this.cancel) return;
    this.cancel = this.clock.requestFrame(this.frame);
  }

  /** The last frame's tick (the loop's tick is async: a state animation's step). */
  get lastTick(): Promise<void> | undefined {
    return this.ticking;
  }

  dispose() {
    this.disposed = true;
    this.cancel?.();
    this.cancel = undefined;
  }

  private frame = (time: number) => {
    this.cancel = undefined;
    if (this.disposed) return;
    this.ticking = this.engine.animationLoop.tick(time, { isSynchronous: true }).then(() => {
      if (this.hasWork) this.requestFrame();
    });
  };
}
