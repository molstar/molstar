/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Observable } from '@molstar/core/reactive';
import type { PluginContext } from '@molstar/engine/context';
import type { EngineCanvasEvent } from './bridge.js';
import { isManualClock, type StructClock } from './ports.js';

/**
 * The clock port driving the engine's animation loop (plugin › Ports): a frame asked for runs the loop's `tick` at the
 * clock's frame time, synchronously (commits drawn in the frame), and asks again while the canvas has work or a state
 * animation runs; an idle canvas given work (its `wake`, a state animation started: the bridge's `canvas` events) asks
 * for one. With illumination a tick may draw nothing while the GPU is behind, but on a manual clock, whose frames are the
 * same on every run. The engine's own loop (`animationLoop.start`, the global animation frames) is never started.
 */
export class EngineLoop {
  private cancel: (() => void) | undefined = undefined;
  private disposed = false;
  private ticking: Promise<void> | undefined = undefined;
  private readonly woken: { unsubscribe(): void } | undefined;

  constructor(
    private readonly engine: PluginContext,
    private readonly clock: StructClock,
    canvasEvents?: Observable<EngineCanvasEvent>,
  ) {
    // work given to an idle canvas between frames (a state update's representations, a camera move, a resize) is drawn
    // only if a frame is asked for: no other frame comes
    this.woken = canvasEvents?.subscribe((e) => {
      if (e.kind === 'wake') this.requestFrame();
    });
  }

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
    this.woken?.unsubscribe();
    this.cancel?.();
    this.cancel = undefined;
  }

  private frame = (time: number) => {
    this.cancel = undefined;
    if (this.disposed) return;
    this.ticking = this.engine.animationLoop
      .tick(time, { isSynchronous: true, mayWait: !isManualClock(this.clock) })
      .then(() => {
        if (this.hasWork) this.requestFrame();
      });
  };
}
