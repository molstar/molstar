/**
 * Copyright (c) 2018-2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Adam Midlik <midlik@gmail.com>
 */

import { type EasingFunction, getEasingFn } from '@molstar/core/math/easing';
import { Camera } from '../camera.js';
import { getTransitionFn, type TransitionTrajectory } from './transition-functions.js';

export { CameraTransitionManager };

export interface CameraTransitionOptions {
  /** If present, approximates the transion between, [current] -> [keyframes] -> -> [target] */
  keyframes?: CameraTransitionManager.TransitionKeyframes;
  /** Global easing, if easing is specified for keyframes, the "end" frame value is used  */
  easing?: EasingFunction;
  /** Defines shape of the camera trajectory during transition */
  trajectory?: TransitionTrajectory;
  /** A frame of what runs on by itself (a spin, a rock): not a view chosen (`Camera.placements`) */
  runsOn?: boolean;
}

class CameraTransitionManager {
  private t = 0;

  private func: CameraTransitionManager.TransitionFunc = CameraTransitionManager.defaultTransition;
  private start = 0;
  /**
   * The transition starts at the next tick's time, not the last one's: a loop that ticks only while there is work (one
   * on demand, Struct*'s) may have last ticked seconds before, and a start then would end the transition at once (a cut).
   */
  private startPending = false;
  inTransition = false;
  private durationMs = 0;
  private _source: Camera.Snapshot = Camera.createDefaultSnapshot();
  private _target: Camera.Snapshot = Camera.createDefaultSnapshot();
  private _options: CameraTransitionOptions | undefined = void 0;
  private _current = Camera.createDefaultSnapshot();

  get source(): Readonly<Camera.Snapshot> {
    return this._source;
  }
  get target(): Readonly<Camera.Snapshot> {
    return this._target;
  }

  apply(
    to: Partial<Camera.Snapshot>,
    durationMs: number = 0,
    transition?: CameraTransitionManager.TransitionFunc,
    options?: CameraTransitionOptions,
  ) {
    if (!this.inTransition || durationMs > 0) {
      Camera.copySnapshot(this._source, this.camera.state);
    }

    if (!this.inTransition) {
      Camera.copySnapshot(this._target, this.camera.state);
    }

    Camera.copySnapshot(this._target, to);

    if (this._target.radius > this._target.radiusMax) {
      this._target.radius = this._target.radiusMax;
    }

    if (this._target.radius < 0.01) this._target.radius = 0.01;
    if (this._target.radiusMax < 0.01) this._target.radiusMax = 0.01;

    if (
      (!this.inTransition && durationMs <= 0) ||
      (typeof to.mode !== 'undefined' && to.mode !== this.camera.state.mode)
    ) {
      this.finish(this._target);
      return;
    }

    this.inTransition = true;

    if (!this.inTransition || durationMs > 0) {
      this.startPending = true;
      this.durationMs = durationMs;
      this.func = transition || CameraTransitionManager.defaultTransition;
      this._options = options;
    }
  }

  tick(t: number) {
    // The clock may start again (the plugin's animation loop restarts at 0, e.g. after drawing an image): a transition
    // under way keeps the time it has run, rather than extrapolating far past its source.
    if (t < this.t) this.start += t - this.t;
    this.t = t;
    if (this.startPending) {
      this.start = t;
      this.startPending = false;
    }
    this.update();
  }

  /** Ends a transition under way at its target (a cut: what `apply` with no duration does when none is under way). */
  complete() {
    if (this.inTransition) this.finish(this._target);
  }

  /**
   * Stops a transition under way where it is (`controls.md §1`: a person's input wins); what is no view but a setting
   * or the scene's reach (fov, fog, `radiusMax`) is the target's.
   */
  stop() {
    if (!this.inTransition) return;
    const { fov, fog, radiusMax } = this._target;
    this.finish({ fov, fog, radiusMax });
  }

  private finish(to: Partial<Camera.Snapshot>) {
    Camera.copySnapshot(this.camera.state, to);
    this.inTransition = false;
    this.startPending = false;
  }

  private update() {
    if (!this.inTransition) return;

    const normalized = Math.max(0, Math.min((this.t - this.start) / this.durationMs, 1));
    if (normalized === 1) {
      this.finish(this._target!);
      return;
    }

    this.func(this._current, normalized, this._source, this._target, this._options);
    Camera.copySnapshot(this.camera.state, this._current);
  }

  constructor(private camera: Camera) {}
}

namespace CameraTransitionManager {
  export type TransitionKeyframes = {
    t: number;
    snapshot: Partial<Camera.Snapshot>;
    easing?: EasingFunction;
    trajectory?: TransitionTrajectory;
  }[];
  export type TransitionFunc = (
    out: Camera.Snapshot,
    t: number,
    source: Camera.Snapshot,
    target: Camera.Snapshot,
    options?: CameraTransitionOptions,
  ) => void;

  let _tempSource: Camera.Snapshot | undefined = undefined;
  let _tempTarget: Camera.Snapshot | undefined = undefined;

  export function defaultTransition(
    out: Camera.Snapshot,
    t_: number,
    source_: Camera.Snapshot,
    target_: Camera.Snapshot,
    options?: CameraTransitionOptions,
  ): void {
    let sourcePartial: Partial<Camera.Snapshot> = source_;
    let targetPartial: Partial<Camera.Snapshot> = target_;

    let tStart = 0;
    let tEnd = 1;
    let easingKind = options?.easing;
    let trajectoryKind = options?.trajectory;

    const keyframes = options?.keyframes;
    if (keyframes && keyframes.length > 0) {
      for (let i = 0; i < keyframes.length; i++) {
        const keyframe = keyframes[i];
        if (t_ >= keyframe.t) {
          sourcePartial = keyframe.snapshot;
          tStart = keyframe.t;
          break;
        }
      }
      for (let i = 0; i < keyframes.length; i++) {
        const keyframe = keyframes[i];
        if (keyframe.t >= t_) {
          targetPartial = keyframe.snapshot;
          tEnd = keyframe.t;
          easingKind = keyframe.easing ?? easingKind;
          trajectoryKind = keyframe.trajectory ?? trajectoryKind;
          break;
        }
      }
    }

    const easing = getEasingFn(easingKind);
    const t = easing((t_ - tStart) / (tEnd - tStart));

    if (!_tempSource) _tempSource = Camera.createDefaultSnapshot();
    if (!_tempTarget) _tempTarget = Camera.createDefaultSnapshot();

    Camera.copySnapshot(_tempSource, source_);
    Camera.copySnapshot(_tempSource, sourcePartial);
    Camera.copySnapshot(_tempTarget, target_);
    Camera.copySnapshot(_tempTarget, targetPartial);

    const transition = getTransitionFn(trajectoryKind);
    transition(out, t, _tempSource, _tempTarget);
  }
}
