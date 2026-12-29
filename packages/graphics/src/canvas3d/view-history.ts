/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import type { Camera, ICamera } from './camera.js';

/** What a pass keeps of a view across frames (`ViewHistory.get`) */
export interface ViewHistoryEntry {
  getByteCount(): number;
  /** the view or the pass goes: its targets destroyed */
  dispose(): void;
}

/**
 * What a view (a `Canvas3D`) keeps across frames, its own where views share a context's passes (`Passes`): the state
 * of the passes that accumulate over frames (temporal multi-sampling's average, illumination's iterations), by pass,
 * and the previous frame's view-projection. What a view reads of the passes' other targets in a later frame
 * (multi-sampling's first frame, illumination's input, marking's base) it draws again where another view drew since
 * (`Passes.lastView`). A pass drawing without a view's (an image's) keeps one of its own
 */
export class ViewHistory {
  private readonly entries = new Map<object, ViewHistoryEntry>();
  /** the last frame of the scene drawn: its view-projection, unjittered, and its time; `hasPrevious` false before it */
  readonly previous = { viewProjection: Mat4.identity(), time: 0 };
  /** the number of that view (`Camera.viewVersion`) */
  private drawnView = 0;
  private _hasPrevious = false;
  get hasPrevious() {
    return this._hasPrevious;
  }

  /** The state `owner` (a pass) keeps of this view, made by `create` on first use */
  get<T extends ViewHistoryEntry>(owner: object, create: () => T): T {
    let entry = this.entries.get(owner) as T | undefined;
    if (!entry) {
      entry = create();
      this.entries.set(owner, entry);
    }
    return entry;
  }

  /**
   * After a frame of the scene drawn with `camera` (its jitter cleared) at `time` (ms): its view-projection and time for
   * the next frame. `viewVersion`: of the view it is of, the one before where the camera was moved in a further sample
   */
  setDrawn(camera: ICamera, viewVersion: number, time: number) {
    Mat4.copy(this.previous.viewProjection, camera.projectionView);
    this.previous.time = time;
    this.drawnView = viewVersion;
    this._hasPrevious = true;
  }

  /** whether `camera` was moved since the last frame drawn, whoever updated it (also to another view and back) */
  hasMoved(camera: Pick<Camera, 'viewVersion'>) {
    return this._hasPrevious && camera.viewVersion !== this.drawnView;
  }

  getByteCount() {
    let count = 0;
    for (const entry of this.entries.values()) count += entry.getByteCount();
    return count;
  }

  /** The view goes (or its context): the passes' state of it released */
  dispose() {
    for (const entry of this.entries.values()) entry.dispose();
    this.entries.clear();
    this._hasPrevious = false;
  }
}
