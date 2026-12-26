/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Sphere3D } from '@molstar/core/math/geometry';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { Representation } from '../repr/representation.js';
import type { Canvas3DCameraResetOptions } from './canvas3d.js';
import type { TrackballControls } from './controls/trackball.js';
import type { Canvas3DParts } from './parts.js';

/** What the camera reset reads besides the canvas's parts */
export interface Canvas3DCameraResetHost {
  readonly parts: Canvas3DParts;
  readonly controls: TrackballControls;
  /** whether an XR session is presenting (its scale is kept then) */
  isXRPresenting(): boolean;
  /** resets the XR scale (outside a session) */
  resetXRScale(): void;
  /** the scene's radius as the camera's `radiusMax` takes it (`Canvas3DProps.sceneRadiusFactor`) */
  getSceneRadius(): number;
  /** the representations of the scene layer, additions left out: what a camera is on */
  getContent(): Iterable<Representation.Any>;
}

/**
 * The camera reset of a canvas: requested by the API (`Canvas3D.requestCameraReset`) or by a scene commit that moved
 * objects out of view, resolved once the whole scene is committed (`resolve`), with the options of the request
 */
export interface Canvas3DCameraReset {
  /** a reset waits for the scene's commit */
  readonly requested: boolean;
  /** requests a reset with `options` (merged into those of an earlier unresolved request) */
  request(options?: Canvas3DCameraResetOptions): void;
  /** requests a reset without a transition (the camera has no state yet) */
  requestImmediate(): void;
  /** before the main scene commits: the bounding sphere its visible objects had */
  beforeCommit(): void;
  /**
   * After the main scene committed: requests a reset where objects moved out of the old bounds or out of view (unless
   * the props reset by hand, or somebody placed the camera: `keepPlacedCamera`), immediate where the scene was empty;
   * `empty`: no representation was in the scene
   */
  afterCommit(empty: boolean): void;
  /** before `repr` is added or removed (`isGone`): what a placed camera was placed over is kept count of */
  changing(repr: Representation.Any, isGone: boolean): void;
  /**
   * Whether the camera is somebody's, over something still seen, and no reset that fits the scene waits
   * (`Canvas3D.isCameraPlaced`)
   */
  readonly isPlaced: boolean;
  /**
   * After a commit (`afterCommit`), with the scene's radius as the camera's `radiusMax` takes it: sets that and, where
   * the camera clips by nothing but the scene's own depth, the `radius` it is clipped by, for all of the scene to be
   * drawn (`canvas.md §1`)
   */
  followDepth(): void;
  /** the camera's `radiusMax`: the scene's radius, or as far as the scene now reaches from the camera's target */
  readonly reach: number;
  /** Whether the camera's depth is a person's clipping or a focus's own: what comes beyond it is cut */
  readonly isDepthOwn: boolean;
  /** after a tick moved the camera: what came out of view during an eased move is framed once that has ended */
  afterMove(): void;
  /** Resets the camera to the visible scene where a reset was requested (after the whole scene committed) */
  resolve(): void;
}

/**
 * How far past the visible bounds before a commit an object's bounds may reach, a part of the smaller radius of the
 * two, and still be no new content to reset the camera to: the same content drawn otherwise (cartoon for spacefill, a
 * list on a page store, whose bounds are a looser bound of its copies) reaches past them by up to about a tenth; an
 * object small against them (a protein added off a cell) by a part of its own size
 */
export const CameraResetMargin = 0.15;

export function createCanvas3DCameraReset(host: Canvas3DCameraResetHost): Canvas3DCameraReset {
  const { parts, controls } = host;
  let requested = false;
  /** what waits is frames of what runs on, nothing else */
  let runsOn = false;
  /** `Camera.placements` when a reset last fitted the view: as many now, and nobody has placed the camera since */
  let fitted = 0;
  /** the scene's content when the camera was placed, what is left of it, and which placement that was */
  let over: { readonly placements: number; readonly left: Set<Representation.Any>; readonly any: boolean } | undefined;

  function placedOver(placements: number) {
    const left = new Set(host.getContent());
    if (over?.placements === placements && ![...left].some((r) => r.state.visible)) return;
    over = { placements, left, any: left.size > 0 };
  }

  /** somebody placed the camera since a reset last fitted the scene, and such a camera is kept */
  const isKept = () => !!parts.attribs.keepPlacedCamera && parts.camera.placements !== fitted;

  /**
   * Whether somebody placed the camera, over something that is there still: a picture that changes does not take it away
   * (`canvas.md §1`). Once all of that is gone or hidden, what came instead is a scene with no camera of its own
   */
  function isPlaced() {
    const { placements } = parts.camera;
    if (!isKept()) return false;
    return over?.placements !== placements || !over.any || isLeft();
  }

  /** some of what the camera was placed over is seen */
  function isLeft() {
    for (const repr of over!.left) if (repr.state.visible) return true;
    return false;
  }

  /** the visible bounds before the first commit during an eased move, while such commits wait for its end */
  let beforeMove: Sphere3D | undefined;

  /**
   * How far the wheel goes, by the visible scene's radius. At a commit never nearer than the camera is or goes to, which
   * would move it (`isKeeping`)
   */
  function adjustDistances(isKeeping: boolean) {
    const auto = controls.props.autoAdjustMinMaxDistance;
    const { radius } = parts.scene.boundingSphereVisible;
    if (auto.name !== 'on' || !(radius > 0)) return;
    const { minDistanceFactor, minDistancePadding, maxDistanceFactor, maxDistanceMin } = auto.params;
    let maxDistance = Math.max(maxDistanceFactor * radius, maxDistanceMin);
    if (isKeeping) {
      const { camera } = parts;
      const { position, target } = camera.getSettledSnapshot();
      maxDistance = Math.max(
        maxDistance,
        Vec3.distance(position, target),
        Vec3.distance(camera.state.position, camera.state.target),
      );
      if (maxDistance !== controls.props.maxDistance) controls.setProps({ maxDistance });
      return;
    }
    controls.setProps({ minDistance: minDistanceFactor * radius + minDistancePadding, maxDistance });
  }

  /**
   * The depth all of the scene was drawn in when the camera was put where it is (`radius`, of the visible scene
   * `sphere`), and the one it was given since (`given`): the camera's radius is another, and it is somebody's own
   */
  let depth: { readonly radius: number; readonly sphere: Sphere3D; given: number } | undefined;
  let reach = 0;

  function hasSceneDepth() {
    const { radius, radiusMax } = parts.camera.getSettledSnapshot();
    // (a setting's percent is a whole one: as near as that is the same)
    const isGiven = !!depth && Math.abs(radius - depth.given) <= 0.0051 * Math.max(radiusMax, depth.given);
    return { isGiven, isAll: isGiven || radius >= radiusMax * (1 - 1e-6) };
  }

  function followDepth() {
    const { camera, scene } = parts;
    const radiusMax = host.getSceneRadius();
    const { center, radius } = scene.boundingSphereVisible;
    const { isGiven, isAll } = hasSceneDepth();
    if (!isAll || !(radius > 0)) {
      reach = Math.max(radiusMax, isGiven ? depth!.given : 0);
      camera.setState({ radiusMax: reach }, 0);
      return;
    }
    const settled = camera.getSettledSnapshot();
    if (!isGiven || !depth)
      depth = {
        radius: settled.radius,
        sphere: Sphere3D.clone(
          oldBoundingSphereVisible.radius > 0 ? oldBoundingSphereVisible : lastBoundingSphereVisible,
        ),
        given: 0,
      };
    const all = Vec3.distance(settled.target, center) + radius;
    // the same scene, or one within it: as it was, the fog with it
    const isWider = depth.sphere.radius > 0 && isNewContent(scene.boundingSphereVisible, depth.sphere);
    depth.given = isWider ? Math.max(depth.radius, all) : depth.radius;
    reach = Math.max(radiusMax, depth.given);
    camera.setState({ radiusMax: reach, radius: depth.given }, 0);
  }

  const options: Canvas3DCameraResetOptions = {
    durationMs: undefined,
    snapshot: undefined,
    keyframes: undefined,
    easing: undefined,
    trajectory: undefined,
    fits: undefined,
  };
  /** the bounding sphere of the visible objects before the last commit */
  const oldBoundingSphereVisible = Sphere3D();
  /** the last there was: a scene may be empty for a commit between what goes and the same drawn anew */
  const lastBoundingSphereVisible = Sphere3D();
  const cameraSphere = Sphere3D();

  function shouldReset(old = oldBoundingSphereVisible) {
    const { camera, scene } = parts;
    if (camera.state.radiusMax === 0) return true;

    if (camera.transition.inTransition || options.snapshot) return false;

    let cameraSphereOverlapsNone = true,
      isEmpty = true;
    // (the view's size, not a depth given to what came since)
    const isWider = hasSceneDepth().isGiven && camera.state.radius > depth!.radius;
    Sphere3D.set(cameraSphere, camera.state.target, isWider ? depth!.radius : camera.state.radius);

    // check if any renderable has moved outside of the old bounding sphere
    // and if no renderable is overlapping with the camera sphere
    for (const r of scene.renderables) {
      // a part of what another renderable holds (a finer level near the view): its bounds, not nested in the whole's,
      // are no new content to reset to
      if (!r.state.visible || r.state.partial) continue;

      const b = r.values.boundingSphere.ref.value;
      if (!b.radius) continue;

      isEmpty = false;
      // beside what the camera is on: it stays there, whatever the size of what came
      if (r.state.addition) {
        if (Sphere3D.overlaps(cameraSphere, b)) cameraSphereOverlapsNone = false;
        continue;
      }
      const cameraDist = Vec3.distance(cameraSphere.center, b.center);
      if (
        (cameraDist > cameraSphere.radius || cameraDist > b.radius || b.radius > camera.state.radiusMax) &&
        isNewContent(b, old)
      )
        return true;
      if (Sphere3D.overlaps(cameraSphere, b)) cameraSphereOverlapsNone = false;
    }

    return cameraSphereOverlapsNone || (!isEmpty && cameraSphere.radius <= 0.1);
  }

  /**
   * whether `b` reaches past `old`, the visible bounds before the commit, by more than `CameraResetMargin` of the smaller radius
   * (a bounds of no number new). Compared commit to commit: content growing a little each commit not followed
   */
  function isNewContent(b: Sphere3D, old: Sphere3D) {
    if (!(old.radius > 0)) return true;
    const past = Vec3.distance(old.center, b.center) + b.radius - old.radius;
    return !(past <= CameraResetMargin * Math.min(old.radius, b.radius));
  }

  return {
    get requested() {
      return requested;
    },
    request: (next) => {
      runsOn = !!next?.runsOn && (!requested || runsOn);
      Object.assign(options, next);
      // (a request without a view of its own leaves the one that waits)
      if (next && 'snapshot' in next) options.fits = next.fits;
      requested = true;
    },
    requestImmediate: () => {
      runsOn = false;
      requested = true;
      options.durationMs = 0;
    },
    changing: (repr, isGone) => {
      const { placements } = parts.camera;
      if (placements !== fitted && over?.placements !== placements) {
        placedOver(placements);
      }
      if (isGone) over?.left.delete(repr);
    },
    beforeCommit: () => {
      Sphere3D.copy(oldBoundingSphereVisible, parts.scene.boundingSphereVisible);
      if (oldBoundingSphereVisible.radius > 0) Sphere3D.copy(lastBoundingSphereVisible, oldBoundingSphereVisible);
    },
    afterCommit: (empty) => {
      // a placed camera over what is all gone and came back where it was: an animation's parts made anew
      const isAnew = empty && isKept() && !!over?.any && !shouldReset(lastBoundingSphereVisible);
      if (!parts.props.camera.manualReset && !isAnew && (empty || (!isPlaced() && shouldReset()))) {
        requested = true;
        runsOn = false;
      } else if (over?.any && !isLeft()) {
        // all of it drawn anew where it was: the camera is on that now
        placedOver(over.placements);
      }
      if (!parts.props.camera.manualReset) {
        adjustDistances(true);
        // `shouldReset` answers nothing during a move: asked again at its end
        if (!requested && !isPlaced() && parts.attribs.keepPlacedCamera && parts.camera.transition.inTransition) {
          beforeMove ??= Sphere3D.clone(oldBoundingSphereVisible);
        }
      }
      if (oldBoundingSphereVisible.radius === 0 && !isAnew) options.durationMs = 0;
    },
    followDepth,
    get reach() {
      return Math.max(host.getSceneRadius(), reach);
    },
    get isDepthOwn() {
      return !hasSceneDepth().isAll;
    },
    get isPlaced() {
      return isPlaced() && !(requested && !runsOn && (!options.snapshot || options.fits));
    },
    afterMove: () => {
      if (!beforeMove || parts.camera.transition.inTransition) return;
      const before = beforeMove;
      beforeMove = undefined;
      if (!requested && !isPlaced() && shouldReset(before)) requested = true;
    },
    resolve: () => {
      if (!requested) return;
      beforeMove = undefined;
      const { camera, scene, props: p } = parts;

      if (!host.isXRPresenting()) host.resetXRScale();

      const { center, radius } = scene.boundingSphereVisible;

      if (radius > 0) {
        const duration = options.durationMs ?? p.cameraResetDurationMs;
        const easing = options.easing ?? p.cameraResetEasing;
        const trajectory = options.trajectory ?? p.cameraResetTrajectory;
        adjustDistances(false);
        const focus = camera.getFocus(center, radius);
        const next = typeof options.snapshot === 'function' ? options.snapshot(scene, camera) : options.snapshot;
        const snapshot = next ? { ...focus, ...next } : focus;
        camera.setState({ ...snapshot, radiusMax: host.getSceneRadius() }, duration, {
          keyframes: options.keyframes,
          easing,
          trajectory,
          runsOn,
        });
        if (!runsOn && (!next || options.fits)) {
          fitted = camera.placements;
          over = undefined;
          const given = camera.getSettledSnapshot().radius;
          depth = { radius: given, sphere: Sphere3D.clone(scene.boundingSphereVisible), given };
          reach = 0;
        }
      }

      options.durationMs = void 0;
      options.snapshot = void 0;
      options.keyframes = void 0;
      options.easing = void 0;
      options.trajectory = void 0;
      options.fits = void 0;

      requested = false;
    },
  };
}
