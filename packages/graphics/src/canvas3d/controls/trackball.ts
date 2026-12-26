/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Herman Bergwerf <post@hbergwerf.nl>
 *
 * This code has been modified from https://github.com/mrdoob/three.js/,
 * copyright (c) 2010-2018 three.js authors. MIT License
 */

import { Quat, Vec2, Vec3, EPSILON } from '@molstar/core/math/linear-algebra';
import { Ray3D } from '@molstar/core/math/geometry/primitives/ray3d';
import { Viewport } from '../camera/util.js';
import {
  type InputObserver,
  type DragInput,
  type WheelInput,
  type PinchInput,
  ButtonsType,
  ModifiersKeys,
  type KeyCode,
  type KeyInput,
  type MoveInput,
} from '@molstar/core/util/input/input-observer';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Camera } from '../camera.js';
import { absMax, degToRad } from '@molstar/core/math/misc';
import { Binding } from '@molstar/core/util/binding';
import type { Scene } from '@molstar/graphics/gl/scene';

const B = ButtonsType;
const M = ModifiersKeys;
const Trigger = Binding.Trigger;
const Key = Binding.TriggerKey;

export const DefaultTrackballBindings = {
  dragRotate: Binding(
    [Trigger(B.Flag.Primary, M.create()), Trigger(B.Flag.Trigger)],
    'Rotate',
    'Drag using ${triggers}',
  ),
  dragRotateZ: Binding(
    [Trigger(B.Flag.Primary, M.create({ shift: true, control: true }))],
    'Rotate around z-axis (roll)',
    'Drag using ${triggers}',
  ),
  dragPan: Binding(
    [Trigger(B.Flag.Secondary, M.create()), Trigger(B.Flag.Primary, M.create({ control: true }))],
    'Pan',
    'Drag using ${triggers}',
  ),
  dragZoom: Binding.Empty,
  dragFocus: Binding([Trigger(B.Flag.Forth, M.create())], 'Focus', 'Drag using ${triggers}'),
  dragFocusZoom: Binding([Trigger(B.Flag.Auxilary, M.create())], 'Focus and zoom', 'Drag using ${triggers}'),

  scrollZoom: Binding([Trigger(B.Flag.Auxilary, M.create())], 'Zoom', 'Scroll using ${triggers}'),
  scrollFocus: Binding([Trigger(B.Flag.Auxilary, M.create({ shift: true }))], 'Clip', 'Scroll using ${triggers}'),
  scrollFocusZoom: Binding.Empty,

  keyMoveForward: Binding([Key('KeyW'), Key('GamepadUp')], 'Move forward', 'Press ${triggers}'),
  keyMoveBack: Binding([Key('KeyS'), Key('GamepadDown')], 'Move back', 'Press ${triggers}'),
  keyMoveLeft: Binding([Key('KeyA')], 'Move left', 'Press ${triggers}'),
  keyMoveRight: Binding([Key('KeyD')], 'Move right', 'Press ${triggers}'),
  keyMoveUp: Binding([Key('KeyR')], 'Move up', 'Press ${triggers}'),
  keyMoveDown: Binding([Key('KeyF')], 'Move down', 'Press ${triggers}'),
  keyRollLeft: Binding([Key('KeyQ')], 'Roll left', 'Press ${triggers}'),
  keyRollRight: Binding([Key('KeyE')], 'Roll right', 'Press ${triggers}'),
  keyPitchUp: Binding([Key('ArrowUp', M.create({ shift: true }))], 'Pitch up', 'Press ${triggers}'),
  keyPitchDown: Binding([Key('ArrowDown', M.create({ shift: true }))], 'Pitch down', 'Press ${triggers}'),
  keyYawLeft: Binding([Key('ArrowLeft', M.create({ shift: true }))], 'Yaw left', 'Press ${triggers}'),
  keyYawRight: Binding([Key('ArrowRight', M.create({ shift: true }))], 'Yaw right', 'Press ${triggers}'),

  boostMove: Binding([Key('ShiftLeft')], 'Boost move', 'Press ${triggers}'),
  enablePointerLock: Binding([Key('Space', M.create({ control: true }))], 'Enable pointer lock', 'Press ${triggers}'),
};

export const TrackballControlsParams = {
  rotateSpeed: PD.Numeric(5.0, { min: 1, max: 10, step: 1 }),
  zoomSpeed: PD.Numeric(7.0, { min: 1, max: 15, step: 1 }),
  zoomAbout: PD.Select('target', PD.arrayToOptions(['target', 'pointer'] as const), {
    description: 'What the wheel and the pinch zoom about: the camera target, or the point under the pointer',
  }),
  panSpeed: PD.Numeric(1.0, { min: 0.1, max: 5, step: 0.1 }),
  moveSpeed: PD.Numeric(0.75, { min: 0.1, max: 3, step: 0.1 }),
  boostMoveFactor: PD.Numeric(5.0, { min: 0.1, max: 10, step: 0.1 }),
  flyMode: PD.Boolean(false),

  animate: PD.MappedStatic('off', {
    off: PD.EmptyGroup(),
    spin: PD.Group(
      {
        speed: PD.Numeric(0.1, { min: -2, max: 2, step: 0.01 }, { description: 'Number of rotations per second' }),
        axis: PD.Vec3(Vec3.create(0, -1, 0), {}, { description: 'Axis of rotation in camera space' }),
      },
      { description: 'Spin the 3D scene around an axis in camera space' },
    ),
    rock: PD.Group(
      {
        speed: PD.Numeric(0.3, { min: -5, max: 5, step: 0.1 }, { description: 'Number of oscilations per second' }),
        angle: PD.Numeric(
          10,
          { min: 0, max: 90, step: 1 },
          { description: 'How many degrees to rotate in each direction.' },
        ),
        axis: PD.Vec3(Vec3.create(0, -1, 0), {}, { description: 'Axis of rotation in camera space' }),
      },
      { description: 'Rock the 3D scene around an axis in camera space' },
    ),
  }),

  staticMoving: PD.Boolean(true),
  dynamicDampingFactor: PD.Numeric(0.2, { min: 0, max: 1, step: 0.01 }),

  minDistance: PD.Numeric(0.01, {}, { isHidden: true }),
  maxDistance: PD.Numeric(1e150, {}, { isHidden: true }),

  gestureScaleFactor: PD.Numeric(1, {}, { isHidden: true }),
  maxWheelDelta: PD.Numeric(0.02, {}, { isHidden: true }),

  /**
   * minDistance = minDistanceFactor * boundingSphere.radius + minDistancePadding
   * maxDistance = max(maxDistanceFactor * boundingSphere.radius, maxDistanceMin)
   */
  autoAdjustMinMaxDistance: PD.MappedStatic(
    'on',
    {
      off: PD.EmptyGroup(),
      on: PD.Group({
        minDistanceFactor: PD.Numeric(0),
        minDistancePadding: PD.Numeric(5),
        maxDistanceFactor: PD.Numeric(10),
        maxDistanceMin: PD.Numeric(20),
      }),
    },
    { isHidden: true },
  ),
};
export type TrackballControlsProps = PD.Values<typeof TrackballControlsParams>;

export const DefaultTrackballControlsAttribs = {
  bindings: DefaultTrackballBindings,
};
export type TrackballControlsAttribs = typeof DefaultTrackballControlsAttribs;

export { TrackballControls };
interface TrackballControls {
  readonly viewport: Viewport;
  readonly isAnimating: boolean;
  readonly isMoving: boolean;

  readonly props: Readonly<TrackballControlsProps>;
  setProps: (props: Partial<TrackballControlsProps>) => void;

  readonly attribs: Readonly<TrackballControlsAttribs>;
  setAttribs: (attribs: Partial<TrackballControlsAttribs>) => void;

  start: (t: number) => void;
  update: (t: number) => void;
  reset: () => void;
  dispose: () => void;
}
namespace TrackballControls {
  export function create(
    input: InputObserver,
    camera: Camera,
    scene: Scene,
    props: Partial<TrackballControlsProps> = {},
    attribs: Partial<TrackballControlsAttribs> = {},
  ): TrackballControls {
    const p: TrackballControlsProps = {
      ...PD.getDefaultValues(TrackballControlsParams),
      ...props,
    };
    const a: TrackballControlsAttribs = {
      ...DefaultTrackballControlsAttribs,
      ...attribs,
    };
    const b = a.bindings;

    const viewport = Viewport.clone(camera.viewport);

    let disposed = false;

    const dragSub = input.drag.subscribe(onDrag);
    const interactionEndSub = input.interactionEnd.subscribe(onInteractionEnd);
    const wheelSub = input.wheel.subscribe(onWheel);
    const pinchSub = input.pinch.subscribe(onPinch);
    const keyDownSub = input.keyDown.subscribe(onKeyDown);
    const keyUpSub = input.keyUp.subscribe(onKeyUp);
    const moveSub = input.move.subscribe(onMove);
    const lockSub = input.lock.subscribe(onLock);
    const leaveSub = input.leave.subscribe(onLeave);

    let _isInteracting = false;

    // For internal use
    const lastPosition = Vec3();

    const _eye = Vec3();

    const _rotPrev = Vec2();
    const _rotCurr = Vec2();
    const _rotLastAxis = Vec3();
    let _rotLastAngle = 0;

    const _rollPrev = Vec2();
    const _rollCurr = Vec2();
    let _rollLastAngle = 0;

    let _pitchLastAngle = 0;
    let _yawLastAngle = 0;

    const _zoomStart = Vec2();
    const _zoomEnd = Vec2();
    /** What is left of the pinches' zoom, as the logarithm of a factor of the distance */
    let _pinchLeft = 0;
    /** window coordinates (top-left origin, y down) of the last wheel or pinch zoom, for `zoomAbout: 'pointer'` */
    const _zoomPointer = Vec2();
    let _hasZoomPointer = false;

    const _focusStart = Vec2();
    const _focusEnd = Vec2();

    const _panStart = Vec2();
    const _panEnd = Vec2();

    // Initial values for reseting
    const target0 = Vec3.clone(camera.target);
    const position0 = Vec3.clone(camera.position);
    const up0 = Vec3.clone(camera.up);

    // a point read in the unit of `viewport` (drawing buffer px): the element's CSS px times the input's pixel ratio, so a
    // drag's last point and its next are of one unit across a pixel ratio changed under it (`controls.md` §1)
    const mouseOnScreenVec2 = Vec2();
    /** `x`, `y` in the element's CSS px */
    function getMouseOnScreen(x: number, y: number) {
      const pr = input.pixelRatio;
      return Vec2.set(
        mouseOnScreenVec2,
        (x * pr - viewport.x) / viewport.width,
        (y * pr - viewport.y) / viewport.height,
      );
    }

    const mouseOnCircleVec2 = Vec2();
    /** `x`, `y` in the element's CSS px */
    function getMouseOnCircle(x: number, y: number) {
      const pr = input.pixelRatio;
      return Vec2.set(
        mouseOnCircleVec2,
        (x * pr - viewport.width * 0.5 - viewport.x) / (viewport.width * 0.5),
        (viewport.height + 2 * (viewport.y - y * pr)) / viewport.width, // viewport.width intentional
      );
    }

    function getRotateFactor() {
      const aspectRatio = input.width / input.height || 1;
      return p.rotateSpeed * aspectRatio;
    }

    const rotAxis = Vec3();
    const rotQuat = Quat();
    const rotEyeDir = Vec3();
    const rotObjUpDir = Vec3();
    const rotObjSideDir = Vec3();
    const rotMoveDir = Vec3();

    // `dynamicDampingFactor` decays/lags inertia per-call; without normalizing by elapsed
    // time, slower frame rates (e.g. very large scenes) decay far slower in wall-clock
    // time, so residual camera motion
    const REFERENCE_DT = 1000 / 60;
    /** raises a factor tuned for one `REFERENCE_DT` step to the equivalent for `deltaT` */
    function timeNormalized(perFrameFactor: number, deltaT: number) {
      return Math.pow(perFrameFactor, deltaT / REFERENCE_DT);
    }
    function dampingFactor(deltaT: number) {
      return timeNormalized(Math.sqrt(1.0 - p.dynamicDampingFactor), deltaT);
    }
    /** fraction of the remaining `target - current` gap to cover over `deltaT` */
    function lagFactor(deltaT: number) {
      return 1 - timeNormalized(1 - p.dynamicDampingFactor, deltaT);
    }

    // Below these magnitudes, residual inertia/lag is imperceptible. Without a cutoff,
    // the exponential decay/approach never reaches exactly zero, so the camera keeps
    // getting nudged by unnoticeable amounts, forcing needless re-renders for a while
    // after interaction stops.
    const MIN_DAMPING_ANGLE = 1e-5; // radians
    const MIN_DAMPING_DELTA = 1e-5; // screen-space (mouseOnScreen) fraction
    const MIN_DAMPING_DELTA_SQ = MIN_DAMPING_DELTA * MIN_DAMPING_DELTA;

    function rotateCamera(deltaT: number) {
      const dx = _rotCurr[0] - _rotPrev[0];
      const dy = _rotCurr[1] - _rotPrev[1];
      Vec3.set(rotMoveDir, dx, dy, 0);

      const angle = Vec3.magnitude(rotMoveDir) * getRotateFactor();

      if (angle) {
        Vec3.sub(_eye, camera.position, camera.target);

        Vec3.normalize(rotEyeDir, _eye);
        Vec3.normalize(rotObjUpDir, camera.up);
        Vec3.normalize(rotObjSideDir, Vec3.cross(rotObjSideDir, rotObjUpDir, rotEyeDir));

        Vec3.setMagnitude(rotObjUpDir, rotObjUpDir, dy);
        Vec3.setMagnitude(rotObjSideDir, rotObjSideDir, dx);

        Vec3.add(rotMoveDir, rotObjUpDir, rotObjSideDir);
        Vec3.normalize(rotAxis, Vec3.cross(rotAxis, rotMoveDir, _eye));
        Quat.setAxisAngle(rotQuat, rotAxis, angle);

        Vec3.transformQuat(_eye, _eye, rotQuat);
        Vec3.transformQuat(camera.up, camera.up, rotQuat);

        Vec3.copy(_rotLastAxis, rotAxis);
        _rotLastAngle = angle;
      } else if (!p.staticMoving && _rotLastAngle) {
        _rotLastAngle *= dampingFactor(deltaT);
        if (Math.abs(_rotLastAngle) < MIN_DAMPING_ANGLE) {
          _rotLastAngle = 0;
        } else {
          Vec3.sub(_eye, camera.position, camera.target);
          Quat.setAxisAngle(rotQuat, _rotLastAxis, _rotLastAngle);

          Vec3.transformQuat(_eye, _eye, rotQuat);
          Vec3.transformQuat(camera.up, camera.up, rotQuat);
        }
      }

      Vec2.copy(_rotPrev, _rotCurr);
    }

    const rollQuat = Quat();
    const rollDir = Vec3();

    function rollCamera(deltaT: number) {
      const k = (keyState.rollRight - keyState.rollLeft) / 45;
      const dx = (_rollCurr[0] - _rollPrev[0]) * -Math.sign(_rollCurr[1]);
      const dy = (_rollCurr[1] - _rollPrev[1]) * -Math.sign(_rollCurr[0]);
      const angle = -p.rotateSpeed * (-dx + dy) + k;

      if (angle) {
        Vec3.normalize(rollDir, _eye);
        Quat.setAxisAngle(rollQuat, rollDir, angle);
        Vec3.transformQuat(camera.up, camera.up, rollQuat);
        _rollLastAngle = angle;
      } else if (!p.staticMoving && _rollLastAngle) {
        _rollLastAngle *= dampingFactor(deltaT);
        if (Math.abs(_rollLastAngle) < MIN_DAMPING_ANGLE) {
          _rollLastAngle = 0;
        } else {
          Vec3.normalize(rollDir, _eye);
          Quat.setAxisAngle(rollQuat, rollDir, _rollLastAngle);
          Vec3.transformQuat(camera.up, camera.up, rollQuat);
        }
      }

      Vec2.copy(_rollPrev, _rollCurr);
    }

    const pitchQuat = Quat();
    const pitchDir = Vec3();

    function pitchCamera(deltaT: number) {
      const m = (keyState.pitchUp - keyState.pitchDown) / (p.flyMode ? 360 : 90);
      const angle = -p.rotateSpeed * m;

      if (angle) {
        Vec3.cross(pitchDir, _eye, camera.up);
        Vec3.normalize(pitchDir, pitchDir);
        Quat.setAxisAngle(pitchQuat, pitchDir, angle);
        Vec3.transformQuat(_eye, _eye, pitchQuat);
        Vec3.transformQuat(camera.up, camera.up, pitchQuat);
        _pitchLastAngle = angle;
      } else if (!p.staticMoving && _pitchLastAngle) {
        _pitchLastAngle *= dampingFactor(deltaT);
        if (Math.abs(_pitchLastAngle) < MIN_DAMPING_ANGLE) {
          _pitchLastAngle = 0;
        } else {
          Vec3.cross(pitchDir, _eye, camera.up);
          Vec3.normalize(pitchDir, pitchDir);
          Quat.setAxisAngle(pitchQuat, pitchDir, _pitchLastAngle);
          Vec3.transformQuat(_eye, _eye, pitchQuat);
          Vec3.transformQuat(camera.up, camera.up, pitchQuat);
        }
      }
    }

    const yawQuat = Quat();
    const yawDir = Vec3();

    function yawCamera(deltaT: number) {
      const m = (keyState.yawRight - keyState.yawLeft) / (p.flyMode ? 360 : 90);
      const angle = -p.rotateSpeed * m;

      if (angle) {
        Vec3.normalize(yawDir, camera.up);
        Quat.setAxisAngle(yawQuat, yawDir, angle);
        Vec3.transformQuat(_eye, _eye, yawQuat);
        Vec3.transformQuat(camera.up, camera.up, yawQuat);
        _yawLastAngle = angle;
      } else if (!p.staticMoving && _yawLastAngle) {
        _yawLastAngle *= dampingFactor(deltaT);
        if (Math.abs(_yawLastAngle) < MIN_DAMPING_ANGLE) {
          _yawLastAngle = 0;
        } else {
          Vec3.normalize(yawDir, camera.up);
          Quat.setAxisAngle(yawQuat, yawDir, _yawLastAngle);
          Vec3.transformQuat(_eye, _eye, yawQuat);
          Vec3.transformQuat(camera.up, camera.up, yawQuat);
        }
      }
    }

    function zoomCamera(deltaT: number) {
      if (!p.staticMoving && Math.abs(_zoomEnd[1] - _zoomStart[1]) < MIN_DAMPING_DELTA) {
        Vec2.copy(_zoomStart, _zoomEnd);
        return;
      }

      const factor = 1.0 + (_zoomEnd[1] - _zoomStart[1]) * p.zoomSpeed;
      if (factor !== 1.0 && factor > 0.0) zoomBy(factor);

      if (p.staticMoving) {
        Vec2.copy(_zoomStart, _zoomEnd);
      } else {
        _zoomStart[1] += (_zoomEnd[1] - _zoomStart[1]) * lagFactor(deltaT);
      }
    }

    /**
     * The pinches' zoom (controls.md §2): each frame takes its part of what is left, so the parts multiply to the fingers'
     * ratio however many frames there are
     */
    function pinchCamera(deltaT: number) {
      if (_pinchLeft === 0) return;
      const all = p.staticMoving || Math.abs(_pinchLeft) < MIN_DAMPING_DELTA;
      const part = all ? _pinchLeft : _pinchLeft * lagFactor(deltaT);
      _pinchLeft -= part;
      zoomBy(Math.exp(part));
    }

    function zoomBy(factor: number) {
      if (p.zoomAbout === 'pointer' && _hasZoomPointer) zoomAboutPointer(factor);
      else Vec3.scale(_eye, _eye, factor);
    }

    const zoomRay = Ray3D();
    const zoomNormal = Vec3();
    const zoomPoint = Vec3();
    const zoomOffset = Vec3();

    /**
     * Scales the view about the point P where the pointer's ray meets the plane through the target facing the camera:
     * the eye's distance and the target's offset from P by the same factor, so P stays under the pointer
     * (controls.md §2). The factor is clamped to the distances `checkDistances` keeps, so a clamp does not move P.
     */
    function zoomAboutPointer(factor: number) {
      const distance = Vec3.magnitude(_eye);
      if (distance === 0) return;
      const maxDistance = Math.min(Math.max(camera.state.radiusMax * 1000, 0.01), p.maxDistance);
      const clamped = Math.min(Math.max(distance * factor, p.minDistance), maxDistance);
      const f = clamped / distance;

      camera.getRay(zoomRay, _zoomPointer[0], _zoomPointer[1]);
      Vec3.normalize(zoomNormal, _eye);
      const denom = Vec3.dot(zoomRay.direction, zoomNormal);
      if (Math.abs(denom) > EPSILON) {
        const t = Vec3.dot(Vec3.sub(zoomOffset, camera.target, zoomRay.origin), zoomNormal) / denom;
        Vec3.scaleAndAdd(zoomPoint, zoomRay.origin, zoomRay.direction, t);
        // target' = P + (target - P) * f
        Vec3.sub(zoomOffset, camera.target, zoomPoint);
        Vec3.scaleAndAdd(camera.target, zoomPoint, zoomOffset, f);
      }
      Vec3.scale(_eye, _eye, f);
    }

    function focusCamera(deltaT: number) {
      if (!p.staticMoving && Math.abs(_focusEnd[1] - _focusStart[1]) < MIN_DAMPING_DELTA) {
        Vec2.copy(_focusStart, _focusEnd);
        return;
      }

      const factor = (_focusEnd[1] - _focusStart[1]) * p.zoomSpeed;
      if (factor !== 0.0) {
        const radius = Math.max(1, camera.state.radius + camera.state.radius * factor);
        camera.setState({ radius });
      }

      if (p.staticMoving) {
        Vec2.copy(_focusStart, _focusEnd);
      } else {
        _focusStart[1] += (_focusEnd[1] - _focusStart[1]) * lagFactor(deltaT);
      }
    }

    const panMouseChange = Vec2();
    const panObjUp = Vec3();
    const panOffset = Vec3();

    function panCamera(deltaT: number) {
      Vec2.sub(panMouseChange, Vec2.copy(panMouseChange, _panEnd), _panStart);

      if (!p.staticMoving && Vec2.squaredMagnitude(panMouseChange) < MIN_DAMPING_DELTA_SQ) {
        Vec2.copy(_panStart, _panEnd);
        return;
      }

      if (Vec2.squaredMagnitude(panMouseChange)) {
        const factor = p.panSpeed;
        // the frame the field of view spans (`controls.viewport`), not just its drawn part
        panMouseChange[0] *= (1 / camera.zoom) * viewport.width * factor;
        panMouseChange[1] *= (1 / camera.zoom) * viewport.height * factor;

        Vec3.cross(panOffset, Vec3.copy(panOffset, _eye), camera.up);
        Vec3.setMagnitude(panOffset, panOffset, panMouseChange[0]);

        Vec3.setMagnitude(panObjUp, camera.up, panMouseChange[1]);
        Vec3.add(panOffset, panOffset, panObjUp);

        Vec3.add(camera.position, camera.position, panOffset);
        Vec3.add(camera.target, camera.target, panOffset);

        if (p.staticMoving) {
          Vec2.copy(_panStart, _panEnd);
        } else {
          Vec2.sub(panMouseChange, _panEnd, _panStart);
          Vec2.scale(panMouseChange, panMouseChange, lagFactor(deltaT));
          Vec2.add(_panStart, _panStart, panMouseChange);
        }
      }
    }

    const keyState = {
      moveUp: 0,
      moveDown: 0,
      moveLeft: 0,
      moveRight: 0,
      moveForward: 0,
      moveBack: 0,
      pitchUp: 0,
      pitchDown: 0,
      yawLeft: 0,
      yawRight: 0,
      rollLeft: 0,
      rollRight: 0,
      boostMove: 0,
    };

    const moveDir = Vec3();
    const moveEye = Vec3();

    function moveCamera(deltaT: number) {
      Vec3.sub(moveEye, camera.position, camera.target);
      const minDistance = Math.max(camera.state.minNear, p.minDistance);
      Vec3.setMagnitude(moveEye, moveEye, minDistance);

      const moveTarget = p.flyMode || input.pointerLock;
      const moveSpeed = deltaT * (60 / 1000) * p.moveSpeed * (keyState.boostMove === 1 ? p.boostMoveFactor : 1);

      if (keyState.moveForward === 1) {
        const cameraDistance = Vec3.distance(camera.position, scene.boundingSphereVisible.center);
        if (cameraDistance < scene.boundingSphereVisible.radius && moveTarget) {
          Vec3.normalize(moveDir, moveEye);
          Vec3.scaleAndSub(camera.position, camera.position, moveDir, moveSpeed);
        } else {
          Vec3.sub(moveDir, camera.position, camera.target);
          Vec3.scale(moveDir, moveDir, 1 - moveSpeed / 100);
          Vec3.add(camera.position, camera.target, moveDir);
        }
        if (moveTarget) {
          Vec3.sub(camera.target, camera.position, moveEye);
        }
      }

      if (keyState.moveBack === 1) {
        const cameraDistance = Vec3.distance(camera.position, scene.boundingSphereVisible.center);
        if (cameraDistance < scene.boundingSphereVisible.radius && moveTarget) {
          Vec3.normalize(moveDir, moveEye);
          Vec3.scaleAndAdd(camera.position, camera.position, moveDir, moveSpeed);
        } else {
          Vec3.sub(moveDir, camera.position, camera.target);
          Vec3.scale(moveDir, moveDir, 1 + moveSpeed / 100);
          Vec3.add(camera.position, camera.target, moveDir);
        }
        if (moveTarget) {
          Vec3.sub(camera.target, camera.position, moveEye);
        }
      }

      if (keyState.moveLeft === 1) {
        Vec3.cross(moveDir, moveEye, camera.up);
        Vec3.normalize(moveDir, moveDir);
        if (moveTarget) {
          Vec3.scaleAndAdd(camera.position, camera.position, moveDir, moveSpeed);
          Vec3.sub(camera.target, camera.position, moveEye);
        } else {
          Vec3.scaleAndSub(camera.position, camera.position, moveDir, moveSpeed);
          Vec3.sub(camera.target, camera.position, _eye);
        }
      }

      if (keyState.moveRight === 1) {
        Vec3.cross(moveDir, moveEye, camera.up);
        Vec3.normalize(moveDir, moveDir);
        if (moveTarget) {
          Vec3.scaleAndSub(camera.position, camera.position, moveDir, moveSpeed);
          Vec3.sub(camera.target, camera.position, moveEye);
        } else {
          Vec3.scaleAndAdd(camera.position, camera.position, moveDir, moveSpeed);
          Vec3.sub(camera.target, camera.position, _eye);
        }
      }

      if (keyState.moveUp === 1) {
        Vec3.normalize(moveDir, camera.up);
        if (moveTarget) {
          Vec3.scaleAndAdd(camera.position, camera.position, moveDir, moveSpeed);
          Vec3.sub(camera.target, camera.position, moveEye);
        } else {
          Vec3.scaleAndSub(camera.position, camera.position, moveDir, moveSpeed);
          Vec3.sub(camera.target, camera.position, _eye);
        }
      }

      if (keyState.moveDown === 1) {
        Vec3.normalize(moveDir, camera.up);
        if (moveTarget) {
          Vec3.scaleAndSub(camera.position, camera.position, moveDir, moveSpeed);
          Vec3.sub(camera.target, camera.position, moveEye);
        } else {
          Vec3.scaleAndAdd(camera.position, camera.position, moveDir, moveSpeed);
          Vec3.sub(camera.target, camera.position, _eye);
        }
      }

      if (moveTarget) {
        const cameraDistance = Vec3.distance(camera.position, scene.boundingSphereVisible.center);
        camera.setState({ minFar: cameraDistance + scene.boundingSphereVisible.radius });
      }
    }

    /**
     * Ensure the distance between object and target is within the min/max distance
     * and not too large compared to `camera.state.radiusMax`
     */
    function checkDistances() {
      const maxDistance = Math.min(Math.max(camera.state.radiusMax * 1000, 0.01), p.maxDistance);
      if (Vec3.squaredMagnitude(_eye) > maxDistance * maxDistance) {
        Vec3.setMagnitude(_eye, _eye, maxDistance);
        Vec3.add(camera.position, camera.target, _eye);
        Vec2.copy(_zoomStart, _zoomEnd);
        _pinchLeft = 0;
        Vec2.copy(_focusStart, _focusEnd);
      }

      if (Vec3.squaredMagnitude(_eye) < p.minDistance * p.minDistance) {
        Vec3.setMagnitude(_eye, _eye, p.minDistance);
        Vec3.add(camera.position, camera.target, _eye);
        Vec2.copy(_zoomStart, _zoomEnd);
        _pinchLeft = 0;
        Vec2.copy(_focusStart, _focusEnd);
      }
    }

    function outsideViewport(x: number, y: number) {
      x *= input.pixelRatio;
      y *= input.pixelRatio;
      return x > viewport.x + viewport.width || y > viewport.y + viewport.height || x < viewport.x || y < viewport.y;
    }

    let lastUpdated = -1;
    /** Update the object's position, direction and up vectors */
    function update(t: number) {
      if (lastUpdated === t) return;

      const deltaT = t - lastUpdated;
      if (lastUpdated > 0) {
        if (p.animate.name === 'spin') spin(deltaT);
        else if (p.animate.name === 'rock') rock(deltaT);
      }

      Vec3.sub(_eye, camera.position, camera.target);

      rotateCamera(deltaT);
      rollCamera(deltaT);
      pitchCamera(deltaT);
      yawCamera(deltaT);
      zoomCamera(deltaT);
      pinchCamera(deltaT);
      focusCamera(deltaT);
      panCamera(deltaT);

      Vec3.add(camera.position, camera.target, _eye);
      checkDistances();

      if (lastUpdated > 0) {
        // clamp the maximum step size at 15 frames to avoid too big jumps
        // TODO: make this a parameter?
        moveCamera(Math.min(deltaT, (15 * 1000) / 60));
      }

      Vec3.sub(_eye, camera.position, camera.target);
      checkDistances();

      if (Vec3.squaredDistance(lastPosition, camera.position) > EPSILON) {
        Vec3.copy(lastPosition, camera.position);
      }

      lastUpdated = t;
    }

    /** Reset object's vectors and the target vector to their initial values */
    function reset() {
      Vec3.copy(camera.target, target0);
      Vec3.copy(camera.position, position0);
      Vec3.copy(camera.up, up0);

      Vec3.sub(_eye, camera.position, camera.target);
      Vec3.copy(lastPosition, camera.position);
    }

    // listeners

    function onDrag({ x, y, dx, dy, buttons, modifiers, isStart, useDelta }: DragInput) {
      const isOutside = !useDelta && outsideViewport(x, y);

      if (isStart && isOutside) return;
      if (!isStart && !_isInteracting) return;

      _isInteracting = true;
      resetRock(); // start rocking from the center after interactions

      const dragRotate = Binding.match(b.dragRotate, buttons, modifiers);
      const dragRotateZ = Binding.match(b.dragRotateZ, buttons, modifiers);
      const dragPan = Binding.match(b.dragPan, buttons, modifiers);
      const dragZoom = Binding.match(b.dragZoom, buttons, modifiers);
      const dragFocus = Binding.match(b.dragFocus, buttons, modifiers);
      const dragFocusZoom = Binding.match(b.dragFocusZoom, buttons, modifiers);

      if (useDelta && dragRotate) {
        Vec2.copy(_rotPrev, getMouseOnCircle(x - dx, y - dy));
      }

      getMouseOnCircle(x, y);
      getMouseOnScreen(x, y);

      const pr = input.pixelRatio;
      const vx = (x * pr - viewport.width / 2 - viewport.x) / viewport.width;
      const vy = (y * pr - viewport.height / 2 - viewport.y) / viewport.height;

      if (isStart) {
        if (dragRotate) {
          Vec2.copy(_rotCurr, mouseOnCircleVec2);
          Vec2.copy(_rotPrev, _rotCurr);
        }
        if (dragRotateZ) {
          Vec2.set(_rollCurr, vx, vy);
          Vec2.copy(_rollPrev, _rollCurr);
        }
        if (dragZoom || dragFocusZoom) {
          Vec2.copy(_zoomStart, mouseOnScreenVec2);
          Vec2.copy(_zoomEnd, _zoomStart);
          _hasZoomPointer = false; // a drag zooms about the target
        }
        if (dragFocus) {
          Vec2.copy(_focusStart, mouseOnScreenVec2);
          Vec2.copy(_focusEnd, _focusStart);
        }
        if (dragPan) {
          Vec2.copy(_panStart, mouseOnScreenVec2);
          Vec2.copy(_panEnd, _panStart);
        }
      }

      if (dragRotate) Vec2.copy(_rotCurr, mouseOnCircleVec2);
      if (dragRotateZ) Vec2.set(_rollCurr, vx, vy);
      if (dragZoom || dragFocusZoom) Vec2.copy(_zoomEnd, mouseOnScreenVec2);
      if (dragFocus) Vec2.copy(_focusEnd, mouseOnScreenVec2);
      if (dragFocusZoom) {
        const dist = Vec3.distance(camera.state.position, camera.state.target);
        camera.setState({ radius: dist / 5 });
      }
      if (dragPan) Vec2.copy(_panEnd, mouseOnScreenVec2);
      if (!isStart && (dragRotate || dragRotateZ || dragPan || dragZoom || dragFocus || dragFocusZoom)) camera.placed();
    }

    function onInteractionEnd() {
      _isInteracting = false;
    }

    /** `x`, `y` in the element's CSS pixels, as the input observer gives them */
    function setZoomPointer(x: number, y: number) {
      Vec2.set(_zoomPointer, x * input.pixelRatio, y * input.pixelRatio);
      _hasZoomPointer = true;
    }

    function onWheel({ x, y, spinX, spinY, dz, buttons, modifiers }: WheelInput) {
      if (outsideViewport(x, y)) return;

      let delta = absMax(spinX * 0.075, spinY * 0.075, dz * 0.0001);
      if (delta < -p.maxWheelDelta) delta = -p.maxWheelDelta;
      else if (delta > p.maxWheelDelta) delta = p.maxWheelDelta;

      if (Binding.match(b.scrollZoom, buttons, modifiers)) {
        _zoomEnd[1] += delta;
        setZoomPointer(x, y);
        camera.placed();
      }
      if (Binding.match(b.scrollFocus, buttons, modifiers)) {
        _focusEnd[1] += delta;
        camera.placed();
      }
    }

    function onPinch({
      isStart,
      startX,
      startY,
      centerX,
      centerY,
      fraction,
      fractionDelta,
      buttons,
      modifiers,
    }: PinchInput) {
      if (outsideViewport(startX, startY)) return;

      const pan = Binding.match(b.dragPan, buttons, modifiers);
      const zoom = Binding.match(b.scrollZoom, buttons, modifiers);
      _isInteracting = pan || zoom;
      if (_isInteracting && !isStart) camera.placed();

      if (pan) {
        getMouseOnScreen(centerX, centerY);
        if (isStart) {
          Vec2.copy(_panStart, mouseOnScreenVec2);
          Vec2.copy(_panEnd, _panStart);
        } else {
          Vec2.copy(_panEnd, mouseOnScreenVec2);
        }
      }
      if (zoom) {
        // the fingers' distance last over now
        const ratio = fraction / (fraction - fractionDelta);
        if (ratio > 0 && Number.isFinite(ratio)) _pinchLeft += p.gestureScaleFactor * Math.log(ratio);
        setZoomPointer(centerX, centerY);
      }
    }

    function onMove({ movementX, movementY }: MoveInput) {
      if (!input.pointerLock || movementX === undefined || movementY === undefined) return;

      // the frame's centre in the element's CSS px
      const pr = input.pixelRatio;
      const cx = (viewport.x + viewport.width * 0.5) / pr;
      const cy = (viewport.y + viewport.height * 0.5) / pr;

      Vec2.copy(_rotPrev, getMouseOnCircle(cx, cy));
      Vec2.copy(_rotCurr, getMouseOnCircle(movementX + cx, movementY + cy));
      camera.placed();
    }

    /** a key that moves the camera is down */
    function moving() {
      return (
        keyState.moveForward === 1 ||
        keyState.moveBack === 1 ||
        keyState.moveLeft === 1 ||
        keyState.moveRight === 1 ||
        keyState.moveUp === 1 ||
        keyState.moveDown === 1 ||
        keyState.rollLeft === 1 ||
        keyState.rollRight === 1 ||
        keyState.pitchUp === 1 ||
        keyState.pitchDown === 1 ||
        keyState.yawLeft === 1 ||
        keyState.yawRight === 1
      );
    }

    function onKeyDown({ modifiers, code, key, x, y, preventDefault }: KeyInput) {
      if (outsideViewport(x, y)) return;

      // the camera's: the page does not scroll by it as well
      if (code.startsWith('Page') && Object.values(b).some((x) => Binding.matchKey(x, code, modifiers, key)))
        preventDefault();

      if (Binding.matchKey(b.keyMoveForward, code, modifiers, key)) {
        keyState.moveForward = 1;
      } else if (Binding.matchKey(b.keyMoveBack, code, modifiers, key)) {
        keyState.moveBack = 1;
      } else if (Binding.matchKey(b.keyMoveLeft, code, modifiers, key)) {
        keyState.moveLeft = 1;
      } else if (Binding.matchKey(b.keyMoveRight, code, modifiers, key)) {
        keyState.moveRight = 1;
      } else if (Binding.matchKey(b.keyMoveUp, code, modifiers, key)) {
        keyState.moveUp = 1;
      } else if (Binding.matchKey(b.keyMoveDown, code, modifiers, key)) {
        keyState.moveDown = 1;
      } else if (Binding.matchKey(b.keyRollLeft, code, modifiers, key)) {
        keyState.rollLeft = 1;
      } else if (Binding.matchKey(b.keyRollRight, code, modifiers, key)) {
        keyState.rollRight = 1;
      } else if (Binding.matchKey(b.keyPitchUp, code, modifiers, key)) {
        keyState.pitchUp = 1;
      } else if (Binding.matchKey(b.keyPitchDown, code, modifiers, key)) {
        keyState.pitchDown = 1;
      } else if (Binding.matchKey(b.keyYawLeft, code, modifiers, key)) {
        keyState.yawLeft = 1;
      } else if (Binding.matchKey(b.keyYawRight, code, modifiers, key)) {
        keyState.yawRight = 1;
      }
      if (moving()) camera.placed();

      if (Binding.matchKey(b.boostMove, code, modifiers, key)) {
        keyState.boostMove = 1;
      }

      if (Binding.matchKey(b.enablePointerLock, code, modifiers, key)) {
        input.requestPointerLock(viewport);
      }
    }

    function onKeyUp({ modifiers, code, key, x, y }: KeyInput) {
      if (outsideViewport(x, y)) return;

      let isModifierCode = false;
      // a key let go stops its move whatever is held by then
      const released = (binding: Binding, code: KeyCode) =>
        isModifierCode
          ? Binding.matchKey(binding, code, modifiers, key)
          : binding.triggers.some((t) => Binding.Trigger.matchKey({ code: t.code }, code, modifiers, key));

      if (code.startsWith('Alt')) {
        isModifierCode = true;
        modifiers.alt = true;
      } else if (code.startsWith('Shift')) {
        isModifierCode = true;
        modifiers.shift = true;
      } else if (code.startsWith('Control')) {
        isModifierCode = true;
        modifiers.control = true;
      } else if (code.startsWith('Meta')) {
        isModifierCode = true;
        modifiers.meta = true;
      }

      const codes = [];

      if (isModifierCode) {
        if (keyState.moveForward) codes.push(b.keyMoveForward.triggers[0]?.code || '');
        if (keyState.moveBack) codes.push(b.keyMoveBack.triggers[0]?.code || '');
        if (keyState.moveLeft) codes.push(b.keyMoveLeft.triggers[0]?.code || '');
        if (keyState.moveRight) codes.push(b.keyMoveRight.triggers[0]?.code || '');
        if (keyState.moveUp) codes.push(b.keyMoveUp.triggers[0]?.code || '');
        if (keyState.moveDown) codes.push(b.keyMoveDown.triggers[0]?.code || '');
        if (keyState.rollLeft) codes.push(b.keyRollLeft.triggers[0]?.code || '');
        if (keyState.rollRight) codes.push(b.keyRollRight.triggers[0]?.code || '');
        if (keyState.pitchUp) codes.push(b.keyPitchUp.triggers[0]?.code || '');
        if (keyState.pitchDown) codes.push(b.keyPitchDown.triggers[0]?.code || '');
        if (keyState.yawLeft) codes.push(b.keyYawLeft.triggers[0]?.code || '');
        if (keyState.yawRight) codes.push(b.keyYawRight.triggers[0]?.code || '');
      } else {
        codes.push(code);
      }

      for (const code of codes) {
        if (released(b.keyMoveForward, code)) {
          keyState.moveForward = 0;
        }
        if (released(b.keyMoveBack, code)) {
          keyState.moveBack = 0;
        }
        if (released(b.keyMoveLeft, code)) {
          keyState.moveLeft = 0;
        }
        if (released(b.keyMoveRight, code)) {
          keyState.moveRight = 0;
        }
        if (released(b.keyMoveUp, code)) {
          keyState.moveUp = 0;
        }
        if (released(b.keyMoveDown, code)) {
          keyState.moveDown = 0;
        }
        if (released(b.keyRollLeft, code)) {
          keyState.rollLeft = 0;
        }
        if (released(b.keyRollRight, code)) {
          keyState.rollRight = 0;
        }
        if (released(b.keyPitchUp, code)) {
          keyState.pitchUp = 0;
        }
        if (released(b.keyPitchDown, code)) {
          keyState.pitchDown = 0;
        }
        if (released(b.keyYawLeft, code)) {
          keyState.yawLeft = 0;
        }
        if (released(b.keyYawRight, code)) {
          keyState.yawRight = 0;
        }
      }

      if (released(b.boostMove, code)) {
        keyState.boostMove = 0;
      }
    }

    function initCameraMove() {
      Vec3.sub(moveEye, camera.position, camera.target);
      const minDistance = Math.max(camera.state.minNear, p.minDistance);
      Vec3.setMagnitude(moveEye, moveEye, minDistance);
      Vec3.sub(camera.target, camera.position, moveEye);

      const cameraDistance = Vec3.distance(camera.position, scene.boundingSphereVisible.center);
      camera.setState({ minFar: cameraDistance + scene.boundingSphereVisible.radius });
    }

    function resetCameraMove() {
      const { center, radius } = scene.boundingSphereVisible;
      const cameraDistance = Vec3.distance(camera.position, center);
      if (cameraDistance > radius) {
        const focus = camera.getFocus(center, radius);
        camera.setState({ ...focus, minFar: 0 });
      } else {
        camera.setState({
          minFar: 0,
          radius: scene.boundingSphereVisible.radius,
        });
      }
    }

    function onLock(isLocked: boolean) {
      if (isLocked) {
        initCameraMove();
      } else {
        resetCameraMove();
      }
    }

    function unsetKeyState() {
      keyState.moveForward = 0;
      keyState.moveBack = 0;
      keyState.moveLeft = 0;
      keyState.moveRight = 0;
      keyState.moveUp = 0;
      keyState.moveDown = 0;
      keyState.rollLeft = 0;
      keyState.rollRight = 0;
      keyState.pitchUp = 0;
      keyState.pitchDown = 0;
      keyState.yawLeft = 0;
      keyState.yawRight = 0;
      keyState.boostMove = 0;
    }

    function onLeave() {
      unsetKeyState();
    }

    function dispose() {
      if (disposed) return;
      disposed = true;

      dragSub.unsubscribe();
      wheelSub.unsubscribe();
      pinchSub.unsubscribe();
      interactionEndSub.unsubscribe();
      keyDownSub.unsubscribe();
      keyUpSub.unsubscribe();
      moveSub.unsubscribe();
      lockSub.unsubscribe();
      leaveSub.unsubscribe();
    }

    const _animateQuat = Quat();
    const _animateAxis = Vec3();
    const _animateUp = Vec3();
    const _animateSide = Vec3();
    const _animateDir = Vec3();
    function spin(deltaT: number) {
      if (p.animate.name !== 'spin' || p.animate.params.speed === 0 || _isInteracting) return;

      const radPerMs = (2 * Math.PI * p.animate.params.speed) / 1000;
      const angle = deltaT * radPerMs;

      // Transform axis from camera space to world space
      Vec3.sub(_eye, camera.position, camera.target);
      Vec3.normalize(_animateDir, _eye); // Z-axis (view direction)
      Vec3.normalize(_animateUp, camera.up); // Y-axis (up)
      Vec3.cross(_animateSide, _animateUp, _animateDir); // X-axis (right)
      Vec3.normalize(_animateSide, _animateSide);

      const axis = p.animate.params.axis;
      Vec3.set(
        _animateAxis,
        axis[0] * _animateSide[0] + axis[1] * _animateUp[0] + axis[2] * _animateDir[0],
        axis[0] * _animateSide[1] + axis[1] * _animateUp[1] + axis[2] * _animateDir[1],
        axis[0] * _animateSide[2] + axis[1] * _animateUp[2] + axis[2] * _animateDir[2],
      );
      Vec3.normalize(_animateAxis, _animateAxis);

      Quat.setAxisAngle(_animateQuat, _animateAxis, angle);
      Vec3.transformQuat(_eye, _eye, _animateQuat);
      Vec3.transformQuat(camera.up, camera.up, _animateQuat);
      Vec3.add(camera.position, camera.target, _eye);
    }

    let _rockPhase = 0;
    function rock(deltaT: number) {
      if (p.animate.name !== 'rock' || p.animate.params.speed === 0 || _isInteracting) return;

      const dt = (deltaT / 1000) * p.animate.params.speed;
      const maxAngle = degToRad(p.animate.params.angle);
      const angleA = Math.sin(_rockPhase * Math.PI * 2) * maxAngle;
      const angleB = Math.sin((_rockPhase + dt) * Math.PI * 2) * maxAngle;
      const angle = angleB - angleA;

      // Transform axis from camera space to world space
      Vec3.sub(_eye, camera.position, camera.target);
      Vec3.normalize(_animateDir, _eye); // Z-axis (view direction)
      Vec3.normalize(_animateUp, camera.up); // Y-axis (up)
      Vec3.cross(_animateSide, _animateUp, _animateDir); // X-axis (right)
      Vec3.normalize(_animateSide, _animateSide);

      const axis = p.animate.params.axis;
      Vec3.set(
        _animateAxis,
        axis[0] * _animateSide[0] + axis[1] * _animateUp[0] + axis[2] * _animateDir[0],
        axis[0] * _animateSide[1] + axis[1] * _animateUp[1] + axis[2] * _animateDir[1],
        axis[0] * _animateSide[2] + axis[1] * _animateUp[2] + axis[2] * _animateDir[2],
      );
      Vec3.normalize(_animateAxis, _animateAxis);

      Quat.setAxisAngle(_animateQuat, _animateAxis, angle);
      Vec3.transformQuat(_eye, _eye, _animateQuat);
      Vec3.transformQuat(camera.up, camera.up, _animateQuat);
      Vec3.add(camera.position, camera.target, _eye);

      _rockPhase += dt;
      if (_rockPhase >= 1) {
        _rockPhase = 0;
      }
    }

    function resetRock() {
      _rockPhase = 0;
    }

    function start(t: number) {
      lastUpdated = -1;
      update(t);
    }

    return {
      viewport,
      get isAnimating() {
        return p.animate.name !== 'off';
      },
      get isMoving() {
        return moving();
      },

      get props() {
        return p as Readonly<TrackballControlsProps>;
      },
      setProps: (props: Partial<TrackballControlsProps>) => {
        if (props.animate?.name === 'rock' && p.animate.name !== 'rock') {
          resetRock(); // start rocking from the center
        }
        if (props.flyMode !== undefined && props.flyMode !== p.flyMode) {
          if (props.flyMode) {
            initCameraMove();
          } else {
            resetCameraMove();
          }
        }
        Object.assign(p, props);
      },

      get attribs() {
        return a as Readonly<TrackballControlsAttribs>;
      },
      setAttribs: (attribs: Partial<TrackballControlsAttribs>) => {
        Object.assign(a, attribs);
        Object.assign(b, a.bindings);
      },

      start,
      update,
      reset,
      dispose,
    };
  }
}
