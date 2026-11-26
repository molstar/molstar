/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { BehaviorSubject, State, Subject } from '@molstar/core/reactive';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { InputObserver } from '@molstar/core/util/input/input-observer';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import {
  type Canvas3D,
  type Canvas3DContext,
  Canvas3DParams,
  type Canvas3DProps,
} from '@molstar/graphics/canvas3d/canvas3d';
import type { CanvasHost } from '../../../engine/canvas-host.js';
import { applyProps } from '../view-props.js';

/**
 * A canvas host whose canvas keeps its props and camera as Canvas3D would, with no GPU: what the look and the camera
 * write to an attached view is read back from it (the native GL tests draw for real).
 */
export function standInCanvasHost(size: readonly [number, number] = [640, 480]) {
  const subject = () => new Subject<never>();
  const resize = { pipe: () => ({ subscribe: () => ({ unsubscribe() {} }) }) };
  let props: Canvas3DProps = PD.getDefaultValues(Canvas3DParams);
  const home = () => ({ position: Vec3.create(0, 0, 100), target: Vec3.create(0, 0, 0), radius: 50 });
  const camera = new Camera({ ...Camera.createDefaultSnapshot(), ...home() });
  const contextProps: Record<string, unknown> = {};
  const moves: { durationMs?: number; easing?: unknown }[] = [];
  const canvas3d = {
    interaction: { click: subject(), drag: subject(), hover: subject() },
    input: { resize, keyDown: subject(), keyUp: subject() },
    xr: { isPresenting: new BehaviorSubject(false), requestFailed: subject() },
    contextChanged: subject(),
    outOfMemory: subject(),
    representationFailed: subject(),
    wake: subject(),
    didDraw: new BehaviorSubject(0),
    isIdle: true,
    camera,
    get props() {
      return props;
    },
    setProps(p: Partial<Canvas3DProps>) {
      props = applyProps(props, p);
      if (p.camera) camera.setState({ mode: props.camera.mode, fov: (props.camera.fov * Math.PI) / 180 });
    },
    requestCameraReset(o: { snapshot?: Partial<Camera.Snapshot>; durationMs?: number; easing?: unknown } = {}) {
      moves.push({ durationMs: o.durationMs, easing: o.easing });
      camera.setState({ ...camera.getSnapshot(), ...(o.snapshot ?? home()) });
    },
    add: () => {},
    remove: () => {},
    update: () => {},
    commit: () => {},
    tick: () => {},
    syncVisibility: () => {},
    // what the engine's marking and a MolViewSpec load's precompile call
    mark: () => {},
    precompile: () => {},
    requestDraw: () => {},
    cancelAnimationFrame: () => {},
    dispose: () => {},
  } as unknown as Canvas3D;
  // the context's input: no element, its settings only (the click slop the bridge gives it)
  const input = InputObserver.create();
  const context = {
    input,
    setProps: (p: Record<string, unknown>) => Object.assign(contextProps, p),
    dispose: () => {},
  } as unknown as Canvas3DContext;
  const host: CanvasHost = {
    kind: 'headless',
    size: new State<readonly [number, number]>(size).asReadonly,
    async create() {
      return { canvas3d, context, dispose: () => {} };
    },
  };
  return {
    host,
    canvas3d,
    get props() {
      return props;
    },
    contextProps,
    moves,
    input,
  };
}
