/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `camera` feature: frame, reset, orient, back (its own short history), projection, a snapshot and a set. Each is
// a view effect (not an undo step) and takes an optional `view`; v6 has one, `main` (plugin › Lifetime, Views).

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Camera } from '@molstar/graphics/canvas3d/camera';
import type { Loci } from '@molstar/model/model/loci';
import { Structure } from '@molstar/model/model/structure/structure/structure';
import { codedError } from '../../reporting/errors.js';
import { cellOf, sameValue, Unchanged } from '../../models/scene-edit.js';
import type { StructCommand, StructCommandReturn } from '../../commands/types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { optional } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import type { Cmd } from '../../commands/table.js';
import { componentTarget, readTarget, type TargetInput, targetStructures } from '../component/index.js';
import { compileAddress, lociOf } from '../component/target.js';

/** The camera as a host reads and writes it (the mock's `CameraState`); `fov` in degrees. */
export interface CameraState {
  position: readonly [number, number, number];
  target: readonly [number, number, number];
  up: readonly [number, number, number];
  fov: number;
  projection: 'perspective' | 'orthographic';
  near: number;
  far: number;
  radius: number;
}

type ViewArg = { view?: string };

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'camera.frame': Cmd<{ view?: string; target?: TargetInput; durationMs?: number }>;
    'camera.reset': Cmd<{ view?: string; target?: TargetInput; durationMs?: number }>;
    'camera.back': Cmd<{ view?: string }>;
    'camera.orient': Cmd<{ view?: string; target?: TargetInput; durationMs?: number }>;
    'camera.set-projection': Cmd<{ view?: string; projection: 'perspective' | 'orthographic'; fov?: number }>;
    'camera.snapshot': Cmd<{ view?: string }, CameraState>;
    'camera.set': Cmd<{ view?: string; camera: Partial<CameraState>; durationMs?: number }>;
  }
}

type Move = ViewArg & { target?: TargetInput; durationMs?: number };

const DefaultView = 'main';

export function cameraCommands(ctx: StructFeatureContext): StructCommand[] {
  const { engine, config } = ctx;
  const history: Camera.Snapshot[] = [];
  const when = () => (engine.canvas3d ? true : { message: 'No view is attached', code: 'struct.view.none' });
  const canvas = (args: ViewArg) => {
    if ((args.view ?? DefaultView) !== DefaultView) {
      throw codedError('struct.view.not-found', `No view '${args.view}'`);
    }
    const c = engine.canvas3d;
    if (!c) throw codedError('struct.view.none', 'No view is attached');
    return c;
  };
  const remember = (snapshot: Camera.Snapshot) => {
    history.push(snapshot);
    if (history.length > config.camera.historySize) history.shift();
  };
  /** Runs a move, remembered for `camera.back` when the camera moved. */
  const move = (args: ViewArg, f: () => void, message: string): StructCommandReturn<unknown> => {
    const c = canvas(args);
    const before = c.camera.getSettledSnapshot();
    f();
    if (sameSnapshot(before, c.camera.getSettledSnapshot())) return Unchanged('The camera is already there');
    remember(before);
    return { changed: true, message };
  };
  const duration = (args: { durationMs?: number }) => args.durationMs ?? config.camera.durationMs;
  const viewParam = { view: optional(PD.Text(DefaultView)) };
  const moveParams = () => ({
    ...viewParam,
    target: optional(PD.Value<TargetInput>('')),
    durationMs: optional(PD.Numeric(config.camera.durationMs, { min: 0 })),
  });

  const frame: StructCommand<Move> = {
    id: 'camera.frame',
    title: 'Frame',
    category: 'Camera',
    effect: 'view',
    view: true,
    safe: true,
    when,
    params: moveParams,
    async run(args) {
      const loci = args.target === undefined ? undefined : targetLoci(ctx, args.target);
      return move(
        args,
        () => {
          if (loci) engine.managers.camera.focusLoci(loci, { durationMs: duration(args) });
          else engine.managers.camera.reset(undefined, duration(args));
        },
        'Framed',
      );
    },
  };

  const reset: StructCommand<Move> = {
    ...frame,
    id: 'camera.reset',
    title: 'Reset camera',
    async run(args) {
      if (args.target !== undefined) return frame.run(args, ctx, new AbortController().signal, {});
      return move(args, () => engine.managers.camera.reset(undefined, duration(args)), 'Reset the camera');
    },
  };

  const orient: StructCommand<Move> = {
    ...frame,
    id: 'camera.orient',
    title: 'Orient',
    async run(args) {
      const structures =
        args.target === undefined
          ? undefined
          : targetStructures(ctx.models.scene, readTarget(args.target)).map(
              (s) => cellOf(engine, s).obj?.data as Structure,
            );
      return move(args, () => engine.managers.camera.orientAxes(structures, duration(args)), 'Oriented');
    },
  };

  const back: StructCommand<ViewArg> = {
    id: 'camera.back',
    title: 'Previous camera',
    category: 'Camera',
    effect: 'view',
    view: true,
    safe: true,
    when,
    params: () => viewParam,
    async run(args) {
      const c = canvas(args);
      const previous = history.pop();
      if (!previous) return Unchanged('No earlier camera');
      c.requestCameraReset({ snapshot: previous, durationMs: config.camera.durationMs });
      return { changed: true, message: 'Back to the previous camera' };
    },
  };

  const setProjection: StructCommand<ViewArg & { projection: 'perspective' | 'orthographic'; fov?: number }> = {
    id: 'camera.set-projection',
    title: 'Set projection',
    category: 'Camera',
    effect: 'view',
    view: true,
    when,
    params: () => ({
      ...viewParam,
      projection: PD.Select('perspective', PD.arrayToOptions(['perspective', 'orthographic'] as const)),
      fov: optional(PD.Numeric(45, { min: 10, max: 130 })),
    }),
    async run(args) {
      const c = canvas(args);
      const now = c.props.camera;
      const fov = args.fov ?? now.fov;
      if (now.mode === args.projection && now.fov === fov)
        return Unchanged(`The projection is already ${args.projection}`);
      c.setProps({ camera: { ...now, mode: args.projection, fov } });
      return { changed: true, message: `Projection: ${args.projection}` };
    },
  };

  const snapshot: StructCommand<ViewArg, CameraState> = {
    id: 'camera.snapshot',
    title: 'Camera snapshot',
    category: 'Camera',
    effect: 'read',
    view: true,
    safe: true,
    when,
    params: () => viewParam,
    async run(args) {
      const c = canvas(args);
      return { data: toCameraState(c.camera.getSnapshot(), c.camera.near, c.camera.far) };
    },
  };

  const set: StructCommand<ViewArg & { camera: Partial<CameraState>; durationMs?: number }> = {
    id: 'camera.set',
    title: 'Set camera',
    category: 'Camera',
    effect: 'view',
    view: true,
    when,
    params: () => ({ ...viewParam, camera: PD.Value<Partial<CameraState>>({}), durationMs: optional(PD.Numeric(0)) }),
    async run(args) {
      const s = fromCameraState(args.camera);
      return move(args, () => engine.managers.camera.setSnapshot(s, args.durationMs ?? 0), 'Set the camera');
    },
  };

  return [frame, reset, back, orient, setProjection, snapshot, set];
}

/** The atoms a target selects in each of its structures. */
function targetLoci(ctx: StructFeatureContext, input: TargetInput): Loci[] {
  const { engine } = ctx;
  const target = readTarget(input);
  const scene = ctx.models.scene;
  if ('node' in target.select) {
    const node = scene.get(target.select.node);
    const data = node && (cellOf(engine, node.id).obj?.data as Structure | undefined);
    if (!node || !data?.elementCount)
      throw codedError('struct.scene.not-found', `No structure or component '${target.select.node}'`);
    return [Structure.toStructureElementLoci(data)];
  }
  const type = compileAddress(target.select, (ref: Ref) => componentTarget(engine, ref));
  const loci = targetStructures(scene, target)
    .map((s) => lociOf(type, cellOf(engine, s).obj?.data as Structure))
    .filter((l) => l.elements.length > 0);
  if (loci.length === 0) throw codedError('struct.target.not-found', 'The target selects nothing');
  return loci;
}

function toCameraState(s: Camera.Snapshot, near: number, far: number): CameraState {
  const v = (x: Vec3) => [x[0], x[1], x[2]] as const;
  return {
    position: v(s.position),
    target: v(s.target),
    up: v(s.up),
    fov: (s.fov * 180) / Math.PI,
    projection: s.mode,
    near,
    far,
    radius: s.radius,
  };
}

function fromCameraState(c: Partial<CameraState>): Partial<Camera.Snapshot> {
  const s: Partial<Camera.Snapshot> = {};
  if (c.position) s.position = Vec3.create(c.position[0], c.position[1], c.position[2]);
  if (c.target) s.target = Vec3.create(c.target[0], c.target[1], c.target[2]);
  if (c.up) s.up = Vec3.create(c.up[0], c.up[1], c.up[2]);
  if (c.fov !== undefined) s.fov = (c.fov * Math.PI) / 180;
  if (c.projection) s.mode = c.projection;
  if (c.radius !== undefined) s.radius = c.radius;
  return s;
}

function sameSnapshot(a: Camera.Snapshot, b: Camera.Snapshot) {
  return sameValue(
    { ...a, position: [...a.position], target: [...a.target], up: [...a.up] },
    { ...b, position: [...b.position], target: [...b.target], up: [...b.up] },
  );
}

/** The camera commands: the engine's camera manager moves the view; each needs one (`when`). */
export const CameraFeature: StructFeature = {
  id: 'camera',
  title: 'Camera',
  depends: ['scene', 'component'],
  commands: cameraCommands,
};

export { CameraFeature as Camera };
