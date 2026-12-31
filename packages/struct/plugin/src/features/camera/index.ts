/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `camera` feature (plugin › Canvas › Camera): frame, reset, orient, back (its history, per view), projection, a
// snapshot and a set; `plugin.models.camera`. Each is a view effect (not an undo step) and takes an optional `view`;
// v6 has one, `main` (plugin › Lifetime, Views). Every move a command makes eases by `config.camera.transition`
// (never the engine's linear default); reduced motion (the device's) makes it a cut.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import { worldPerPixel } from '@molstar/graphics/canvas3d/helper/scale-length';
import type { Loci } from '@molstar/model/model/loci';
import { Structure } from '@molstar/model/model/structure/structure/structure';
import { codedError } from '../../reporting/errors.js';
import { cellOf, sameValue, Unchanged } from '../../models/scene-edit.js';
import type { StructCommand, StructCommandReturn } from '../../commands/types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { optional } from '../../models/scene-edit.js';
import type { Cmd } from '../../commands/table.js';
import { FrameOnLoad } from './frame-on-load.js';
import { type Canvas3DLike, cameraMoves, putCamera, sameView } from './moves.js';
import { frameSphere, frameSpheres, headlessCamera, paddedFocus } from './headless.js';
import { type TargetInput, targetStructures } from '../component/index.js';
import { patchLook } from '../canvas/look.js';
import {
  CameraModel,
  type CameraState,
  fromCameraState,
  type SavedView,
  SavedViewsModel,
  toCameraState,
} from './model.js';
import { lazyCommands } from '../../commands/lazy.js';
import { derive, type ReadonlyState } from '@molstar/core/reactive';

export { CameraModel, type CameraState, type SavedView } from './model.js';

type ViewArg = { view?: string };

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /**
     * `padding`: room around what is framed, a part of its radius (0.2: a fifth more); negative goes closer (-0.2).
     * Without it, `config.camera.framePadding`.
     */
    'camera.frame': Cmd<{ view?: string; target?: TargetInput; durationMs?: number; padding?: number }>;
    'camera.reset': Cmd<{ view?: string; target?: TargetInput; durationMs?: number }>;
    'camera.back': Cmd<{ view?: string }>;
    'camera.orient': Cmd<{ view?: string; target?: TargetInput; durationMs?: number }>;
    /** v5's Reset Axes: the Cartesian axes along the screen's (X right, Y up), the target and distance kept. */
    'camera.reset-axes': Cmd<{ view?: string; durationMs?: number }>;
    'camera.set-projection': Cmd<{ view?: string; projection: 'perspective' | 'orthographic'; fov?: number }>;
    'camera.snapshot': Cmd<{ view?: string }, CameraState>;
    'camera.set': Cmd<{ view?: string; camera: Partial<CameraState>; durationMs?: number }>;
    /** The view's camera kept under a name (a name again replaces it); restored by `camera.set { camera }`. */
    'camera.save-view': Cmd<{ name: string; view?: string }, SavedView>;
  }
}

declare module '../../commands/types.js' {
  interface StructModels {
    /** The camera per view and its history (plugin › Canvas › Camera). */
    readonly camera: CameraModel;
    /** The named views, in the order first saved (plugin › Canvas › Camera, Saved views). */
    readonly savedViews: ReadonlyState<readonly SavedView[]>;
  }
}

type Move = ViewArg & { target?: TargetInput; durationMs?: number };

const DefaultView = 'main';
/** The closest `camera.frame` goes: at -1 the camera would be in the middle of what it frames. */
const ClosestPadding = -0.9;

const Models = new WeakMap<object, CameraModel>();
const SavedViews = new WeakMap<object, SavedViewsModel>();

/** Why a `camera.set` camera is not one: vectors three finite numbers, scalars finite, a known projection. */
function cameraProblem(c: unknown): string | undefined {
  if (!c || typeof c !== 'object' || Array.isArray(c)) return 'Not a camera';
  const o = c as Record<string, unknown>;
  const num = (x: unknown) => typeof x === 'number' && Number.isFinite(x);
  for (const k of ['position', 'target', 'up'])
    if (
      o[k] !== undefined &&
      !(Array.isArray(o[k]) && (o[k] as unknown[]).length === 3 && (o[k] as unknown[]).every(num))
    )
      return `The camera's ${k} is not three numbers`;
  for (const k of ['fov', 'near', 'far', 'radius'])
    if (o[k] !== undefined && !num(o[k])) return `The camera's ${k} is not a number`;
  if (o.projection !== undefined && o.projection !== 'perspective' && o.projection !== 'orthographic')
    return 'An unknown projection';
}

export function cameraCommands(ctx: StructFeatureContext): StructCommand[] {
  const { engine, config } = ctx;
  const model = ctx.models.camera;
  const when = () => (engine.canvas3d ? true : { message: 'No view is attached', code: 'struct.view.none' });
  const viewId = (args: ViewArg) => {
    const id = args.view ?? DefaultView;
    if (id !== DefaultView) throw codedError('struct.view.not-found', `No view '${args.view}'`);
    return id;
  };
  const canvas = (args: ViewArg) => {
    viewId(args);
    const c = engine.canvas3d;
    if (!c) throw codedError('struct.view.none', 'No view is attached');
    return c;
  };
  const moves = cameraMoves(ctx);
  const duration = (args: { durationMs?: number }) => moves.duration(args.durationMs);
  const ease = () => moves.ease();
  /**
   * A move as a command's result (`moves.ts`). `expect` is where it goes when the command can tell before the commit (a
   * reset: the visible scene's focus; null: nothing to go to): the same camera is "already there".
   */
  const move = (
    args: ViewArg,
    f: () => void,
    message: string,
    expect?: (c: Canvas3DLike) => Partial<Camera.Snapshot> | null | undefined,
  ): StructCommandReturn<unknown> => {
    const c = canvas(args);
    moves.settle(viewId(args));
    const before = c.camera.getSettledSnapshot();
    const expected = expect?.(c);
    const outcome = moves.move(viewId(args), c, f);
    if (outcome === 'moved') return { changed: true, message };
    if (outcome === 'there' || (expected && sameView(before, expected)))
      return Unchanged('The camera is already there');
    if (expected === null) return Unchanged('Nothing to move the camera to');
    return { changed: true, message };
  };
  /** Where a reset goes, as Canvas3D's resolves it: the visible scene's focus; none visible, nowhere. */
  const resetTarget = (c: Canvas3DLike) => {
    const sphere = c.boundingSphereVisible;
    if (!sphere) return undefined;
    return sphere.radius > 0 ? c.camera.getFocus(sphere.center, sphere.radius) : null;
  };
  const viewParam = { view: optional(PD.Text(DefaultView)) };
  const moveParams = () => ({
    ...viewParam,
    target: optional(PD.Value<TargetInput>('')),
    durationMs: optional(PD.Numeric(config.camera.transition.durationMs, { min: 0 })),
  });

  const frame: StructCommand<Move & { padding?: number }> = {
    id: 'camera.frame',
    // anything drawn: a volume alone is framed too
    needs: ['loaded'],
    title: 'Frame',
    category: 'Camera',
    effect: 'view',
    view: true,
    safe: true,
    params: () => ({
      ...moveParams(),
      padding: optional(PD.Numeric(config.camera.framePadding, { min: ClosestPadding, max: 10, step: 0.05 })),
    }),
    usesCanvas: () => true,
    async run(args) {
      const loci = args.target === undefined ? undefined : targetLoci(ctx, args.target);
      const { headlessSize, framePadding } = config.camera;
      const padding = args.padding ?? framePadding;
      const c = engine.canvas3d;
      if (!c) {
        // headless: the pending camera framed as the engine's focus would (plugin › Canvas › Camera, Headless)
        const id = viewId(args);
        const before = model.view(id).value;
        const sphere = frameSphere(frameSpheres(engine, loci));
        if (!sphere) return Unchanged('Nothing to frame');
        const camera = headlessCamera(fromCameraState(before), headlessSize);
        model.setPending(id, paddedFocus(camera, sphere, padding, !!loci));
        if (sameValue(before, model.view(id).value)) return Unchanged('The camera is already there');
        return { changed: true, message: 'Framed (applied when a view attaches)' };
      }
      // as v5 by default (plugin › Canvas › Camera, Framing); padded, a target's sphere is known now, the scene's is
      // resolved by the canvas at its reset (a snapshot provider)
      return move(
        args,
        () => {
          const move = { durationMs: duration(args), ...ease() };
          if (loci && !padding) {
            engine.managers.camera.focusLoci(loci, move);
          } else if (loci) {
            const sphere = frameSphere(frameSpheres(engine, loci));
            if (sphere) c.requestCameraReset({ snapshot: paddedFocus(c.camera, sphere, padding, true), ...move });
          } else if (!padding) {
            engine.managers.camera.reset(undefined, move.durationMs, ease());
          } else {
            c.requestCameraReset({
              snapshot: (scene, camera) => {
                const sphere = scene.boundingSphereVisible;
                return sphere.radius > 0 ? paddedFocus(camera, sphere, padding, false) : {};
              },
              fits: true,
              ...move,
            });
          }
        },
        'Framed',
      );
    },
  };

  // Reset needs nothing loaded (it resets the view itself): frame's need left out
  const { needs: _frameNeeds, ...unframed } = frame;
  const reset: StructCommand<Move> = {
    ...unframed,
    id: 'camera.reset',
    title: 'Reset camera',
    params: moveParams,
    when,
    whenChanged: ctx.views,
    async run(args) {
      if (args.target !== undefined) return frame.run(args, ctx, new AbortController().signal, {});
      return move(
        args,
        () => engine.managers.camera.reset(undefined, duration(args), ease()),
        'Reset the camera',
        resetTarget,
      );
    },
  };

  const orient: StructCommand<Move> = {
    ...frame,
    needs: ['loaded-structure'],
    id: 'camera.orient',
    title: 'Orient',
    params: moveParams,
    when,
    whenChanged: ctx.views,
    async run(args) {
      const structures =
        args.target === undefined
          ? undefined
          : targetStructures(ctx.models.scene, ctx.targets.readInput(args.target)).map(
              (s) => cellOf(engine, s).obj?.data as Structure,
            );
      return move(args, () => engine.managers.camera.orientAxes(structures, duration(args), ease()), 'Oriented');
    },
  };

  // v5's Reset Axes beside Orient (its viewport's camera controls): the engine's `resetAxes`, eased as every move
  const resetAxes: StructCommand<ViewArg & { durationMs?: number }> = {
    id: 'camera.reset-axes',
    title: 'Reset axes',
    category: 'Camera',
    effect: 'view',
    view: true,
    safe: true,
    when,
    whenChanged: ctx.views,
    params: () => ({
      ...viewParam,
      durationMs: optional(PD.Numeric(config.camera.transition.durationMs, { min: 0 })),
    }),
    async run(args) {
      return move(args, () => engine.managers.camera.resetAxes(duration(args), ease()), 'Axes reset');
    },
  };

  const back: StructCommand<ViewArg> = {
    id: 'camera.back',
    title: 'Previous view',
    category: 'Camera',
    effect: 'view',
    view: true,
    safe: true,
    // greyed with why until a move was remembered (a key pressed then is the page's)
    when: () => {
      const view = when();
      // (nor while a canvas is made: waiting for it would only find that)
      const asked = view === true || ctx.canvas.value.status === 'making';
      return asked && !model.history().value.length ? 'No earlier camera' : view;
    },
    whenChanged: derive([ctx.views, model.history()], (views, moves) => ({ views, moves })),
    params: () => viewParam,
    async run(args) {
      const c = canvas(args);
      moves.settle(viewId(args));
      const previous = model.back(viewId(args));
      if (!previous) return Unchanged('No earlier camera');
      c.requestCameraReset({ snapshot: previous, durationMs: duration({}), ...ease() });
      model.sync(viewId(args), c.camera);
      return { changed: true, message: 'Back to the previous camera' };
    },
  };

  const setProjection: StructCommand<ViewArg & { projection: 'perspective' | 'orthographic'; fov?: number }> = {
    id: 'camera.set-projection',
    title: 'Set projection',
    category: 'Camera',
    // the projection and the field of view are the look's (plugin › Canvas › Look and device): a commit, saved, undone;
    // the canvas model writes the view
    effect: 'commit',
    view: true,
    params: () => ({
      ...viewParam,
      projection: PD.Select('perspective', PD.arrayToOptions(['perspective', 'orthographic'] as const)),
      fov: optional(PD.Numeric(45, { min: 10, max: 130 })),
    }),
    async run(args) {
      const id = viewId(args);
      const look = ctx.models.canvas.committedLook(id).value;
      const fov = args.fov ?? look.camera.fov;
      if (look.camera.projection === args.projection && look.camera.fov === fov)
        return Unchanged(`The projection is already ${args.projection}`);
      ctx.models.canvas.setLook(id, patchLook(look, { camera: { projection: args.projection, fov } }));
      return { changed: true, message: `Projection: ${args.projection}`, label: 'Projection' };
    },
  };

  // headless: the model's camera (pending until a view attaches)
  const snapshot: StructCommand<ViewArg, CameraState> = {
    id: 'camera.snapshot',
    usesCanvas: () => true,
    title: 'Camera snapshot',
    category: 'Camera',
    effect: 'read',
    view: true,
    safe: true,
    params: () => viewParam,
    async run(args) {
      const id = viewId(args);
      const c = engine.canvas3d;
      if (!c) return { data: model.view(id).value };
      moves.settle(id);
      return { data: toCameraState(c.camera.getSnapshot(), c.camera.near, c.camera.far) };
    },
  };

  const set: StructCommand<ViewArg & { camera: Partial<CameraState>; durationMs?: number }> = {
    id: 'camera.set',
    usesCanvas: () => true,
    title: 'Set camera',
    category: 'Camera',
    effect: 'view',
    view: true,
    params: () => ({ ...viewParam, camera: PD.Value<Partial<CameraState>>({}), durationMs: optional(PD.Numeric(0)) }),
    // a camera from a file, a link or a session is untrusted: checked before the engine sees it
    check: (args) => cameraProblem((args as { camera?: unknown }).camera),
    async run(args) {
      const s = fromCameraState(args.camera);
      if (!engine.canvas3d) {
        // a pending camera: the model shows it, the view attached next applies it
        const id = viewId(args);
        const before = model.view(id).value;
        model.setPending(id, s);
        if (sameValue(before, model.view(id).value)) return Unchanged('The camera is already there');
        return { changed: true, message: 'Set the camera (applied when a view attaches)' };
      }
      return move(
        args,
        () => engine.managers.camera.setSnapshot(s, moves.duration(args.durationMs ?? 0), ease()),
        'Set the camera',
      );
    },
  };

  // `camera.save-view`: its stub here, its code a chunk (`saved-views.ts`, plugin › Commands › Lazy)
  const saveView = lazyCommands(
    [
      {
        id: 'camera.save-view',
        usesCanvas: () => true,
        title: 'Save view',
        category: 'Camera',
        effect: 'commit',
        view: true,
        needs: ['camera'],
        params: () => ({ name: PD.Text(''), view: optional(PD.Text(config.views.defaultId)) }),
        check: (args) => ((args.name as string).trim() ? undefined : 'A view needs a name'),
      },
    ],
    () => import('./saved-views.js'),
    // the model, there while the plugin is (a dispose during the load makes nothing)
    (m) => m.savedViewRuns(ctx, SavedViews.get(ctx.config)!),
    () => SavedViews.has(ctx.config),
  );

  return [frame, reset, back, orient, resetAxes, setProjection, snapshot, set, ...saveView];
}

/** The atoms a target selects in each of its structures. */
function targetLoci(ctx: StructFeatureContext, input: TargetInput): Loci[] {
  const { engine } = ctx;
  const target = ctx.targets.readInput(input);
  const scene = ctx.models.scene;
  if ('node' in target.select) {
    const node = scene.get(target.select.node);
    const data = node && (cellOf(engine, node.id).obj?.data as Structure | undefined);
    if (!node || !data?.elementCount)
      throw codedError('struct.scene.not-found', `No structure or component '${target.select.node}'`);
    return [Structure.toStructureElementLoci(data)];
  }
  // the target reader's atoms per current structure (plugin › Targets › Resolution)
  // the live selection framed from any part (plugin › Selection › A selection of any kind): a volume's, a shape's, a
  // list's too, with no structure loaded
  const a = target.select;
  const live = 'selection' in a || ('live' in a && a.live === 'selection');
  const nodes = live
    ? [
        ...((
          ctx.models as { selection?: { nodes: { value: ReadonlyMap<string, { loci: Loci }> } } }
        ).selection?.nodes.value.values() ?? []),
      ].map((n) => n.loci)
    : [];
  const loci: Loci[] =
    nodes.length && !ctx.models.scene.roots.value.some((n) => n.kind === 'structure')
      ? []
      : [...ctx.targets.resolveLoci(target).loci.values()].filter((l) => l.elements.length > 0);
  loci.push(...nodes);
  if (loci.length === 0) throw codedError('struct.target.not-found', 'The target selects nothing');
  return loci;
}

/**
 * The camera: the model per view (mirrored from the engine's camera at most once a frame, a pending camera applied on
 * attach), the commands over the engine's camera manager; each move needs a view (`when`).
 */
export const CameraFeature: StructFeature = {
  id: 'camera',
  title: 'Camera',
  depends: ['scene', 'component', 'canvas'],
  models(ctx) {
    const model = new CameraModel(() => ctx.config.camera.historySize, DefaultView);
    Models.set(ctx.config, model);
    const views = new SavedViewsModel();
    SavedViews.set(ctx.config, views);
    return { camera: model, savedViews: views.state.asReadonly };
  },
  commands: cameraCommands,
  init(ctx) {
    const model = Models.get(ctx.config)!;
    const { engine } = ctx;
    const mirror = () => {
      const c = engine.canvas3d;
      if (c) model.sync(DefaultView, c.camera);
    };
    // how long a pixel is, as drawn; measured only for a new camera or size: a still frame makes no number
    const perPixel = model.perPixel(DefaultView);
    const camera = model.view(DefaultView);
    let seen: CameraState | undefined;
    const frame = Viewport.zero();
    let height = 0;
    let ratio = 0;
    const measure = () => {
      const c = engine.canvas3d;
      if (!c) return;
      const h = Camera.getFrame(frame, c.camera).height;
      const r = (c.graphics?.pixelRatio ?? 1) * (c.shownScale ?? 1);
      if (camera.value === seen && h === height && r === ratio && perPixel.value !== undefined) return;
      seen = camera.value;
      height = h;
      ratio = r;
      const px = worldPerPixel(c.camera, r);
      model.setPerPixel(DefaultView, px > 0 && Number.isFinite(px) ? px : undefined);
    };
    // gestures and Canvas3D's own transitions: mirrored once a frame (the engine has no hook to route them)
    const drew = ctx.canvasEvents.subscribe((e) => {
      if (e.kind === 'drew') {
        mirror();
        measure();
      } else if (e.kind === 'context-lost') model.setPerPixel(DefaultView, undefined);
    });
    let attached = 0;
    const views = ctx.views.subscribe((list) => {
      if (list.length > attached) {
        engine.canvas3d?.setAttribs?.({ trackball: { bindings: ctx.config.camera.bindings } });
        const pending = model.takePending(DefaultView);
        if (pending?.camera) engine.canvas3d?.requestCameraReset({ snapshot: pending.camera, durationMs: 0 });
        if (pending?.focus) engine.managers.camera.focusObject({ ...pending.focus, durationMs: 0 });
        mirror();
      }
      if (!list.length) model.setPerPixel(DefaultView, undefined);
      attached = list.length;
    });
    // the engine gives a snapshot's camera (a MolViewSpec's, a step's) to its canvas alone: with none it is pending, as
    // `camera.set`'s (plugin › Canvas › Camera, Headless)
    const applied = ctx.engineSnapshotApplied.subscribe(({ camera }) => {
      if (engine.canvas3d || !camera) return;
      if (camera.current) model.setPending(DefaultView, camera.current);
      else if (camera.focus) model.setPendingFocus(DefaultView, camera.focus);
    });
    // the named views: a level of the document (undone, redone)
    const saved = SavedViews.get(ctx.config)!;
    const offLevel = ctx.checkpoint.add({
      id: 'camera-views',
      revision: () => saved.revision,
      checkpoint: () => saved.state.value,
      restore: (list) => saved.set(list as readonly SavedView[]),
      ofScene: () => {
        const c = engine.canvas3d;
        if (!c) return model.keepPending(DefaultView);
        // a move asked for waits for a frame: made now, here and as it is put back, so the one kept is the last
        c.commit(true);
        const view = c.camera.getSettledSnapshot();
        const fits = c.isCameraPlaced === false;
        return () => {
          const now = engine.canvas3d;
          if (!now) return model.setPending(DefaultView, view);
          now.commit(true);
          putCamera(now, view, fits);
          mirror();
        };
      },
      // and a level of a saved session (plugin › Session, Levels)
      session: {
        kind: 'camera-views',
        item: 'saved-view',
        param: 'camera',
        include: 'camera',
        items: (list) => (list as readonly SavedView[]).map((v) => ({ id: v.name, value: v.camera })),
        value: (items) => items.map((i) => ({ name: i.id, camera: i.value as CameraState })),
      },
    });
    // what a load did to the camera goes with its step (plugin › History, The camera of a load)
    const moves = cameraMoves(ctx);
    const offLoads = ctx.checkpoint.add({
      id: 'camera-loads',
      revision: () => 0,
      // (a step begins: what moves the camera from here on is not the last load's)
      checkpoint: () => {
        moves.endLoad();
        return moves.loads;
      },
      restore: (loads, isMove) => {
        if (isMove) moves.goTo(loads as typeof moves.loads);
        else moves.loads = loads as typeof moves.loads;
      },
      reset: () => {
        moves.loads = [];
      },
    });
    return () => {
      moves.endLoad();
      offLoads();
      drew.unsubscribe();
      views.unsubscribe();
      applied.unsubscribe();
      offLevel();
      Models.delete(ctx.config);
      SavedViews.delete(ctx.config);
    };
  },
  behaviors: [FrameOnLoad],
};

export { CameraFeature as Camera };
