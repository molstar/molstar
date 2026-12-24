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
import type { Camera } from '@molstar/graphics/canvas3d/camera';
import type { Loci } from '@molstar/model/model/loci';
import { Structure } from '@molstar/model/model/structure/structure/structure';
import { codedError } from '../../reporting/errors.js';
import { cellOf, sameValue, Unchanged } from '../../models/scene-edit.js';
import type { StructCommand, StructCommandReturn } from '../../commands/types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { optional } from '../../models/scene-edit.js';
import type { Cmd } from '../../commands/table.js';
import { FrameOnLoad } from './frame-on-load.js';
import { frameSphere, frameSpheres, framedRadius, headlessFrame } from './headless.js';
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
    'camera.frame': Cmd<{ view?: string; target?: TargetInput; durationMs?: number }>;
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
  /** The device's reduced motion makes every move a cut. */
  const reduced = () => (ctx.settings.device as { reducedMotion?: boolean } | undefined)?.reducedMotion === true;
  const duration = (args: { durationMs?: number }) =>
    reduced() ? 0 : (args.durationMs ?? config.camera.transition.durationMs);
  /** How every move a command makes eases (plugin › Canvas › Camera, Transitions). */
  const ease = () => ({ easing: config.camera.transition.easing });
  /**
   * The moves requested and not yet resolved by their canvas, per view: the first one's camera before is what the
   * commit compares with. Gone at the commit, when the canvas's subject ends, or when another canvas is attached.
   */
  const unresolved = new Map<string, { readonly canvas: object; readonly done: () => void }>();
  /**
   * Runs a move, remembered for `camera.back` when the camera moved. Canvas3D resolves a move at its next frame's commit
   * (`requestCameraReset`, where the scene's bounds are known): one not settled yet is remembered then, if the camera
   * it settles to is not the one before (plugin › Canvas › Camera, History). `expect` is where the move goes when the
   * command can tell before the commit (a reset: the visible scene's focus; null: nothing to go to): the same camera
   * is "already there".
   */
  const move = (
    args: ViewArg,
    f: () => void,
    message: string,
    expect?: (c: Canvas3DLike) => Partial<Camera.Snapshot> | null | undefined,
  ): StructCommandReturn<unknown> => {
    const c = canvas(args);
    const id = viewId(args);
    const before = c.camera.getSettledSnapshot();
    const { near, far } = c.camera;
    const expected = expect?.(c);
    // another canvas attached since a move was asked of the one before: that one never resolves here
    const stale = unresolved.get(id);
    if (stale && stale.canvas !== c) stale.done();
    f();
    if (!sameSnapshot(before, c.camera.getSettledSnapshot())) {
      unresolved.get(id)?.done();
      model.remember(id, before, near, far);
      model.sync(id, c.camera);
      return { changed: true, message };
    }
    // nothing left for a frame (a canvas that applied the move at once): the camera did not move
    if (c.isIdle) return Unchanged('The camera is already there');
    // a frame's commit resolves it: the first one after this (the subject replays its last value at once)
    if (!unresolved.has(id)) {
      let replay = true;
      let sub: { unsubscribe(): void } | undefined;
      let ended = false;
      const watch = {
        canvas: c as object,
        done: () => {
          ended = true;
          sub?.unsubscribe();
          if (unresolved.get(id) === watch) unresolved.delete(id);
        },
      };
      unresolved.set(id, watch);
      sub = c.commited.subscribe({
        next: () => {
          if (replay) return;
          watch.done();
          if (sameSnapshot(before, c.camera.getSettledSnapshot())) return;
          model.remember(id, before, near, far);
          model.sync(id, c.camera);
        },
        complete: () => watch.done(),
        error: () => watch.done(),
      });
      replay = false;
      // ended while subscribing (a subject already complete)
      if (ended) sub.unsubscribe();
    }
    if (expected === null) return Unchanged('Nothing to move the camera to');
    if (expected && sameView(before, expected)) return Unchanged('The camera is already there');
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

  const frame: StructCommand<Move> = {
    id: 'camera.frame',
    // anything drawn: a volume alone is framed too
    needs: ['loaded'],
    title: 'Frame',
    category: 'Camera',
    effect: 'view',
    view: true,
    safe: true,
    params: moveParams,
    async run(args) {
      const loci = args.target === undefined ? undefined : targetLoci(ctx, args.target);
      const { headlessSize, framePadding: padding } = config.camera;
      if (!engine.canvas3d) {
        // headless: the pending camera framed as the engine's focus would (plugin › Canvas › Camera, Headless)
        const id = viewId(args);
        const before = model.view(id).value;
        const sphere = frameSphere(frameSpheres(engine, loci));
        const s = headlessFrame(fromCameraState(before), sphere, headlessSize, (r) => framedRadius(r, padding, !!loci));
        if (!s) return Unchanged('Nothing to frame');
        model.setPending(id, s);
        if (sameValue(before, model.view(id).value)) return Unchanged('The camera is already there');
        return { changed: true, message: 'Framed (applied when a view attaches)' };
      }
      // as v5 by default (plugin › Canvas › Camera, Framing); `config.camera.framePadding` adds `r × padding`: a
      // target's sphere known now (the engine's focus given it in `extraRadius`), the scene's resolved by the canvas at
      // its reset (a snapshot provider)
      return move(
        args,
        () => {
          if (loci) {
            const r = padding > 0 ? (frameSphere(frameSpheres(engine, loci))?.radius ?? 0) : 0;
            const extraRadius = framedRadius(r, padding, true) - r;
            engine.managers.camera.focusLoci(loci, { durationMs: duration(args), extraRadius, ...ease() });
          } else if (padding <= 0) {
            engine.managers.camera.reset(undefined, duration(args), ease());
          } else {
            engine.canvas3d?.requestCameraReset({
              snapshot: (scene, camera) => {
                const { center, radius } = scene.boundingSphereVisible;
                return radius > 0 ? camera.getFocus(center, radius * (1 + padding)) : {};
              },
              durationMs: duration(args),
              ...ease(),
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
    title: 'Previous camera',
    category: 'Camera',
    effect: 'view',
    view: true,
    safe: true,
    // greyed with why until a move was remembered (a key pressed then is the page's)
    when: () => {
      const view = when();
      return view === true && !model.history().value.length ? 'No earlier camera' : view;
    },
    whenChanged: derive([ctx.views, model.history()], (views, moves) => ({ views, moves })),
    params: () => viewParam,
    async run(args) {
      const c = canvas(args);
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
      return { data: toCameraState(c.camera.getSnapshot(), c.camera.near, c.camera.far) };
    },
  };

  const set: StructCommand<ViewArg & { camera: Partial<CameraState>; durationMs?: number }> = {
    id: 'camera.set',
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
        () => engine.managers.camera.setSnapshot(s, reduced() ? 0 : (args.durationMs ?? 0), ease()),
        'Set the camera',
      );
    },
  };

  // `camera.save-view`: its stub here, its code a chunk (`saved-views.ts`, plugin › Commands › Lazy)
  const saveView = lazyCommands(
    [
      {
        id: 'camera.save-view',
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

type Canvas3DLike = NonNullable<StructFeatureContext['engine']['canvas3d']>;

/** The same view: where the camera is, where it looks and its up (not its radius or bounds: what it clips). */
function sameView(a: Camera.Snapshot, b: Partial<Camera.Snapshot>) {
  const near = (x: ArrayLike<number> | undefined, y: ArrayLike<number>) =>
    !x || (Math.abs(x[0] - y[0]) < 1e-6 && Math.abs(x[1] - y[1]) < 1e-6 && Math.abs(x[2] - y[2]) < 1e-6);
  return near(b.position, a.position) && near(b.target, a.target) && near(b.up, a.up);
}

function sameSnapshot(a: Camera.Snapshot, b: Camera.Snapshot) {
  return sameValue(
    { ...a, position: [...a.position], target: [...a.target], up: [...a.up] },
    { ...b, position: [...b.position], target: [...b.target], up: [...b.up] },
  );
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
    // gestures and Canvas3D's own transitions: mirrored once a frame (the engine has no hook to route them)
    const drew = ctx.canvasEvents.subscribe((e) => {
      if (e.kind === 'drew') mirror();
    });
    let attached = 0;
    const views = ctx.views.subscribe((list) => {
      if (list.length > attached) {
        const pending = model.takePending(DefaultView);
        if (pending) engine.canvas3d?.requestCameraReset({ snapshot: pending, durationMs: 0 });
        mirror();
      }
      attached = list.length;
    });
    // the named views: a level of the document (undone, redone)
    const saved = SavedViews.get(ctx.config)!;
    const offLevel = ctx.checkpoint.add({
      id: 'camera-views',
      revision: () => saved.revision,
      checkpoint: () => saved.state.value,
      restore: (list) => saved.set(list as readonly SavedView[]),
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
    return () => {
      drew.unsubscribe();
      views.unsubscribe();
      offLevel();
      Models.delete(ctx.config);
      SavedViews.delete(ctx.config);
    };
  },
  behaviors: [FrameOnLoad],
};

export { CameraFeature as Camera };
