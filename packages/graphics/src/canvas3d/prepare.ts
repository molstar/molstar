/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A canvas's preparation: the pipelines of its frames and first interaction compiled ahead (`prepare`, the warm-up),
// those of objects not yet built (`precompile`, `prepareObjects`) and of the props likely next (idle time), and the pass
// targets no frame draws released

import { prepareLayerSampling } from '@molstar/graphics/gl/compute/layer-sampling';
import type { CompileJob } from '@molstar/graphics/gl/compile-job';
import { Object3D } from '@molstar/graphics/gl/object3d';
import {
  createSignatureProgramItem,
  getSignatureKernels,
  getSignatureKey,
  type ObjectSignature,
  type PrecompileList,
} from '@molstar/graphics/gl/precompile';
import type { ProgramItem } from '@molstar/graphics/gl/render-item';
import { AutoGpuCullingMinRasterSpheres } from '@molstar/graphics/gl/renderable/merged';
import { type GlobalDefines, MaxLightCount } from '@molstar/graphics/gl/renderable/schema';
import { getEnvironmentMode, type Renderer, type RendererProps } from '@molstar/graphics/gl/renderer';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { Scene } from '@molstar/graphics/gl/scene';
import { isDebugMode } from '@molstar/core/util/debug';
import { now } from '@molstar/core/util/now';
import type { Camera } from './camera.js';
import type { Canvas3DPrecompileProps, Canvas3DPrepareOptions, Canvas3DProps } from './canvas3d.js';
import type { Helper } from './helper/helper.js';
import { createIdlePrecompile } from './idle-precompile.js';
import { getLikelyProps } from './likely-props.js';
import { sceneMayHaveOccluder } from './passes/frame-occluder.js';
import { ShaderManager } from './helper/shader-manager.js';
import { isMaterialColorMarker, MarkingPass, type MarkingProps } from './passes/marking.js';
import {
  createPrepareBuilder,
  type PassBuilder,
  type PrepareChecked,
  type PrepareCollect,
} from './passes/pass-builder.js';
import { createTargetCollector } from './passes/pass-targets.js';
import type { Canvas3DParts } from './parts.js';

/** Longest time frames wait for the work a props change started, see `holdFramesUntilPrepared` */
export const MaxFrameHoldMs = 1000;
/**
 * Longest time frames wait for the pipelines of objects a commit added (`prepareObjects` requested them while they
 * built): a representation appears whole rather than in parts (spheres before their cylinders) where they compile
 * within it (most do, 50-100 ms), without stalling the canvas long for a large one (a 3j3q cartoon, 1.1 s)
 */
export const MaxCommitHoldMs = 200;

export interface Canvas3DPreparer {
  /** Compiles the pipelines frames with the props draw (`Canvas3D.prepare`) */
  prepare: (options?: Canvas3DPrepareOptions) => Promise<void>;
  /**
   * As `prepare` of the live props, awaited by none; where illumination is on and not compiled, of the frames without it
   * whether they are, and what they lack that nothing compiles yet: the caller's to start or drop. `isLit`: the last
   * frame was illuminated, so that only what its passes draw with counts, not an object that compiles
   */
  prepareFrames: (isLit: boolean) => { isCompiled: boolean; jobs: readonly CompileJob[] } | undefined;
  /** Compiles the pipelines of a list's objects before they are built (`Canvas3D.precompile`) */
  precompile: (list: PrecompileList, propsList?: readonly Canvas3DPrecompileProps[]) => Promise<void>;
  /** Plans the pipelines of objects being built by `owner` (`Canvas3D.prepareObjects`) */
  prepareObjects: (owner: object, list: PrecompileList) => void;
  /** `owner`'s objects were added (or removed): its prepared items may go once committed */
  markPreparedObjectsAdded: (owner: object) => void;
  /** releases the prepared objects' items whose owners were all added and are committed, once the work is ready */
  releasePreparedObjects: () => void;
  /** Releases the pass targets frames with the current props and scene don't draw, a while after they last changed */
  scheduleTargetRelease: () => void;
  /**
   * prepares the frame and the first interaction in idle time, after the scene or the props changed; at rest then what
   * the props likely next draw with (`Canvas3DAttribs.idlePrecompile`)
   */
  scheduleWarmUp: () => void;
  /** the scheduled warm-up and idle compiling cancelled (they would plan frames on a destroyed context) */
  cancelWarmUp: () => void;
  /** the idle compiling stopped until the next `scheduleWarmUp` (turned off, the context lost or replaced) */
  cancelIdlePrecompile: () => void;
  /** the program items of the last `precompile` and of prepared objects destroyed (a context replaced, disposed) */
  destroyItems: () => void;
}

/** what `planSignatures` plans: with the interaction (marking and picking), the stand-in scenes' averages */
interface PlanSignaturesOptions {
  readonly interaction: boolean;
  /** the opacity and emissive averages the stand-in scenes take: each branch drawing objects by default */
  readonly opacity?: readonly number[];
  readonly emissive?: readonly number[];
}

/** how long prepared objects' items wait for their owners (a build aborted or failed adds nothing) */
const PreparedObjectsMaxMs = 60_000;

/**
 * The helpers as the frames to prepare have them: while the overlay holds objects, the frames with it drawn and without
 * it; the current one last, as the passes keep the last plan (`canvas.md §2`)
 */
function getOverlayVariants(helper: Helper): readonly Helper[] {
  const { overlay } = helper;
  if (!overlay.hasObjects) return [helper];
  const other = Object.create(overlay, { isEnabled: { value: !overlay.isEnabled } });
  return [Object.create(helper, { overlay: { value: other } }), helper];
}

/** The scene's globals with `marking` and `props` over the renderer's, as `Canvas3D.setProps` sets them */
export function getSceneGlobals(
  { graphics, renderer }: { graphics: GraphicsContext; renderer: Renderer },
  props: Partial<RendererProps> | undefined,
  marking: MarkingProps,
): GlobalDefines {
  const { colorMarker, light, colorSpace, environment } = renderer.props;
  return {
    dColorMarker: isMaterialColorMarker({ colorMarker: props?.colorMarker ?? colorMarker }, marking),
    dLightCount: Math.min((props?.light ?? light).length, MaxLightCount),
    dLinearColor: (props?.colorSpace ?? colorSpace) === 'linear',
    dEnvironment: getEnvironmentMode(graphics, props?.environment ?? environment),
  };
}

export function createCanvas3DPreparer(
  parts: Canvas3DParts,
  /** the signatures of what the scene drew since the recorder's last reset (`Canvas3D.getPrecompileList`) */
  getSceneSignatures: () => PrecompileList = () => ({ objects: [] }),
  /** whether nothing is drawn, moves or is awaited, for a while (`IdlePrecompileHost.isAtRest`) */
  isAtRest: () => boolean = () => false,
): Canvas3DPreparer {
  /**
   * The renderer as frames with `props` see it: the live one where `props` has its renderer props, else a view of it
   * with the given ones (its methods its own): the passes read the colour space and the lights from it. The uniforms a
   * pass sets from it while planned (the background's linear flag, the fog colour) are set again by every frame
   */
  function rendererFor(props: Canvas3DProps): Renderer {
    const { renderer } = parts;
    if (!props.renderer || props.renderer === parts.props.renderer) return renderer;
    return Object.create(renderer, { props: { value: { ...renderer.props, ...props.renderer } } }) as Renderer;
  }

  /**
   * the camera frames with `props` draw with: the stereo camera's eyes updated (as `render` does each frame), before
   * the first stereo frame zero matrices (non-invertible)
   */
  function getCamera(props: Canvas3DProps) {
    if (props.camera.stereo.name !== 'on') return getMonoCamera(props);
    parts.stereoCamera.update();
    return parts.stereoCamera;
  }

  /** the canvas's props with the projection it draws with: that is the camera's (the props have the one it began with) */
  function getLiveProps(): Canvas3DProps {
    const { props, camera } = parts;
    return { ...props, camera: { ...props.camera, mode: camera.state.mode } };
  }

  /** the camera with the props' projection: a view of the live one where it has the other (the passes read its mode) */
  function getMonoCamera(props: Canvas3DProps): Camera {
    const { camera } = parts;
    const { mode } = props.camera;
    if (mode === camera.state.mode) return camera;
    return Object.create(camera, { state: { value: { ...camera.state, mode } } }) as Camera;
  }

  /**
   * Plans the passes of a frame with `props` (as `render` chooses them, without XR), of one with each of `helpers`; with
   * `interaction`, hovering
   */
  function planFrame(b: PassBuilder, props: Canvas3DProps, interaction: boolean, helpers: readonly Helper[]) {
    const { scene, frame, passes, hiZ, pickHelper, multiSampleHelper, history, effects } = parts;
    const renderer = rendererFor(props);
    const cam = getCamera(props);
    const camera = getMonoCamera(props);
    const { illumination } = passes;
    const illuminated = !!illumination?.supported && props.illumination.enabled;
    const mayHaveOccluder = () => sceneMayHaveOccluder(parts.graphics, scene, props.hiZ);
    const { output } = parts;
    for (const helper of helpers) {
      const ctx = { renderer, camera: cam, scene, helper, frame, output, history, effects, mayHaveOccluder };
      if (illuminated) {
        illumination.plan(b, { ...ctx, camera }, props);
      } else if (multiSampleHelper && props.multiSample.mode !== 'off') {
        multiSampleHelper.plan(b, ctx, props);
      } else {
        passes.draw.plan(b, ctx, props);
      }
      // marking, which draws only marked objects
      if (interaction && MarkingPass.isEnabled(props.marking)) passes.draw.plan(b, ctx, props, false, true);
    }
    if (!illuminated) hiZ.plan(b, camera, props.hiZ);
    if (interaction) pickHelper.plan(b, cam, frame);
  }

  function prepare(options?: Canvas3DPrepareOptions): Promise<void> {
    if (parts.contextLost) return Promise.resolve();
    planPrepare(options);
    return parts.graphics.resources.pending.whenReady();
  }

  function prepareFrames(isLit: boolean) {
    if (parts.contextLost) return;
    const { graphics, renderer, helper, passes } = parts;
    const props = getLiveProps();
    if (!passes.illumination?.supported || !props.illumination.enabled) {
      planPrepare();
      return;
    }
    if (planPrepare(undefined, isLit ? 'passes' : 'all') !== false) return;
    let isCompiled = false;
    const jobs = graphics.resources.collectCompiles(() => {
      const b = createPrepareBuilder(graphics, renderer, undefined, 'all');
      planFrame(
        b,
        { ...props, illumination: { ...props.illumination, enabled: false } },
        false,
        getOverlayVariants(helper),
      );
      isCompiled = b.isCompiled;
    });
    return { isCompiled, jobs };
  }

  /** `prepare`'s requests, awaited by none; returns whether what is `checked` was compiled (undefined: not known) */
  function planPrepare(options?: Canvas3DPrepareOptions, checked?: PrepareChecked): boolean | undefined {
    const { graphics, renderer, scene, helper } = parts;
    const props: Canvas3DProps = { ...getLiveProps(), ...options?.props };
    // the variants the props require are linked for every render item when set (`ShaderManager.updateRequired`)
    graphics.resources.linkPrograms(
      ShaderManager.getRequired(graphics, scene, helper.overlay, parts.passes.set, parts.effects, props),
    );
    if (options?.interaction) {
      // the first marking links the marking variant of every render item (see `ShaderManager.updateRequired`)
      graphics.resources.linkPrograms(MarkingPass.isEnabled(props.marking) ? ['pick', 'marking'] : ['pick']);
    }
    // the objects' programs under other globals (the colour space, the light count, the colour marker) than the
    // scene's: its recorded signatures planned with them, as precompile does (the live render items have the scene's)
    if (!isSameGlobals(getSceneGlobals(parts, props.renderer, props.marking), scene.globals)) {
      const previous = propsItems;
      propsItems = new Map();
      planSignatures(getSceneSignatures(), [options?.props ?? {}], propsItems, previous, {
        interaction: !!options?.interaction,
      });
      for (const [key, item] of previous) if (!propsItems.has(key)) item.destroy();
      return;
    }
    const b = createPrepareBuilder(graphics, renderer, undefined, checked);
    planFrame(b, props, !!options?.interaction, getOverlayVariants(helper));
    return b.isCompiled;
  }

  /** the program items of the last `prepare` under other globals than the scene's (`prepare`), kept until the next */
  let propsItems = new Map<string, ProgramItem>();

  /**
   * Releases the storage of the pass targets that frames with the current props and scene don't draw into,
   * hovering included (e.g. of a transparency mode or an effect turned off), a while after the props or the scene
   * last changed (see `PassTargets`)
   */
  function scheduleTargetRelease() {
    const { targets } = parts.passes;
    targets.scheduleRelease(() => {
      if (parts.disposed || parts.contextLost || targets !== parts.passes.targets) return;
      // the frames drawn without it while it compiles need theirs: asked for again once it is drawn
      if (parts.illuminationAwaited) return;
      const b = createTargetCollector();
      planFrame(b, getLiveProps(), true, [parts.helper]);
      // this view's plan: the targets of other views sharing the passes kept
      targets.releaseUnused(b.used, parts.history);
    });
  }

  /** the program items of the last `precompile`, by transparency, globals and signature */
  let precompileItems = new Map<string, ProgramItem>();
  function destroyPrecompileItems() {
    for (const item of precompileItems.values()) item.destroy();
    precompileItems.clear();
  }

  const isSameGlobals = (a: GlobalDefines, b: GlobalDefines) =>
    a.dColorMarker === b.dColorMarker &&
    a.dLightCount === b.dLightCount &&
    a.dLinearColor === b.dLinearColor &&
    (a.dEnvironment ?? 'off') === (b.dEnvironment ?? 'off');

  /**
   * Plans the passes frames with each of `propsList` draw `list`'s objects with, against stand-in scenes, requesting
   * their pipelines: the program items in `items` by transparency, globals and signature (taken from `reuse` where
   * there); whether objects are culled on the GPU
   */
  function planSignatures(
    list: PrecompileList,
    propsList: readonly Canvas3DPrecompileProps[],
    items: Map<string, ProgramItem>,
    reuse: ReadonlyMap<string, ProgramItem> | undefined,
    options: PlanSignaturesOptions,
  ) {
    const { graphics, renderer, scene, helper, frame, passes, hiZ, pickHelper, multiSampleHelper } = parts;
    // objects with a culler (its kernels compiled as it is made, also where it culls on the CPU this frame)
    const gpuCulled = list.objects.some((s) => s.gpuCulled);
    // the passes plan against scenes of the list's objects: groups with their counts (the requests come from the
    // signatures, see `collect`) and averages that take the branches drawing objects (opaque and transparent or
    // only opaque, emissive or not); marking as for the first interaction
    const group = (n: number): Scene.Group => ({ ...Object3D.create(), renderables: new Array(n) });
    for (const { transparency: mode, ...overrides } of propsList) {
      const props: Canvas3DProps = { ...getLiveProps(), ...overrides };
      // the Hi-Z's GPU test where objects cull there with these props (for the raster alone only where it takes them)
      const culled = list.objects.some((s) => isCulledOnGpu(s, props.renderer.sphereRaster));
      const mayHaveOccluder = () => sceneMayHaveOccluder(parts.graphics, scene, props.hiZ, list.objects);
      const transparency = passes.draw.resolveTransparency(mode ?? passes.draw.transparency);
      const globals = getSceneGlobals(parts, props.renderer, props.marking);
      const primitives: Renderer.SignatureItem[] = [];
      const volumes: Renderer.SignatureItem[] = [];
      for (const signature of list.objects) {
        // splats blended whatever the scene's transparency (their own pass, `GaussianSplatsRenderable`)
        const mode = signature.type === 'gaussian-splats' ? 'blended' : transparency;
        const key = `${mode}|${globals.dLightCount}|${globals.dColorMarker}|${globals.dLinearColor}|${globals.dEnvironment}|${getSignatureKey(signature)}`;
        let item = items.get(key) ?? reuse?.get(key);
        if (!item) {
          try {
            item = createSignatureProgramItem(graphics, signature, mode, globals);
          } catch (e) {
            if (isDebugMode) console.warn('Skipped a precompile list entry', signature, e);
          }
          if (!item) continue;
        }
        items.set(key, item);
        const kernels = getSignatureKernels(graphics, signature);
        (signature.type === 'direct-volume' ? volumes : primitives).push({ signature, item, kernels });
      }

      const listPrimitives = group(primitives.length);
      const hasSplats = (light: boolean) =>
        primitives.some(({ signature: s }) => s.type === 'gaussian-splats' && !!s.defines.dSplatLight === light);
      const hasGaussianSplats = hasSplats(false);
      const hasSplatLight = hasSplats(true);
      const listVolumes = group(volumes.length);
      // the averages decide between exclusive branches (e.g. bloom composites the background over emissive objects
      // only, postprocessing blends transparency only with transparent objects): planned with none and some
      const listScenes: Scene[] = [];
      for (const opacityAverage of options.opacity ?? [1, 0.5]) {
        for (const emissiveAverage of options.emissive ?? [0, 0.5]) {
          listScenes.push(
            Object.create(scene, {
              primitives: { value: listPrimitives },
              volumes: { value: listVolumes },
              hasOpaque: { value: true },
              hasGaussianSplats: { value: hasGaussianSplats },
              hasSplatLight: { value: hasSplatLight },
              opacityAverage: { value: opacityAverage },
              transparencyMin: { value: 0 },
              emissiveAverage: { value: emissiveAverage },
              markerAverage: { value: 0 },
            }),
          );
        }
      }
      // marking as for the first interaction, with something marked: marking dims the rest (`MarkingPass`, dim)
      const markedScenes = listScenes.map((s) => Object.create(s, { markerAverage: { value: 0.5 } }) as Scene);
      const allItems = [...primitives, ...volumes];
      const collect: PrepareCollect = (pass, g, target, options) => {
        // the scene's own groups too: the pick helper plans with them
        const items =
          g === listPrimitives || g === scene.primitives
            ? primitives
            : g === listVolumes || g === scene.volumes
              ? volumes
              : g === scene || listScenes.includes(g as Scene) || markedScenes.includes(g as Scene)
                ? allItems
                : undefined;
        return items && renderer.collectSignatures(pass, items, target, options);
      };

      const b = createPrepareBuilder(graphics, renderer, collect);
      const cam = getCamera(props);
      const camera = getMonoCamera(props);
      // the passes with the props' renderer settings (the colour space, the lights)
      const propsRenderer = rendererFor(props);
      passes.draw.withTransparency(transparency, () => {
        for (let i = 0; i < listScenes.length; ++i) {
          for (const h of getOverlayVariants(helper)) {
            const ctx = {
              renderer: propsRenderer,
              camera: cam,
              scene: listScenes[i],
              helper: h,
              frame,
              output: parts.output,
              history: parts.history,
              effects: parts.effects,
              mayHaveOccluder,
            };
            // as `prepare` with the interaction
            const { illumination } = passes;
            if (illumination?.supported && props.illumination.enabled) {
              illumination.plan(b, { ...ctx, camera }, props);
            } else {
              if (multiSampleHelper && props.multiSample.mode !== 'off') {
                multiSampleHelper.plan(b, ctx, props);
              } else {
                passes.draw.plan(b, ctx, props);
              }
              // as `planFrame`: with the props' Hi-Z (e.g. the Mesoscale Explorer turns it on), built for the GPU's test
              // where the list has objects culled there
              hiZ.plan(b, camera, props.hiZ, culled);
            }
            if (options.interaction && MarkingPass.isEnabled(props.marking)) {
              passes.draw.plan(b, { ...ctx, scene: markedScenes[i] }, props, false, true);
            }
          }
        }
        if (options.interaction) pickHelper.plan(b, cam, frame);
      });
    }
    return gpuCulled;
  }

  /**
   * whether `s`'s objects are culled on the GPU with the raster's mode `mode`: those culled for the raster alone
   * (`rasterSpheres`) only where it takes them (`'on'`, `'only'`; `'auto'` from `AutoGpuCullingMinRasterSpheres`), on
   * the CPU otherwise
   */
  function isCulledOnGpu(s: ObjectSignature, mode: Canvas3DProps['renderer']['sphereRaster']) {
    if (!s.gpuCulled) return false;
    if (s.rasterSpheres === undefined) return true;
    const { graphics } = parts;
    if (mode === 'off' || !graphics.compute || !graphics.capabilities.atomicMinMax64) return false;
    return mode !== 'auto' || s.rasterSpheres >= AutoGpuCullingMinRasterSpheres;
  }

  /**
   * the per-vertex sampling's kernels where `list` has merged meshes, which may smooth a layer per vertex and instance
   * on the GPU where compute shaders run (their visual compiles them once it smooths; whether it does is not in the
   * signature), else compiled once such a visual is made; those of arena surfaces where it has merged ones
   */
  function prepareLayerSamplingOf(list: PrecompileList) {
    const arena = list.objects.some((s) => s.type === 'texture-mesh' && s.merged);
    const merged = arena || list.objects.some((s) => s.type === 'mesh' && s.merged);
    return merged ? prepareLayerSampling(parts.graphics, arena) : undefined;
  }

  function precompile(list: PrecompileList, propsList: readonly Canvas3DPrecompileProps[] = [{}]): Promise<void> {
    if (parts.contextLost) return Promise.resolve();
    const { graphics } = parts;
    const previous = precompileItems;
    precompileItems = new Map();
    try {
      planSignatures(list, propsList, precompileItems, previous, { interaction: true });
    } finally {
      // the last precompile's items no plan took over destroyed, also where planning threw part way
      for (const [key, item] of previous) {
        if (!precompileItems.has(key)) item.destroy();
      }
    }
    // the kernels too (the objects' culling, the sphere raster, the effects'): requested by the plans; the per-vertex
    // sampling's (not in the signature) apart
    return Promise.all([graphics.resources.pending.whenReady(), prepareLayerSamplingOf(list)]).then(() => {});
  }

  /**
   * Objects being built (`prepareObjects`): the requests until the caller awaits, planned together then, and
   * the program items of those planned, kept until each owner's objects were added and committed and are ready
   */
  let preparingObjects: Map<object, PrecompileList> | undefined;
  const preparedObjects: {
    owners: Set<object>;
    added: Set<object>;
    items: Map<string, ProgramItem>;
    time: number;
  }[] = [];
  let preparedObjectsTimer: ReturnType<typeof setTimeout> | undefined;

  function prepareObjects(owner: object, list: PrecompileList) {
    if (!parts.graphics.capabilities.parallelCompile || parts.contextLost || parts.disposed) return;
    if (list.objects.length === 0) return;
    if (!preparingObjects) {
      preparingObjects = new Map();
      // at the builder's first await: a timer could wait until a build that never yields to it is committed and drawn
      queueMicrotask(planPreparedObjects);
    }
    preparingObjects.set(owner, list);
  }

  /** the branches the live scene takes */
  function addSceneAverages(opacity: Set<number>, emissive: Set<number>) {
    if (parts.scene.opacityAverage < 1) opacity.add(0.5);
    if (parts.scene.emissiveAverage > 0) emissive.add(0.5);
  }

  function planPreparedObjects() {
    const requests = preparingObjects;
    preparingObjects = undefined;
    if (!requests || parts.disposed || parts.contextLost) return;
    const objects: ObjectSignature[] = [];
    requests.forEach((l) => objects.push(...l.objects));
    // the branches the objects and the scene they join take (not every one, as `precompile`): the frame's passes
    // with the current props; the interaction is the warm-up's, once they are drawn
    const opacity = new Set<number>();
    const emissive = new Set<number>([0]);
    for (const o of objects) {
      if (o.opaque) opacity.add(1);
      if (o.transparent) opacity.add(0.5);
      if (o.emissive) emissive.add(0.5);
    }
    addSceneAverages(opacity, emissive);
    if (opacity.size === 0) opacity.add(1);
    const reuse = new Map<string, ProgramItem>();
    for (const entry of preparedObjects) entry.items.forEach((item, key) => reuse.set(key, item));
    const items = new Map<string, ProgramItem>();
    planSignatures({ objects }, [{}], items, reuse, {
      interaction: false,
      opacity: [...opacity],
      emissive: [...emissive],
    });
    prepareLayerSamplingOf({ objects });
    // the items this request uses too move to it: with an earlier one's they could go before its owners are added
    for (const entry of preparedObjects) for (const key of items.keys()) entry.items.delete(key);
    preparedObjects.push({ owners: new Set(requests.keys()), added: new Set(), items, time: now() });
    // a build aborted or failed commits nothing
    preparedObjectsTimer ??= setTimeout(onPreparedObjectsTimer, PreparedObjectsMaxMs);
  }

  function onPreparedObjectsTimer() {
    preparedObjectsTimer = undefined;
    releasePreparedObjects();
    if (preparedObjects.length > 0) preparedObjectsTimer = setTimeout(onPreparedObjectsTimer, PreparedObjectsMaxMs);
  }

  function releasePreparedObjects() {
    const done: Map<string, ProgramItem>[] = [];
    for (let i = preparedObjects.length - 1; i >= 0; --i) {
      const entry = preparedObjects[i];
      if (entry.added.size < entry.owners.size && now() - entry.time < PreparedObjectsMaxMs) continue;
      done.push(entry.items);
      preparedObjects.splice(i, 1);
    }
    if (done.length === 0) return;
    // the committed objects hold the programs by then
    parts.graphics.resources.pending.whenReady().then(() => {
      for (const items of done) for (const item of items.values()) item.destroy();
    });
  }

  function markPreparedObjectsAdded(owner: object) {
    for (const entry of preparedObjects) {
      if (entry.owners.has(owner)) entry.added.add(owner);
    }
  }

  function destroyPreparedObjects() {
    preparingObjects = undefined;
    clearTimeout(preparedObjectsTimer);
    preparedObjectsTimer = undefined;
    for (const entry of preparedObjects) for (const item of entry.items.values()) item.destroy();
    preparedObjects.length = 0;
  }

  /** What frames with `likely` lack, its passes made where they were not */
  function collectLikely({ transparency, ...props }: Canvas3DPrecompileProps) {
    return parts.graphics.resources.collectCompiles(() => {
      if (!transparency) {
        planPrepare({ props });
        return;
      }
      // the live objects have the programs of the mode they are drawn with: their signatures planned, as `precompile`
      const opacity = new Set([1]);
      const emissive = new Set([0]);
      addSceneAverages(opacity, emissive);
      const items = new Map<string, ProgramItem>();
      try {
        planSignatures(getSceneSignatures(), [{ transparency }], items, undefined, {
          interaction: false,
          opacity: [...opacity],
          emissive: [...emissive],
        });
      } finally {
        // the context keeps the programs
        for (const item of items.values()) item.destroy();
      }
    });
  }

  const idle = createIdlePrecompile({
    isAtRest: () => !warmUpCancel && !parts.disposed && !parts.contextLost && isAtRest(),
    *getPlans() {
      const { graphics, passes, effects } = parts;
      const { draw } = passes;
      const likely = getLikelyProps(getLiveProps(), {
        effects: effects.all.filter((e) => e.programs.every((c) => graphics.isProgramSupported(c))),
        illumination: !!passes.illumination?.supported,
        transparency: draw.transparency,
        transparencies: (['wboit', 'dpoit', 'blended'] as const).filter((m) => draw.resolveTransparency(m) === m),
      });
      for (const l of likely) yield () => collectLikely(l);
    },
  });

  /** the scheduled warm-up, cancelled by `dispose` (it would plan a frame on the destroyed context) */
  let warmUpCancel: (() => void) | undefined;
  function scheduleWarmUp() {
    // not where a compile blocks (WebGL without the extension)
    if (parts.attribs.idlePrecompile && !parts.disposed && parts.graphics.capabilities.parallelCompile) idle.restart();
    if (warmUpCancel || !parts.attribs.warmUp || parts.disposed) return;
    const warmUp = () => {
      warmUpCancel = undefined;
      if (parts.disposed) return;
      // the frame's pipelines first, the interaction's once they are ready: compiling together, they share the
      // compiler's threads, and the frame waits for its own
      prepare().then(() => {
        if (!parts.disposed) prepare({ interaction: true });
      });
      scheduleTargetRelease();
    };
    if (typeof requestIdleCallback !== 'undefined') {
      const handle = requestIdleCallback(warmUp, { timeout: 1000 });
      warmUpCancel = () => cancelIdleCallback(handle);
    } else {
      const handle = setTimeout(warmUp, 0);
      warmUpCancel = () => clearTimeout(handle);
    }
  }

  return {
    prepare,
    prepareFrames,
    precompile,
    prepareObjects,
    markPreparedObjectsAdded,
    releasePreparedObjects,
    scheduleTargetRelease,
    scheduleWarmUp,
    cancelWarmUp: () => {
      warmUpCancel?.();
      warmUpCancel = undefined;
      idle.stop();
    },
    cancelIdlePrecompile: idle.stop,
    destroyItems: () => {
      destroyPrecompileItems();
      destroyPreparedObjects();
      for (const item of propsItems.values()) item.destroy();
      propsItems.clear();
    },
  };
}
