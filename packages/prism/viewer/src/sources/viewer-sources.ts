/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * Developed in collaboration with Anyfold <https://anyfold.ai/>
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Color } from '@molstar/core/util/color';
import { StateTransform } from '@molstar/core/state';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  Canvas3DParams,
  type Canvas3DProps,
  type DisplayRangeSetting,
  getPostprocessingParams,
} from '@molstar/graphics/canvas3d/canvas3d';
import { describeDisplayRange, getLightMode, type LightMode } from '@molstar/graphics/canvas3d/light-mode';
import type { EffectStatus } from '@molstar/graphics/canvas3d/effects/effect';
import { type EffectList, isScreenEffect } from '@molstar/graphics/canvas3d/effects/effect-list';
import { PostprocessingParams } from '@molstar/graphics/canvas3d/passes/postprocessing';
import { PassKinds } from '@molstar/graphics/canvas3d/passes/pass-set';
import { getUnsupportedReasons } from '@molstar/graphics/canvas3d/passes/supported-props';
import type { PluginContext } from '@molstar/plugin/context';
import type { ReadonlyState } from '@molstar/prism-ui/core';
import { EMPTY, merge, switchMap } from 'rxjs';
import { createInteractionSources, type InteractionSources } from './interaction.js';
import { createMarksSource, type MarksSource, type MarksView, marksView } from './marks.js';
import { structureNames } from './naming.js';
import { createPointerSources, type PointerSources } from './pointer.js';
import { createSettingsSources, type SettingsSources } from './settings.js';
import { fromBehavior, fromChanged, SourceScope, sameItems, scanList } from './state.js';
import { readStyleLayers, sameStyleLayers, type StyleLayerInfo } from './style-layers.js';
import { watchedState } from './watched.js';

// The viewer's sources (state.md §4): read-only states over the plugin, the only code besides `api/` that reads it.
// What views, view models, the API's results and the agent's account read. Built per area as each is built (plan).

/** The canvas as the viewer reads it; undefined headless (no canvas). */
export interface CanvasState {
  /** The background, `#rrggbb`. */
  readonly background: string;
  readonly transparentBackground: boolean;
  readonly illumination: boolean;
  /** The graphics backend drawing it (`webgpu`, `webgl2`, `webgl`). */
  readonly backend: string;
  /** The backends it can switch to (`canvas.backend`), the current one among them; one or none: no switch. */
  readonly backends: readonly string[];
  /**
   * The post-processing effects it draws, by id (`PluginContext.canvas3dEffects`): the settings of the others are not
   * shown, their values kept.
   */
  readonly effects: readonly string[];
  /**
   * The settings of the effects it draws that are not built in (an extension's), by id (`outsideEffectParams`): the
   * Canvas card's Effects section; the same object while the effects listed are the same.
   */
  readonly outsideEffects: PD.Params;
  /**
   * The settings of the listed underlays (`ScreenEffect.underlay`: an extension's background drawn by a shader), by id
   * (`underlayEffectParams`): the Canvas card's Background section, not its Effects section
   */
  readonly underlays: PD.Params;
  /**
   * The luminance of an underlay drawing (`ScreenEffect.luminance`: a shader background's preset tells it), where known:
   * what the chrome over the canvas follows in place of the background color (`CanvasBackgroundProps`)
   */
  readonly underlayLuminance: number | undefined;
  /**
   * The optional passes the context draws with, by kind (`PluginContext.canvas3dPasses`: `illumination`,
   * `multiSample`, `volume`, ...): the settings of the others are not shown
   */
  readonly passes: readonly string[];
  /**
   * Why the device can't draw a feature it can't, by feature (an effect's id, a pass's kind; `getUnsupportedReasons`):
   * its settings shown disabled, with the reason
   */
  readonly unsupported: Readonly<Record<string, string>>;
  /** The props themselves, for readers of other parts. */
  readonly props: Canvas3DProps;
  /** The canvas context's display range (`Canvas3DContext.Props.displayRange`): the light mode's, with `props` */
  readonly displayRange: DisplayRangeSetting;
  /** The display range in effect, said (`describeDisplayRange`): "HDR: on (this screen)", "HDR: not available (...)" */
  readonly hdr: string;
  /** The light mode the props and the display range make (`getLightMode`): `custom` where they are none of the presets */
  readonly light: LightMode;
}

/** A loaded structure, for the scene outline (`structure.get`) and the agent's account. */
export interface StructureInfo {
  /** Its state ref. */
  readonly ref: string;
  readonly label: string;
  /** The model's label (the entry id). */
  readonly model: string;
  readonly atoms: number;
  readonly residues: number;
  readonly chains: number;
  /** Its components, by label. */
  readonly components: readonly string[];
}

/** A running task (the status column). */
export interface TaskInfo {
  readonly id: number;
  readonly label: string;
  /** 0..1, or undefined when indeterminate. */
  readonly progress?: number;
  /** It holds the plugin (rendering an animation): an overlay with Cancel. */
  readonly overlay: boolean;
  readonly abort?: () => void;
}

export interface ViewerSources {
  readonly canvas: ReadonlyState<CanvasState | undefined>;
  readonly structures: ReadonlyState<readonly StructureInfo[]>;
  /** Nothing in the data tree. */
  readonly empty: ReadonlyState<boolean>;
  /** The plugin is updating or animating for a while (its busy flag). */
  readonly busy: ReadonlyState<boolean>;
  /** The plugin updates its state now (not debounced, as `busy` is): what `ViewerCore.state.working` follows. */
  readonly updating: ReadonlyState<boolean>;
  readonly tasks: ReadonlyState<readonly TaskInfo[]>;
  /** What is under the pointer: the hover label's lines, hover and click events. */
  readonly pointer: PointerSources;
  /** The selection mode, the picking level, the selection and the focus. */
  readonly interaction: InteractionSources;
  /** The file formats the plugin reads, by label (the drop area's hint): read when asked, so a lazy extension's are in. */
  readonly formats: readonly string[];
  /** The Settings tab's groups with their current values. */
  readonly settings: SettingsSources;
  /**
   * The style layers applied (color, transparency, glow, material, clipping; `style-layers.ts`): followed only while
   * subscribed, re-read once per animation frame, and only walked again when a layer cell changed.
   */
  readonly layers: ReadonlyState<readonly StyleLayerInfo[]>;
  /** A view's marks and hover on the scene (marks.md): in the 3D view and the sequence, never a history step. */
  readonly marks: MarksView;
  /**
   * Where the listed effects that tell it are, by id (`ScreenEffect.status`: a shader background compiling, its code's
   * errors): only those pending or failing; followed only while subscribed, re-read after the canvas's frames
   */
  readonly effectStatus: ReadonlyState<Readonly<Record<string, EffectStatus>>>;
}

/** The sources as the API's areas have them: the marks with their writers (`highlight`). */
export interface ApiSources extends ViewerSources {
  readonly marks: MarksSource;
}

/**
 * The sources as `viewer.sources` gives them: every one a state to read (api.md §6), the marks without their writers.
 * Getters stay getters (`formats` is read when asked).
 */
export function publicSources(sources: ApiSources): ViewerSources {
  return Object.create(sources, { marks: { value: marksView(sources.marks), enumerable: true } }) as ViewerSources;
}

/** The sources and their disposer, kept by whoever made them. */
export interface ViewerSourcesHost {
  readonly sources: ApiSources;
  dispose(): void;
}

export function createViewerSources(plugin: PluginContext): ViewerSourcesHost {
  const scope = new SourceScope();
  const canvas = fromChanged(
    scope,
    () => canvasState(plugin),
    merge(
      plugin.events.canvas3d.settingsUpdated,
      plugin.events.canvas3d.backendChanged,
      // the optional passes composed: their settings shown or not
      plugin.canvas3dPasses.changed,
      plugin.behaviors.canvas3d.initialized,
    ),
    (a, b) =>
      a === b ||
      (!!a &&
        !!b &&
        a.background === b.background &&
        a.transparentBackground === b.transparentBackground &&
        a.illumination === b.illumination &&
        a.backend === b.backend &&
        a.displayRange === b.displayRange &&
        a.hdr === b.hdr &&
        a.light === b.light &&
        sameItems(a.effects, b.effects) &&
        sameItems(a.passes, b.passes) &&
        sameReasons(a.unsupported, b.unsupported) &&
        // By value: `canvas3d.props` is a new object at each read, and `settingsUpdated` fires for a camera focus too;
        // the outside effects' values too (not of `Canvas3DParams`)
        PD.areEqual(Canvas3DParams, a.props, b.props) &&
        sameOutsideEffects(b.outsideEffects, a.props, b.props) &&
        a.underlays === b.underlays &&
        a.underlayLuminance === b.underlayLuminance &&
        sameOutsideEffects(b.underlays, a.props, b.props)),
  );
  const structures = fromChanged(
    scope,
    () => structureInfos(plugin),
    plugin.managers.structure.hierarchy.behaviors.selection,
    (a, b) => sameItems(a, b, sameStructure),
  );
  const empty = fromChanged(scope, () => isEmpty(plugin), plugin.state.data.events.changed);
  const busy = fromBehavior(scope, plugin.behaviors.state.isBusy);
  const updating = fromBehavior(scope, plugin.behaviors.state.isUpdating);
  const tasks = scanList<TaskEvent, TaskInfo>(
    scope,
    merge<TaskEvent[]>(plugin.managers.task.events.progress, plugin.managers.task.events.finished),
    (list, e: TaskEvent) => {
      if (!('progress' in e)) return list.filter((t) => t.id !== e.id);
      if (e.level === 'none') return list;
      const root = e.progress.root.progress;
      const info: TaskInfo = {
        id: e.id,
        label: root.message,
        ...(root.isIndeterminate ? {} : { progress: root.max > 0 ? root.current / root.max : undefined }),
        overlay: !!e.useOverlay,
        ...(root.canAbort ? { abort: () => plugin.managers.task.requestAbort(e.progress, 'Cancelled') } : {}),
      };
      const i = list.findIndex((t) => t.id === e.id);
      return i < 0 ? [...list, info] : list.map((t, j) => (j === i ? info : t));
    },
  );
  const pointer = createPointerSources(scope, plugin);
  const interaction = createInteractionSources(scope, plugin);
  const settings = createSettingsSources(plugin);
  const memo = {};
  // the canvas's frames (a compile settles, then the frame after draws), its settings, a new canvas
  const effectStatus = watchedState(
    () => effectStatuses(plugin),
    () => [
      plugin.events.canvas3d.settingsUpdated,
      plugin.events.canvas3d.backendChanged,
      plugin.behaviors.canvas3d.initialized.pipe(switchMap(() => plugin.canvas3d?.frameDrawn ?? EMPTY)),
    ],
    { compare: sameStatuses },
  );
  const layers = watchedState(
    () => readStyleLayers(plugin, memo),
    () => [plugin.state.data.events.changed, plugin.managers.structure.hierarchy.behaviors.selection],
    { compare: sameStyleLayers },
  );
  return {
    sources: {
      canvas,
      effectStatus,
      structures,
      empty,
      busy,
      updating,
      tasks,
      pointer,
      interaction,
      get formats() {
        return plugin.dataFormats.options.map(([, label]) => label);
      },
      settings,
      layers,
      marks: createMarksSource(scope, plugin),
    },
    dispose: () => scope.dispose(),
  };
}

type TaskEvent =
  | { id: number; level: 'none' | 'background'; useOverlay?: boolean; progress: import('@molstar/core/task').Progress }
  | { id: number };

/** The ids of the backends the plugin's context was created from, each once (WebGPU's sets list WebGL's too). */
export function graphicsBackendIds(plugin: PluginContext): readonly string[] {
  return Array.from(new Set(plugin.graphicsBackends.map((b) => b.id)));
}

/** The keys of the post-processing props that are built in: the passes' and the built-in effects' */
const BuiltInPostprocessing = new Set(Object.keys(PostprocessingParams));

/** Whether `id` is a post-processing key of an effect not built in (an extension's) */
export function isOutsideEffect(id: string) {
  return !BuiltInPostprocessing.has(id);
}

/** Whether the listed effect `id` is an underlay (`ScreenEffect.underlay`) */
function isUnderlay(effects: EffectList, id: string) {
  const effect = effects.get(id);
  return !!effect && isScreenEffect(effect) && !!effect.underlay;
}

const outsideEffectParamsCache = new WeakMap<
  EffectList,
  { version: number; params: PD.Params; underlays: PD.Params }
>();
function outsideEffectGroups(effects: EffectList) {
  const cached = outsideEffectParamsCache.get(effects);
  if (cached?.version === effects.version) return cached;
  const params: PD.Params = {};
  const underlays: PD.Params = {};
  for (const [id, param] of Object.entries(getPostprocessingParams(effects))) {
    if (!isOutsideEffect(id)) continue;
    if (isUnderlay(effects, id)) underlays[id] = param;
    else params[id] = param;
  }
  const entry = { version: effects.version, params, underlays };
  outsideEffectParamsCache.set(effects, entry);
  return entry;
}

/**
 * The settings of the listed effects not built in, by id, but the underlays (`underlayEffectParams`); the same object
 * while the list is unchanged
 */
export function outsideEffectParams(effects: EffectList): PD.Params {
  return outsideEffectGroups(effects).params;
}

/** The settings of the listed underlays, by id (the Background section's); the same object while the list is unchanged */
export function underlayEffectParams(effects: EffectList): PD.Params {
  return outsideEffectGroups(effects).underlays;
}

/**
 * The luminance of the first underlay that tells it with `props` (`ScreenEffect.luminance`: undefined where it is off)
 */
function underlayLuminanceOf(effects: EffectList, props: Canvas3DProps): number | undefined {
  const pp = props.postprocessing as Record<string, unknown>;
  for (const id of Object.keys(underlayEffectParams(effects))) {
    const effect = effects.get(id);
    const value = pp[id];
    if (!effect || !isScreenEffect(effect) || value === undefined) continue;
    const l = effect.luminance?.(value);
    if (l !== undefined) return l;
  }
  return undefined;
}

/**
 * The luminance of the underlay that shows (`CanvasState.underlayLuminance`), for a theme: none while an underlay waits
 * or fails (`ApiSources.effectStatus`: a shader background compiling, its code's errors), drawing nothing yet, so that
 * the theme follows the background's own colour then
 */
export function drawnUnderlayLuminance(
  canvas: Pick<CanvasState, 'underlays' | 'underlayLuminance'>,
  status: Readonly<Record<string, EffectStatus>>,
): number | undefined {
  if (canvas.underlayLuminance === undefined) return undefined;
  for (const id of Object.keys(canvas.underlays)) if (status[id]) return undefined;
  return canvas.underlayLuminance;
}

const NoStatus: Readonly<Record<string, EffectStatus>> = {};

/**
 * The statuses of the listed effects that tell one with the canvas's props (`ScreenEffect.status`), by id: those
 * pending or failing
 */
function effectStatuses(plugin: PluginContext): Readonly<Record<string, EffectStatus>> {
  const graphics = plugin.canvas3d?.graphics;
  const pp = plugin.canvas3d?.props.postprocessing as Record<string, unknown> | undefined;
  if (!graphics || !pp) return NoStatus;
  let out: Record<string, EffectStatus> | undefined;
  for (const effect of plugin.canvas3dEffects.screen) {
    const value = pp[effect.id];
    if (!effect.status || value === undefined) continue;
    const status = effect.status(graphics, value);
    if (status) (out ??= {})[effect.id] = status;
  }
  return out ?? NoStatus;
}

function sameStatuses(a: Readonly<Record<string, EffectStatus>>, b: Readonly<Record<string, EffectStatus>>) {
  if (a === b) return true;
  const keys = Object.keys(a);
  return keys.length === Object.keys(b).length && keys.every((k) => JSON.stringify(a[k]) === JSON.stringify(b[k]));
}

function sameReasons(a: Readonly<Record<string, string>>, b: Readonly<Record<string, string>>) {
  const keys = Object.keys(a);
  return keys.length === Object.keys(b).length && keys.every((k) => a[k] === b[k]);
}

/** Whether the values of the outside effects of `params` are the same in `a` and `b`; one not set only as not set */
function sameOutsideEffects(params: PD.Params, a: Canvas3DProps, b: Canvas3DProps) {
  const pa = a.postprocessing as Record<string, unknown>;
  const pb = b.postprocessing as Record<string, unknown>;
  for (const [id, param] of Object.entries(params)) {
    const va = pa[id];
    const vb = pb[id];
    if (va === undefined || vb === undefined ? va !== vb : !PD.isParamEqual(param, va, vb)) return false;
  }
  return true;
}

function canvasState(plugin: PluginContext): CanvasState | undefined {
  const props = plugin.canvas3d?.props;
  if (!props) return undefined;
  const displayRange = plugin.canvas3dContext?.props.displayRange ?? 'standard';
  return {
    background: Color.toHexStyle(props.renderer.backgroundColor),
    transparentBackground: !!props.transparentBackground,
    illumination: !!props.illumination?.enabled,
    backend: plugin.canvas3d?.graphics?.capabilities.backend ?? '',
    backends: graphicsBackendIds(plugin),
    effects: plugin.canvas3dEffects.ids,
    outsideEffects: outsideEffectParams(plugin.canvas3dEffects),
    underlays: underlayEffectParams(plugin.canvas3dEffects),
    underlayLuminance: underlayLuminanceOf(plugin.canvas3dEffects, props),
    passes: PassKinds.filter((k) => plugin.canvas3dPasses.has(k)),
    unsupported: plugin.canvas3d?.graphics
      ? getUnsupportedReasons(plugin.canvas3d.graphics, plugin.canvas3dEffects.all, plugin.canvas3dPasses)
      : {},
    props,
    displayRange,
    hdr: describeDisplayRange(displayRange, plugin.canvas3dContext),
    light: getLightMode(props, displayRange),
  };
}

function isEmpty(plugin: PluginContext): boolean {
  const tree = plugin.state.data.tree;
  return tree.children.get(StateTransform.RootRef).size === 0;
}

function structureInfos(plugin: PluginContext): StructureInfo[] {
  const list = plugin.managers.structure.hierarchy.current.structures;
  const names = structureNames(list);
  return list.map((s) => {
    const data = s.cell.obj?.data;
    const model = s.model?.cell.obj?.data;
    return {
      ref: s.cell.transform.ref,
      label: names.get(s.cell.transform.ref) ?? s.cell.transform.ref,
      model: model?.entryId ?? model?.label ?? '',
      atoms: data?.elementCount ?? 0,
      residues: data?.polymerResidueCount ?? 0,
      chains: data ? new Set(data.units.map((u) => u.chainGroupId)).size : 0,
      components: s.components.map((c) => c.cell.obj?.label ?? c.key ?? ''),
    };
  });
}

function sameStructure(a: StructureInfo, b: StructureInfo): boolean {
  return (
    a.ref === b.ref &&
    a.label === b.label &&
    a.atoms === b.atoms &&
    a.residues === b.residues &&
    a.chains === b.chains &&
    sameItems(a.components, b.components)
  );
}
