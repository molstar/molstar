/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The `canvas` feature (plugin › Canvas › Look and device): the look per view (`plugin.models.canvas`, `canvas.set`
// with the commit effect, a checkpoint level, the session's `look` per view), the background shown over it
// (`canvas.set-shown-background`, a view effect, and `look.behavior.background-follows-ui`, off, never over a set
// one), a reader's own look over both (`canvas.set-shown-look`), the device's settings (the `device` area of `plugin.models.settings`), what the attached canvas draws
// (`models.canvas.drawn`). Commands write the model; the model writes each attached view.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Canvas3DProps } from '@molstar/graphics/canvas3d/canvas3d-params';
import { derive } from '@molstar/core/reactive';
import { Color } from '@molstar/core/util/color';
import type { BehaviorParams, StructBehavior } from '../../behaviors/types.js';
import type { Cmd } from '../../commands/table.js';
import { PluginState } from '@molstar/engine/state';
import { runOrigin } from '../../commands/run-scope.js';
import type { StructCommand } from '../../commands/types.js';
import { optional, Unchanged } from '../../models/scene-edit.js';
import { codedError } from '../../reporting/errors.js';
import { type CanvasImages, canvasImages, lookImages, LookStateKey } from '../../security/canvas-owner.js';
import { securityPartOf } from '../security/index.js';
import { provideLooks } from '../../session/looks.js';
import { type BuiltInFeature, featureWithOptions, type StructFeature, type StructFeatureContext } from '../../spec.js';
import { DeviceParams, type DeviceSettings } from './device.js';
import { backendChoices, type CanvasBackend } from './backend.js';
import { AllLazyBackends } from './backends/lazy.js';
import {
  type CanvasLook,
  type CanvasLookPatch,
  type ColorValue,
  engineLook,
  LookEffectIds,
  lookOf,
  patchLook,
  pick,
  sameLook,
  type ShownEffect,
  ShownEffects,
  type ShownLook,
} from './look.js';
import { type CanvasDrawn, CanvasModel, HostScope } from './model.js';
import { PartLoading } from './part-loading.js';
import { type AnyCanvasPart, isEagerPart, isLazyPart } from './part.js';

export { type CanvasDrawn, CanvasModel } from './model.js';
export type { CanvasLook, CanvasLookPatch, ColorValue, ShownEffect, ShownLook } from './look.js';
export type { DeviceSettings } from './device.js';
export { type BackendChoice, backendsOf, type CanvasBackend } from './backend.js';
export type { AnyCanvasPart, CanvasPart, CanvasUse, LazyCanvasPart } from './part.js';

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /** The look, by section: one undo step (a slider's gesture coalesced to one). */
    'canvas.set': Cmd<{ view?: string; look: CanvasLookPatch }>;
    /** Drawn over the look's background, never saved, no undo step; `null` draws the look's own. */
    'canvas.set-shown-background': Cmd<{ view?: string; color: ColorValue | null }>;
    /**
     * A reader's own over the look: a plain background, an effect on or off. Never saved, no undo step, kept as steps
     * and sessions change the look under it. An item left out stays as it is; `null` takes it back.
     */
    'canvas.set-shown-look': Cmd<ShownLookArgs>;
  }
}

declare module '../../commands/types.js' {
  interface StructModels {
    /** The look per view and the background shown over it (plugin › Canvas › Look and device). */
    readonly canvas: CanvasModel;
  }
}

declare module '../../behaviors/types.js' {
  interface StructBehaviorTable {
    /** Off: the shown background follows the UI theme (never saved: the look keeps its own). */
    'look.behavior.background-follows-ui': { light: number; dark: number };
  }
}

/** `canvas.set-shown-look`'s arguments. */
export interface ShownLookArgs {
  view?: string;
  background?: ColorValue | null;
  effects?: Readonly<Partial<Record<ShownEffect, boolean | null>>> | null;
}

const DefaultView = 'main';
const Sections = new Set(Object.keys(engineLook()));
const Models = new WeakMap<object, CanvasModel>();

const toColor = (c: ColorValue) => (typeof c === 'string' ? Color.fromHexStyle(c) : (c as number));

/** `config.canvas.lookDefaults` as a look: the engine's, or a host's patch over it. */
export function lookDefaults(ctx: Pick<StructFeatureContext, 'config'>): CanvasLook {
  const d = ctx.config.canvas.lookDefaults;
  return d === 'engine' ? engineLook() : patchLook(engineLook(), d);
}

/**
 * A patch's sections and their items checked against the look's: an unknown name is refused with the allowed ones. The
 * effects' order is a map by effect id, each a number; with a canvas attached (`drawn`) an id it does not list is
 * unknown.
 */
function patchProblem(patch: CanvasLookPatch, drawn: CanvasDrawn | undefined) {
  const standard = engineLook();
  // the look's own item, no engine prop
  const look = { ...standard, background: { ...standard.background, own: false } } as unknown as Record<
    string,
    Record<string, unknown>
  >;
  const own = (patch as { background?: { own?: unknown } } | undefined)?.background?.own;
  if (own !== undefined && typeof own !== 'boolean') return 'Whether the background is set (`own`) is true or false';
  const code = 'struct.canvas.unknown-item';
  for (const [section, items] of Object.entries(patch ?? {})) {
    if (!Sections.has(section))
      return { message: `No look item "${section}"`, code, field: 'look', data: { allowed: [...Sections] } };
    if (section === 'effectOrder') {
      if (!items || typeof items !== 'object' || Array.isArray(items))
        return "The effects' order is a map by effect id, each a number";
      const bad = Object.entries(items).find(([, v]) => typeof v !== 'number' || !Number.isFinite(v));
      if (bad) return `The order of "${bad[0]}" is not a number`;
      const listed = drawn && Object.keys((drawn.order as PD.Group<PD.Params> | undefined)?.params ?? {});
      const unknown = listed && Object.keys(items).find((id) => !listed.includes(id));
      if (unknown)
        return { message: `No look item "effectOrder.${unknown}"`, code, field: 'look', data: { allowed: listed } };
      continue;
    }
    for (const item of Object.keys((items as object) ?? {}))
      if (!(item in look[section]))
        return {
          message: `No look item "${section}.${item}"`,
          code,
          field: 'look',
          data: { allowed: Object.keys(look[section]) },
        };
  }
  return undefined;
}

/** The look's own items, no engine prop, kept from `now` where the engine's props are read into it: the adaptive mark. */
function withAdaptive(marking: CanvasLook['marking'], now: CanvasLook['marking']): CanvasLook['marking'] {
  const { adaptive: _, ...rest } = marking;
  return 'adaptive' in now ? { ...rest, adaptive: now.adaptive } : rest;
}

/**
 * And whose the background is, and the effects' order: the person's or a session's, never an engine write's (a reset to
 * the defaults would write the listed effects' own order into the look: a change no one made).
 */
function withOwn(next: CanvasLook, now: CanvasLook): CanvasLook {
  const { effectOrder: _, ...rest } = next;
  const look = { ...rest, background: { ...next.background, own: now.background.own } };
  return now.effectOrder ? { ...look, effectOrder: now.effectOrder } : look;
}

/**
 * `next` with the background a snapshot's canvas says, and whose it is (plugin › Canvas › The shown background): the
 * canvas cannot tell a color it says from the same one shown over the look.
 */
function withSaid(next: CanvasLook, said: PluginState.Snapshot['canvas3d']): CanvasLook {
  if (said?.ownBackground === undefined) return next;
  const color = said.props?.renderer?.backgroundColor ?? next.background.color;
  return { ...next, background: { ...next.background, color, own: said.ownBackground } };
}

/** An effect's id among what the canvas draws (`CanvasDrawn`). */
const drawnId = (id: ShownEffect): string => (id === 'illumination' ? id : LookEffectIds[id]);

/** `look`, what of it names images made anew: an object of its own, whose images may be another's. */
const withOwnImages = (look: CanvasLook): CanvasLook => ({
  ...look,
  background: { ...look.background, style: { ...look.background.style } },
  lighting: { ...look.lighting, params: { ...look.lighting.params, environment: { ...lookImages(look).light } } },
});

/** What of `next` is not as in `now`. */
function changedIn(next: unknown, now: unknown): unknown {
  if (sameLook(next, now)) return undefined;
  if (!next || typeof next !== 'object') return next;
  return Object.entries(next).map(([k, v]) => changedIn(v, (now as Record<string, unknown> | undefined)?.[k]));
}

export function canvasCommands(ctx: StructFeatureContext): StructCommand[] {
  const model = ctx.models.canvas;
  const viewId = (args: { view?: string }) => {
    const id = args.view ?? DefaultView;
    if (id !== DefaultView) throw codedError('struct.view.not-found', `No view '${args.view}'`);
    return id;
  };

  /**
   * A person's background color is theirs, whatever color (plugin › Canvas › Look and device, The shown background): the
   * patch says so unless it says whose itself. Who asked as the runner reads it (a run with no origin, a row's
   * transaction, is a person's).
   */
  const theirs = (id: string, patch: CanvasLookPatch, options: Parameters<typeof runOrigin>[0]): CanvasLookPatch => {
    const b = patch.background;
    if (b?.color === undefined || b.own !== undefined) return patch;
    if (runOrigin(options) !== 'person' || model.backgroundSet(id).value) return patch;
    return { ...patch, background: { ...b, own: true } };
  };

  /** What of a view's look names images as the open gesture, or its group, found it. */
  const begun = new WeakMap<object, Map<string, CanvasImages>>();
  const imagesBefore = (id: string, now: CanvasImages): CanvasImages => {
    const turn = ctx.runs.turn();
    if (!turn) return now;
    let images = begun.get(turn);
    if (!images) begun.set(turn, (images = new Map()));
    if (!images.has(id)) images.set(id, now);
    return images.get(id)!;
  };

  const set: StructCommand<{ view?: string; look: CanvasLookPatch }> = {
    id: 'canvas.set',
    title: 'Set the look',
    category: 'Canvas',
    effect: 'commit',
    view: true,
    coalesce: 'canvas.set',
    params: () => ({ view: optional(PD.Text(DefaultView)), look: PD.Value<CanvasLookPatch>({}) }),
    check: (args) => patchProblem((args as { look: CanvasLookPatch }).look, model.drawn.value),
    async run(args, _c, _s, options) {
      const id = viewId(args);
      const now = model.committedLook(id).value;
      let next = patchLook(now, theirs(id, args.look, options));
      const isSame = sameLook(now, next);
      const said = lookImages(args.look);
      const saysImages = !!said.background || !!said.light;
      // (the same address named by another: the look is told again)
      if (saysImages && isSame) next = withOwnImages(next);
      // (a control sends a style whole: it names what its gesture changed, and nothing by putting back)
      const from = options.gesture === undefined ? undefined : imagesBefore(id, lookImages(now));
      const named = from
        ? {
            background: said.background && changedIn(said.background, from.background),
            light: said.light && changedIn(said.light, from.light),
          }
        : said;
      const isTaken = saysImages && model.names(id, next, named, from);
      if (isSame && !isTaken) return Unchanged('The look is already so');
      model.setLook(id, next);
      return { changed: true, message: isSame ? 'Read the image again' : 'Changed the look', label: 'Look' };
    },
  };

  const setShown: StructCommand<{ view?: string; color: ColorValue | null }> = {
    id: 'canvas.set-shown-background',
    title: 'Show a background',
    category: 'Canvas',
    effect: 'view',
    view: true,
    params: () => ({ view: optional(PD.Text(DefaultView)), color: PD.Value<ColorValue | null>(null) }),
    async run(args) {
      const id = viewId(args);
      const color = args.color === null ? undefined : toColor(args.color);
      if (model.pageBackground(id).value === color) return Unchanged('That background is shown already');
      model.setShown(id, color);
      return { changed: true, message: color === undefined ? "The look's background" : 'Background shown' };
    },
  };

  const setShownLook: StructCommand<ShownLookArgs> = {
    id: 'canvas.set-shown-look',
    title: 'Show another look',
    category: 'Canvas',
    effect: 'view',
    view: true,
    params: () => ({
      view: optional(PD.Text(DefaultView)),
      background: optional(PD.Value<ColorValue | null>(null)),
      effects: optional(PD.Value<NonNullable<ShownLookArgs['effects']> | null>(null)),
    }),
    check: (args) => {
      const effects = (args as ShownLookArgs).effects ?? {};
      const unknown = Object.keys(effects).find((id) => !ShownEffects.includes(id as ShownEffect));
      if (unknown === undefined) return undefined;
      return {
        message: `No effect "${unknown}" to show`,
        code: 'struct.canvas.unknown-item',
        field: 'effects',
        data: { allowed: [...ShownEffects] },
      };
    },
    async run(args) {
      const id = viewId(args);
      const now = model.shownLook(id).value;
      const { background: b, effects: e } = args;
      const background = b === undefined ? now.background : b === null ? undefined : toColor(b);
      const merged = e === null ? {} : { ...now.effects, ...e };
      const effects = Object.fromEntries(Object.entries(merged).filter(([, on]) => typeof on === 'boolean'));
      const next: ShownLook = {
        ...(background === undefined ? {} : { background }),
        ...(Object.keys(effects).length ? { effects } : {}),
      };
      if (sameLook(now, next)) return Unchanged('It is shown so already');
      model.setShownLook(id, next);
      return { changed: true, message: Object.keys(next).length ? 'Shown over the look' : 'The look as it is' };
    },
  };

  return [set, setShown, setShownLook];
}

/**
 * `look.behavior.background-follows-ui` (off; a host's option, never in the default composition): the shown background
 * follows `models.settings.uiTheme`; the look keeps its own, so the picture saved is the same for every viewer.
 */
export const BackgroundFollowsUi: StructBehavior<BehaviorParams<'look.behavior.background-follows-ui'>> = {
  id: 'look.behavior.background-follows-ui',
  label: 'Background follows the UI theme',
  description:
    "Show a white background in a light UI and a black one in a dark UI, unless the look's background was set",
  params: { light: PD.Color(Color(0xffffff)), dark: PD.Color(Color(0x000000)) },
  enabled: false,
  triggers: [{ state: 'settings' }, { state: 'canvas' }],
  register(ctx, params) {
    let p = params;
    let theme: 'light' | 'dark' = 'light';
    // a background the person set (`models.canvas.backgroundSet`, any color) is kept: the theme's shows over the
    // look's otherwise (plugin › Canvas › The shown background)
    let own = false;
    const show = () =>
      void ctx.run('canvas.set-shown-background', { color: own ? null : theme === 'dark' ? p.dark : p.light });
    ctx.state<'light' | 'dark'>(
      'settings',
      (m) => m.settings.uiTheme,
      (t) => {
        theme = t;
        show();
      },
    );
    ctx.state<boolean>(
      'canvas',
      (m) => m.canvas.backgroundSet(),
      (set) => {
        if (set === own) return;
        own = set;
        show();
      },
    );
    return {
      update: (next) => {
        p = next;
        show();
      },
      // its runs end with it (the signal aborts): the look's own background shows again directly, as the command would
      unregister: () => ctx.models.canvas.setShown(undefined, undefined),
    };
  },
};

/** The device's settings: their own area of the settings model. */
const DeviceArea = 'device';

export interface CanvasOptions {
  /**
   * The post-processing effects and optional passes the canvas draws with (plugin › Canvas › Parts), each the part
   * (`features/canvas/parts/<id>`) or its lazy loader (`features/canvas/parts/lazy`), an id once. Default none.
   */
  readonly parts?: readonly AnyCanvasPart[];
  /**
   * The graphics backends a page's canvas may draw with, in the order tried (plugin › Canvas › Backends), each from the
   * start (`features/canvas/backends/webgpu`, `…/webgl`) or its lazy loader (`features/canvas/backends/lazy`). None
   * listed: both, lazy (a canvas draws with one in any case).
   */
  readonly backends?: readonly CanvasBackend[];
}

function canvasFeature(options: CanvasOptions = {}): StructFeature {
  const parts = options.parts ?? [];
  const lazyParts = parts.filter(isLazyPart);
  const backends = options.backends?.length ? options.backends : AllLazyBackends;
  return {
    id: 'canvas',
    title: 'Canvas',
    settings: DeviceParams,
    settingsArea: DeviceArea,
    // the parts whose code is here (the engine's canvas draws those its registry lists, none else): the lazy ones join them
    engine: { registry: parts.filter(isEagerPart).map((p) => p.entry) },
    models(ctx) {
      const owner = securityPartOf(ctx.config)?.canvas;
      const model = new CanvasModel(() => lookDefaults(ctx), DefaultView, backends, owner);
      // a look's open edit is every reader's look at once; the engine draws the committed one (plugin › Models › Overlay)
      model.attach(ctx.commands.transactions, () => ctx.commands as never);
      Models.set(ctx.config, model);
      return { canvas: model };
    },
    commands: canvasCommands,
    behaviors: [BackgroundFollowsUi],
    init(ctx) {
      const model = Models.get(ctx.config)!;
      const { engine } = ctx;
      const owner = securityPartOf(ctx.config)?.canvas;
      const device = () => ({ ...PD.getDefaultValues(DeviceParams), ...ctx.settings[DeviceArea] }) as DeviceSettings;
      // what writes a view loads with the first view (a plugin with no view never needs it); settle waits for it
      let props: Promise<typeof import('./view-props.js')> | undefined;
      /** The view code once loaded: what the canvas draws is read at once then (an event's step sees it). */
      let loaded: typeof import('./view-props.js') | undefined;
      let pending = 0;
      const changed = new Set<() => void>();
      let joining = false;
      const loading = new PartLoading(lazyParts, {
        // the engine tells its settings changed: no one's write of the canvas, so nothing of it is read into the look
        register: (entry) => {
          joining = true;
          try {
            return engine.register(entry);
          } finally {
            joining = false;
          }
        },
        joins: (kind) => {
          const v = ctx.views.value[0]?.canvas;
          if (!v) return false;
          return kind === 'effect'
            ? (v.canvas3d as { effects?: unknown }).effects === engine.canvas3dEffects
            : (v.context as { passes?: { set?: unknown } } | undefined)?.passes?.set === engine.canvas3dPasses;
        },
        report: (issue) => ctx.report(issue),
        changed: () => {
          refreshDrawn();
          for (const fn of changed) fn();
        },
      });
      model.setReady((look, image) => loading.ready({ look, device: device(), image }));
      /** The look the view draws at this moment: a reader's own illumination waits while something plays. */
      const nowDrawn = (): CanvasLook => {
        const look = model.drawnLook(DefaultView).value;
        return model.illuminationWaits.value ? { ...look, illumination: { ...look.illumination, on: false } } : look;
      };
      /** The lazy parts the view draws with, started: none while there is no view (a headless plugin fetches nothing). */
      const loadParts = () => loading.follow({ look: model.drawnLook(DefaultView).value, device: device() });
      const viewProps = <T>(f: (m: typeof import('./view-props.js')) => T) => {
        pending += 1;
        props ??= import('./view-props.js').then((m) => (loaded = m));
        return props.then(f).finally(() => {
          pending -= 1;
          for (const fn of changed) fn();
        });
      };
      // the model writes the view: its look (over what the canvas has, so the device's props stay), the shown background
      const draw = () => {
        if (!engine.canvas3d) return;
        void viewProps(({ propsOfLook }) => {
          const c = engine.canvas3d;
          if (!c) return;
          const p = propsOfLook(nowDrawn(), c.props);
          const shown = model.shownBackground(DefaultView).value;
          const mark = model.shownMark.value;
          if (shown !== undefined) p.renderer = { ...p.renderer, backgroundColor: Color(shown) };
          if (mark) {
            const { selectEdgeColor, ...r } = mark;
            p.renderer = { ...p.renderer, ...(r as object) };
            p.marking = { ...p.marking, selectEdgeColor: Color(selectEdgeColor) };
          }
          // (the canvas keeps an image as long as its address is the same)
          if (model.takeReadAgain()) {
            const off = { name: 'off', params: {} } as const;
            c.setProps({ postprocessing: { background: { variant: off } } as never, renderer: { environment: off } });
          }
          c.setProps(p);
          owner?.drawn(canvasImages({ props: c.props }));
        });
      };
      /** The reader's own alone, over what the engine wrote of a transition's frame (its settings are told later). */
      const drawShown = () => {
        const c = engine.canvas3d;
        const over = c && shownProps(nowDrawn(), c.props);
        if (over) c.setProps(over);
      };
      /** What the reader has something over, as `look` has it; none: nothing is over it. */
      const shownProps = (look: CanvasLook, now: Canvas3DProps) => {
        const { background, effects } = model.shownLook(DefaultView).value;
        const ids = [...(background === undefined ? [] : ['background']), ...Object.keys(effects ?? {})];
        return loaded && ids.length ? loaded.propsOfLook(pick(look, ids) as CanvasLookPatch, now) : undefined;
      };
      model.setRefining(() => engine.canvas3d?.accumulation);
      model.setLookProps(() => {
        const props = engine.canvas3d?.props;
        const own = props && shownProps(model.committedLook(DefaultView).value, props);
        return own && loaded!.applyProps(props, own);
      });
      const applyDeviceNow = () => {
        const v = ctx.views.value[0];
        if (v)
          void viewProps(({ applyDevice }) =>
            applyDevice(v.canvas.canvas3d, v.canvas.context, device(), v.canvas.text ?? true),
          );
      };
      /** The helper as the page has it, alone: what else is on the canvas (a scene's own spin) stays. */
      const place = () => {
        const v = ctx.views.value[0];
        const { color } = model.committedLook(DefaultView).value.background;
        const ground = model.shownBackground(DefaultView).value ?? toColor(color);
        const page = { raise: model.helperRaise.value, scale: model.scaleOnPage.value, ground };
        if (v) void viewProps(({ placeHelper }) => placeHelper(v.canvas.canvas3d, page));
      };
      // what the attached canvas draws (its effects, its passes, what the device cannot draw, the display range in
      // effect): made again as they change (plugin › Canvas › Look and device)
      let drawnView: unknown;
      const refreshDrawn = () => {
        const v = ctx.views.value[0];
        drawnView = v;
        if (!v) return model.setDrawn(undefined);
        const read = ({ drawnOf }: typeof import('./view-props.js')) => {
          if (drawnView !== v) return;
          const joins = { effects: engine.canvas3dEffects, passes: engine.canvas3dPasses, parts: loading };
          model.setDrawn({
            ...drawnOf(v.canvas.canvas3d, v.canvas.context, device().displayRange, joins),
            backends: backendChoices(backends),
          });
        };
        // read at once once the view code is in: the engine tells a new backend and its settings in one step, and the
        // settings' handler reads what the new device draws
        if (loaded) read(loaded);
        else void viewProps(read);
      };
      let drawnSubs: { unsubscribe(): void }[] = [];
      const followDrawn = () => {
        for (const s of drawnSubs) s.unsubscribe();
        drawnSubs = [];
        const v = ctx.views.value[0];
        if (v) {
          const effects = (v.canvas.canvas3d as { effects?: { changed: Subscribable } }).effects;
          const context = v.canvas.context as { passes?: { set?: { changed: Subscribable } }; changed?: Subscribable };
          for (const s of [effects?.changed, context?.passes?.set?.changed, context?.changed])
            if (s) drawnSubs.push(s.subscribe(refreshDrawn));
          // every screen change (the context tells one only while its range is automatic): what is in effect said again
          const screen = typeof matchMedia === 'function' ? matchMedia('(dynamic-range: high)') : undefined;
          if (screen?.addEventListener) {
            screen.addEventListener('change', refreshDrawn);
            drawnSubs.push({ unsubscribe: () => screen.removeEventListener('change', refreshDrawn) });
          }
        }
        refreshDrawn();
      };
      const offs: (() => void)[] = [
        () => {
          for (const s of drawnSubs) s.unsubscribe();
        },
        ctx.settle.add({
          collect: (out) => {
            if (pending) out.push({ kind: 'lazy', label: 'canvas: the look written to the view' });
            for (const id of loading.loading) out.push({ kind: 'lazy', label: `canvas: ${id}` });
          },
          onChange: (fn) => {
            changed.add(fn);
            return () => changed.delete(fn);
          },
        }),
      ];
      const sub = (s: { unsubscribe(): void }) => offs.push(() => s.unsubscribe());
      sub(model.drawnLook(DefaultView).subscribe(draw));
      sub(model.drawnLook(DefaultView).subscribe(loadParts));
      sub(model.shownBackground(DefaultView).subscribe(draw));
      sub(model.shownMark.subscribe(draw));
      let isPlaying = false;
      // (a step's animation plays on the story's own clock, never the engine's; no story composed, no model)
      const steps = ctx.models.snapshots as typeof ctx.models.snapshots | undefined;
      const wait = () => {
        const isTurning = (engine.canvas3d?.props.trackball.animate.name ?? 'off') !== 'off';
        const isReaders = model.shownLook(DefaultView).value.effects?.illumination === true;
        model.setIlluminationWaits(isReaders && (isPlaying || isTurning || !!steps?.transitionPlaying.value));
      };
      sub(
        engine.behaviors.state.isAnimating.subscribe((playing) => {
          isPlaying = playing;
          wait();
        }),
      );
      if (steps) sub(steps.transitionPlaying.subscribe(wait));
      sub(model.shownLook(DefaultView).subscribe(wait));
      sub(model.illuminationWaits.subscribe(draw));
      sub(model.helperRaise.subscribe(place));
      sub(model.scaleOnPage.subscribe(place));
      // its inks are read on what is behind it
      sub(derive(model.committedLook(DefaultView), (l) => l.background.color).subscribe(place));
      sub(model.shownBackground(DefaultView).subscribe(place));
      let attached = 0;
      sub(
        ctx.views.subscribe((views) => {
          if (views.length > attached) {
            applyDeviceNow();
            place();
            draw();
            // nothing is drawn with the engine's defaults: the first frame has the look, the device's settings, its background
            views[0]?.canvas.canvas3d.holdFrames?.(
              viewProps(() => {}),
              10_000,
            );
            loadParts();
          }
          if (views[0] !== drawnView) followDrawn();
          attached = views.length;
        }),
      );
      // the engine's own writes of the view's props (a snapshot step's canvas, the MolViewSpec runtime's reset) are the
      // look's: the model follows them, so it stays the one owner (what is saved, undone and drawn again); the shown
      // background stays the model's (plugin › Canvas › Look and device)
      // a snapshot's props as it says them, told just before they are written: what of the look they are is known then,
      // also where they are what the reader has over it
      let said: PluginState.Snapshot['canvas3d'];
      sub(
        engine.state.snapshotCanvas.subscribe((canvas3d) => {
          if (!engine.canvas3d) return;
          said = canvas3d;
          void Promise.resolve().then(drawShown);
        }),
      );
      sub(
        ctx.canvasEvents.subscribe((e) => {
          // a new graphics context (another backend, a restore) draws what its device can
          if (e.kind === 'backend' || e.kind === 'context-restored') refreshDrawn();
          // (a scene that spins or no longer does)
          if (e.kind === 'settings') wait();
          if (e.kind !== 'settings' || !engine.canvas3d || joining) return;
          // what the canvas draws now (another device may have come with this step's backend)
          if (loaded) refreshDrawn();
          const now = model.committedLook(DefaultView).value;
          const read = lookOf(engine.canvas3d.props);
          const over = model.shownLook(DefaultView).value;
          const isOver = over.background !== undefined || !!over.effects;
          const told =
            isOver && said?.props && loaded
              ? loaded.lookWithProps(now, PluginState.canvasPropsOf(engine, said))
              : undefined;
          const step = said;
          said = undefined;
          const shown = model.shownBackground(DefaultView).value;
          // the shown color on the view is the model's own draw; another is the engine's write, drawn over again
          const own = shown !== undefined && read.background.color === shown;
          let next = own ? { ...read, background: { ...read.background, color: now.background.color } } : read;
          // the same of what the reader has over the look
          if (over.background !== undefined) next = { ...next, background: (told ?? (own ? now : read)).background };
          let isLost = false;
          const drawnLook = nowDrawn();
          for (const [key, on] of Object.entries(over.effects ?? {})) {
            const id = key as ShownEffect;
            const isOwn = read[id]?.on === on && (!on || sameLook(read[id], drawnLook[id]));
            next = { ...next, [id]: (told ?? (isOwn ? now : read))[id] };
            isLost ||= read[id]?.on !== on && !model.drawn.value?.unsupported[drawnId(id)];
          }
          const { effectOrder: written } = next;
          // the shown mark is the model's own draw too
          if (model.shownMark.value) next = { ...next, marking: now.marking };
          // the look's own items, no engine prop: kept as they are (the adaptive mark)
          else next = { ...next, marking: withAdaptive(next.marking, now.marking) };
          next = withSaid(withOwn(next, now), step);
          // the look's order drawn again over another the write put on the canvas
          const order = !sameLook(written ?? {}, now.effectOrder ?? {});
          const drawn = model.drawn.value;
          // an effect this device cannot draw reads off whatever was asked (the engine turns it off): the look's kept
          if (drawn)
            for (const [section, id] of Object.entries(LookEffectIds))
              if (drawn.unsupported[id]) next = { ...next, [section]: now[section as keyof typeof LookEffectIds] };
          if (!sameLook(now, next)) model.setLook(DefaultView, next);
          else if ((shown !== undefined && !own) || order || isLost) draw();
        }),
      );
      /** The look a step's canvas props say, over `now` as the engine writes them. */
      const lookOfStep = (
        m: typeof import('./view-props.js'),
        now: CanvasLook,
        { canvas3d, camera }: Pick<PluginState.Snapshot, 'canvas3d' | 'camera'>,
      ) => {
        const props = { ...(canvas3d && PluginState.canvasPropsOf(engine, canvas3d)) };
        // with a camera of its own, as the engine does (`PluginState.setSnapshot`)
        if (camera?.current || camera?.focus)
          for (const k of ['camera', 'cameraClipping', 'cameraFog'] as const) delete props[k];
        const read = m.lookWithProps(now, props);
        return withSaid(withOwn({ ...read, marking: withAdaptive(read.marking, now.marking) }, now), canvas3d);
      };
      // an engine snapshot's canvas props (a MolViewSpec's) with no canvas to take them: the look's too, so the view
      // attached later draws them (plugin › Canvas › Look and device); within the step of the run that applied it
      let taking: Promise<void> | undefined;
      sub(
        ctx.engineSnapshotApplied.subscribe(({ canvas3d, camera }) => {
          if (engine.canvas3d || !canvas3d?.props) return;
          const by = owner?.ownersOf(canvasImages(canvas3d));
          taking = viewProps((m) => {
            const now = model.committedLook(DefaultView).value;
            const next = lookOfStep(m, now, { canvas3d, camera });
            if (!sameLook(now, next)) model.setLook(DefaultView, next, by);
          });
        }),
      );
      offs.push(
        ctx.runs.finish(async () => {
          await taking;
          taking = undefined;
        }),
      );
      // without the settings feature the device keeps its defaults
      const settings = ctx.models.settings as typeof ctx.models.settings | undefined;
      if (settings)
        sub(
          settings.group(DeviceArea).subscribe(() => {
            applyDeviceNow();
            loadParts();
            // the display range asked: what is in effect said again
            refreshDrawn();
          }),
        );
      /**
       * The story's step shown last that said the look, by an object of each showing: what no undo takes back. One a
       * commit shows (a load's first) is that commit's, undone with it.
       */
      let stepShown: object | undefined;
      /** The one shown as a checkpoint was taken: no part of the document. */
      const stepOf = new WeakMap<object, object>();
      const showsStep = () => {
        if (!ctx.runs.scope()) stepShown = {};
      };
      sub(
        ctx.engineSnapshotApplied.subscribe(({ canvas3d }) => {
          if (canvas3d?.props) showsStep();
        }),
      );
      offs.push(
        ctx.checkpoint.add({
          id: 'canvas',
          revision: () => model.revision,
          checkpoint: () => {
            const looks = { ...model.all() };
            if (stepShown) stepOf.set(looks, stepShown);
            return looks;
          },
          restore: (saved, isMove) => {
            const looks = saved as Readonly<Record<string, CanvasLook>>;
            const step = stepOf.get(looks);
            // a change made on another step of the story undone: the step shown keeps its background
            if (isMove && stepShown && step !== stepShown) {
              const { background } = model.committedLook(DefaultView).value;
              model.restore({ ...looks, [DefaultView]: { ...looks[DefaultView], background } });
              return;
            }
            stepShown = step;
            model.restore(looks);
          },
          // another scene: its story's steps are none of this one's
          ofScene: () => {
            stepShown = undefined;
            return () => {};
          },
        }),
      );
      let shownStep = 0;
      // a snapshot step keeps the look (never the device) and shows it through the model
      offs.push(
        engine.state.registerCustomState(LookStateKey, {
          get: () => model.all(),
          set: async (saved) => {
            const step = ++shownStep;
            if (!saved || typeof saved !== 'object') return;
            showsStep();
            // over the defaults, as `session.open` does: a step saved before an item (the mark tones) shows the
            // defaults' (a host's `config.canvas.lookDefaults`), never the item the view had before
            const looks: Record<string, CanvasLook> = {};
            // whose the step's images were as it was listed
            const by = owner?.ownersOf(lookImages((saved as Record<string, unknown>)[DefaultView]), HostScope);
            for (const [id, look] of Object.entries(saved as Readonly<Record<string, CanvasLookPatch>>))
              looks[id] = patchLook(lookDefaults(ctx), look);
            // shown with what it draws with, unless another step was shown meanwhile; one that fails is reported
            if (looks[DefaultView]) await model.ready({ look: looks[DefaultView] }).catch(() => {});
            if (step === shownStep) model.restore(looks, by);
          },
        }),
      );
      // the session's `look` per view: the look, never the device (plugin › Canvas › Look and device)
      offs.push(
        provideLooks(engine, {
          read: () => model.all(),
          ready: async (steps) => {
            if (steps.some((s) => s.canvas3d?.props)) await viewProps(() => {});
          },
          ofStep: (step) => {
            // (a step of this plugin has its look already)
            if (!loaded || !step.canvas3d?.props || step.custom?.[LookStateKey]) return step.custom;
            const look = lookOfStep(loaded, model.committedLook(DefaultView).value, step);
            return { ...step.custom, [LookStateKey]: { [DefaultView]: look } };
          },
          checked: async (step) => {
            const looks = step.custom?.[LookStateKey];
            const frames = step.transition?.frames;
            if (looks === undefined && !frames?.some((f) => f.canvas3d)) return step;
            const { fittedCanvas, fittedLook } = await import('./look-of-file.js');
            const isMap = looks && typeof looks === 'object';
            const kept = isMap ? Object.entries(looks).map(([id, look]) => [id, fittedLook(look)]) : [];
            return {
              ...step,
              ...(looks === undefined
                ? {}
                : { custom: { ...step.custom, [LookStateKey]: isMap ? Object.fromEntries(kept) : undefined } }),
              ...(frames
                ? {
                    transition: {
                      ...step.transition,
                      frames: frames.map((f) =>
                        f.canvas3d ? { ...f, canvas3d: fittedCanvas(f.canvas3d, engine.canvas3dEffects) } : f,
                      ),
                    },
                  }
                : {}),
            };
          },
          apply: async (id, given) => {
            // (what a file says, checked: an engine props object, a v5 session's, is read as its look items)
            const { fittedLook } = await import('./look-of-file.js');
            const own = isLook(given);
            const saved = fittedLook(own ? given : await viewProps(({ lookOfProps }) => lookOfProps(given as never)));
            // (what it lacks, a background or a light, it opens with as the host's defaults have it)
            const by = owner?.ownersOf(lookImages(saved), HostScope);
            // an engine props object (a translated session): its look items only, the device's dropped
            const look = patchLook(lookDefaults(ctx), saved);
            // what it draws with loaded first, so it opens as it was saved; one that fails is reported, the look kept
            await model.ready({ look }).catch(() => {});
            if (own) model.restore({ [id]: look }, by);
            else model.setLook(id, look, by);
          },
        }),
      );
      return () => {
        for (const off of offs.reverse()) off();
        loading.dispose();
        Models.delete(ctx.config);
      };
    },
  };
}

export const CanvasFeature: BuiltInFeature<CanvasOptions> = featureWithOptions<CanvasOptions>(
  canvasFeature(),
  {
    parts: optional(PD.Value<readonly AnyCanvasPart[]>([])),
    backends: optional(PD.Value<readonly CanvasBackend[]>(AllLazyBackends)),
  },
  (_, o) => canvasFeature(o),
);

type Subscribable = { subscribe(f: () => void): { unsubscribe(): void } };

/** A look by section (a session of this plugin), not an engine props object (an older or translated one). */
function isLook(v: unknown): v is CanvasLookPatch {
  return !!v && typeof v === 'object' && 'background' in v && 'lighting' in v;
}

export { CanvasFeature as Canvas };
