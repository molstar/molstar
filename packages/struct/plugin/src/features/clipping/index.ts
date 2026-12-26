/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `clipping` feature (plugin › Tools › Clipping): cuts through the representations a target reaches, written into
// those representations' own params (the engine's tree is the record, so a clip set by code or a file shows too), read
// back as cuts. A cut is addressed by its tag. Each run is one step; `clipping.update` coalesces a drag.

import type { StateObjectCell } from '@molstar/core/state';
import { Clip } from '@molstar/core/util/clip';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { RepresentationClip } from '@molstar/engine/state/helpers/representation-clip';
import { type ClipVolumesProps, ClipVolumesShape3D } from '@molstar/engine/state/transforms/shape/clip-volumes';
import type { Cmd } from '../../commands/table.js';
import { PluginsOwn, type StructCommand } from '../../commands/types.js';
import { checkArgs } from '@molstar/ui/commands/validate';
import { paramFields } from '@molstar/ui/forms/param-fields';
import { Changed, optional, sameValue, Unchanged } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { TargetInput } from '../../selection/types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { addCommand } from './add.js';
import {
  cell,
  changed,
  clippable,
  cutOf,
  cuts,
  followDrawing,
  placement,
  selected,
  somethingLoaded,
  state,
  typeOf,
  under,
  write,
} from './context.js';
import { kindOf, readMeasurement } from '../measurement/read.js';
import { ClipDrawTool } from './draw.js';
import { ClipHandles, ClipTool } from './handles.js';
import { keepWholeCommands } from './keep-whole.js';
import {
  type ClippableInfo,
  type CutDrawing,
  type CutInfo,
  type CutParams,
  DrawingParams,
  draw,
  drawnSphere,
  ShapeLabels,
} from './params.js';
import {
  type ClipSettings,
  ClippingModel,
  type ClipSettingsPatch,
  getSettingsCommand,
  settingsCommand,
} from './settings.js';
import { targetRefusal } from '../selection/index.js';
import {
  type Cut,
  type CutPlace,
  type CutShape,
  clippableCells,
  coneAngle,
  findCuts,
  rotated,
  shapeAxis,
  twistOf,
} from './cuts.js';
import { redactText } from '../../security/text.js';

export type { ClippingConfig } from './config.js';
export type { ClippableInfo, CutDrawing, CutInfo, CutParams } from './params.js';
export type { ClipSettings, ClipSettingsPatch, CutField } from './settings.js';
export { ClippingModel } from './settings.js';
export { applyToCut, ClipTool, cutPose, dragParams } from './handles.js';
export { ClipDrawTool, drawnCut, type DrawFrame, onPlane } from './draw.js';
export { ClippingConfigDefaults } from './config.js';

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /**
     * `node`: the representations under a node (a component, a volume) in place of a target; `everything`: every one;
     * `types`: only those types; `keepWhole`: the target's atoms kept whole against the new cut; `place`: a cut that
     * keeps a part (`slab`: a box through the target facing the viewer; `around`: a sphere, or the closed shape
     * `params.shape` names, around the target); `drawn` a cut drawn on the view (its press and release, CSS px).
     */
    'clipping.add': Cmd<
      {
        target?: TargetInput;
        node?: Ref;
        everything?: boolean;
        types?: readonly string[];
        keepWhole?: boolean;
        place?: CutPlace;
        params?: CutParams;
        drawn?: { readonly from: readonly [number, number]; readonly to: readonly [number, number] };
      },
      { ref: Ref }
    >;
    /** The cut on (or off) these representations, one step; never off the last (remove it instead). */
    'clipping.apply': Cmd<{ ref: Ref; representations: readonly Ref[]; on: boolean }>;
    'clipping.settings': Cmd<ClipSettingsPatch, ClipSettings>;
    'clipping.get-settings': Cmd<Record<never, never>, ClipSettings>;
    /** The representations a cut can be on (of the target's structures; none: every one), each its type and name. */
    'clipping.representations': Cmd<{ target?: TargetInput }, readonly ClippableInfo[]>;
    /** The drag in progress undone (Escape during a drag); the tool stays on. A view. */
    'clipping.cancel-drag': Cmd<Record<never, never>>;
    /** The cut whose handles show (the clip tool's start; none: hidden). A view. */
    'clipping.handles': Cmd<{ ref?: Ref }>;
    'clipping.update': Cmd<{ ref: Ref; params: CutParams }>;
    'clipping.remove': Cmd<{ ref: Ref }>;
    'clipping.clear': Cmd<Record<never, never>>;
    'clipping.list': Cmd<Record<never, never>, readonly CutInfo[]>;
    /** `target`: the atoms kept whole (default the selection); `on: false` lets them be cut again. */
    'clipping.keep-whole': Cmd<{ ref: Ref; on: boolean; target?: TargetInput }>;
    'clipping.release': Cmd<{ ref: Ref }>;
    /** `options`: how it is drawn (walls, edges, their colors, opacity, width, extent); given while drawn, they change. */
    'clipping.show-cut': Cmd<{ ref: Ref; on: boolean; options?: CutDrawing }>;
  }
}

export function clippingCommands(
  ctx: StructFeatureContext,
  model: ClippingModel = new ClippingModel(),
): StructCommand[] {
  const { engine, targets } = ctx;
  const { keep, keptCount, keepWhole, release } = keepWholeCommands(ctx);
  const add = addCommand(ctx, keep);

  const apply: StructCommand<{ ref: Ref; representations: readonly Ref[]; on: boolean }> = {
    id: 'clipping.apply',
    when: somethingLoaded,
    title: 'Cut representations or not',
    category: 'Clipping',
    effect: 'commit',
    params: () => ({ ref: PD.Text(''), representations: PD.Value<readonly Ref[]>([]), on: PD.Boolean(true) }),
    async run(args) {
      const cut = cutOf(ctx, args.ref);
      // only those it changes
      const cells = clippable(ctx, [...new Set(args.representations)]).filter(
        (c) => cut.targets.includes(c.transform.ref) !== args.on,
      );
      if (!cells.length) return Unchanged(`The cut is ${args.on ? 'already on them' : 'not on them'}`);
      if (!args.on && cells.length >= cut.targets.length) {
        throw codedError('struct.clipping.last-representation', 'That is all the cut is on: remove the cut instead');
      }
      const full =
        args.on && cells.find((c) => RepresentationClip.get(c.transform.params)!.objects.length >= Clip.MaxObjectCount);
      if (full) {
        throw codedError(
          'struct.clipping.full',
          `'${full.transform.ref}' has ${Clip.MaxObjectCount} cuts already: remove one first`,
        );
      }
      await write(
        ctx,
        cells.map((repr) => (args.on ? { repr, next: cut.object } : { repr, previous: cut.object })),
      );
      await followDrawing(ctx, cut);
      const n = cells.length;
      const what = n === 1 ? 'a representation' : `${n} representations`;
      return Changed(args.on ? `The cut now cuts ${what}` : `The cut leaves ${what} whole`);
    },
  };

  const update: StructCommand<{ ref: Ref; params: CutParams }> = {
    id: 'clipping.update',
    when: somethingLoaded,
    title: 'Change a cut',
    category: 'Clipping',
    effect: 'commit',
    coalesce: 'clipping.update',
    params: () => ({ ref: PD.Text(''), params: PD.Value<CutParams>({}) }),
    async run(args) {
      const cut = cutOf(ctx, args.ref);
      const next = changed(
        ctx,
        cut.object,
        args.params,
        () => 2 * Math.max(drawnSphere(cut.targets.map((r) => cell(ctx, r)))?.radius ?? 0, placement(ctx).minRadius),
      );
      const want = args.params.representations
        ? clippable(ctx, args.params.representations).map((c) => c.transform.ref)
        : cut.targets;
      const same =
        RepresentationClip.objectsEqual(next, cut.object) &&
        want.length === cut.targets.length &&
        want.every((r) => cut.targets.includes(r));
      if (same) return Unchanged(`The cut '${args.ref}' is already so`);
      const edits = [
        ...cut.targets.filter((r) => want.includes(r)).map((r) => ({ repr: cell(ctx, r), previous: cut.object, next })),
        ...cut.targets.filter((r) => !want.includes(r)).map((r) => ({ repr: cell(ctx, r), previous: cut.object })),
        ...want.filter((r) => !cut.targets.includes(r)).map((r) => ({ repr: cell(ctx, r), next })),
      ];
      await write(ctx, edits);
      await followDrawing(ctx, cut);
      return Changed(`Changed the ${ShapeLabels[next.type as CutShape]?.toLowerCase() ?? 'cut'} cut`);
    },
  };

  const removeCut = async (cut: Cut) => {
    // its drawing hangs from one of its representations: gone with the cut
    if (cut.drawing) await engine.build().delete(cut.drawing).commit();
    await write(
      ctx,
      cut.targets.map((r) => ({ repr: cell(ctx, r), previous: cut.object })),
    );
  };

  const remove: StructCommand<{ ref: Ref }> = {
    id: 'clipping.remove',
    when: somethingLoaded,
    title: 'Remove a cut',
    category: 'Clipping',
    effect: 'commit',
    params: () => ({ ref: PD.Text('') }),
    async run(args) {
      await removeCut(cutOf(ctx, args.ref));
      return Changed('Removed the cut');
    },
  };

  const clear: StructCommand = {
    id: 'clipping.clear',
    when: somethingLoaded,
    title: 'Remove every cut',
    category: 'Clipping',
    effect: 'commit',
    async run() {
      const all = cuts(ctx);
      if (!all.length) return Unchanged('There are no cuts');
      for (const cut of all) await removeCut(cut);
      return Changed(`Removed ${all.length} cut${all.length === 1 ? '' : 's'}`);
    },
  };

  const drawingOf = (ref: Ref) => {
    const { tags: _, ...options } = cell(ctx, ref).transform.params as ClipVolumesProps;
    return options;
  };

  // the cuts' read model reads them so (plugin › Tools › Clipping: `models.clipping.cuts`)
  const infos = () =>
    cuts(ctx).map((c, i): CutInfo => {
      const o = c.object;
      const shape = o.type as CutShape;
      return {
        ref: c.ref,
        index: i + 1,
        label: `${ShapeLabels[shape] ?? o.type}${o.invert ? ' (flipped)' : ''}`,
        shape,
        invert: o.invert,
        position: Array.from(o.position),
        normal: Array.from(rotated(o.rotation, shapeAxis(o.type))),
        twist: twistOf(o),
        scale: Array.from(o.scale),
        ...(shape === 'infiniteCone' ? { angle: coneAngle(o.scale) } : {}),
        representations: c.targets,
        drawn: c.drawing !== undefined,
        ...(c.drawing ? { drawing: drawingOf(c.drawing) } : {}),
        kept: keptCount(c),
      };
    });
  model.read.reader = infos;

  const list: StructCommand<object, readonly CutInfo[]> = {
    id: 'clipping.list',
    title: 'List the cuts',
    category: 'Clipping',
    effect: 'read',
    safe: true,
    async run() {
      // read now, returned as it composes (committed ⊕ pending)
      model.read.refresh();
      const data = model.cuts.value;
      return { data, message: `${data.length} cut${data.length === 1 ? '' : 's'}` };
    },
  };

  const showCut: StructCommand<{ ref: Ref; on: boolean; options?: CutDrawing }> = {
    id: 'clipping.show-cut',
    when: somethingLoaded,
    title: 'Draw a cut',
    category: 'Clipping',
    effect: 'commit',
    // a drawing's slider dragged (a gesture) is one step
    coalesce: 'clipping.show-cut',
    reshapesScene: true,
    params: () => ({ ref: PD.Text(''), on: PD.Boolean(true), options: optional(PD.Value<CutDrawing>({})) }),
    async run(args) {
      const cut = cutOf(ctx, args.ref);
      const tag = cut.object.tag;
      if (!tag) throw codedError('struct.clipping.not-found', `The cut '${args.ref}' has no tag to draw by`);
      const options = args.options ?? {};
      const problem = checkArgs(paramFields(DrawingParams), options);
      if (problem) {
        throw codedError('struct.clipping.bad-params', problem.message, undefined, undefined, {
          field: `options.${problem.field}`,
        });
      }
      if (!args.on) {
        if (!cut.drawing) return Unchanged('The cut is not drawn');
        await engine.build().delete(cut.drawing).commit();
        return Changed('Stopped drawing the cut');
      }
      if (cut.drawing) {
        // drawn: its options change (one drawing a cut)
        const now = cell(ctx, cut.drawing).transform.params as ClipVolumesProps;
        const next = { ...now, ...options };
        if (sameValue(now, next)) return Unchanged('The cut is already drawn so');
        await engine
          .build()
          .to(cut.drawing)
          .update(next as never)
          .commit();
        return Changed('Changed how the cut is drawn');
      }
      const b = engine.build();
      draw(b, cut.targets[0], tag, options);
      await b.commit();
      return Changed('Drawing the cut');
    },
  };

  const cancelDrag: StructCommand = {
    id: 'clipping.cancel-drag',
    title: 'Cancel the drag',
    category: 'Clipping',
    effect: 'view',
    record: false,
    async run() {
      if (!model.dragging.value) return Unchanged('No handle is being dragged');
      model.cancelDrag();
      return Changed('The drag cancelled');
    },
  };

  const nameOf = (c: StateObjectCell): string => {
    const own = redactText(c.obj?.label ?? typeOf(c));
    // a measurement is its own representation: named once, with its value ("Distance 15.97 Å"), never "Distance of
    // Distance" (its parent the atoms' selection, named as it)
    if (kindOf(c.transform.transformer.id)) {
      const value = readMeasurement(ctx.engine, c.transform.ref, own, ctx.config.targets.numbering).value;
      return value ? `${own} ${value}` : own;
    }
    const parent = state(ctx).cells.get(c.transform.parent)?.obj?.label;
    return parent && parent !== own ? `${own} of ${parent}` : own;
  };

  const representations: StructCommand<{ target?: TargetInput }, readonly ClippableInfo[]> = {
    id: 'clipping.representations',
    title: 'List what can be cut',
    category: 'Clipping',
    effect: 'read',
    safe: true,
    params: () => ({ target: optional(PD.Value<TargetInput>('selection')) }),
    check: (args) => targetRefusal(targets, args.target as TargetInput | undefined),
    async run(args) {
      let cells = clippableCells(state(ctx));
      if (args.target !== undefined) {
        cells = (await selected()).representationsFrom(ctx, args.target, under(ctx));
      }
      const data = cells.map((c) => ({
        ref: c.transform.ref,
        type: typeOf(c),
        label: nameOf(c),
        typeLabel: redactText(c.obj?.label ?? typeOf(c)),
      }));
      return { data, message: `${data.length} representation${data.length === 1 ? '' : 's'} can be cut` };
    },
  };

  const handles: StructCommand<{ ref?: Ref }> = {
    id: 'clipping.handles',
    title: 'Show a cut’s handles',
    category: 'Clipping',
    effect: 'view',
    record: false,
    params: () => ({ ref: optional(PD.Text('')) }),
    async run(args) {
      const ref = args.ref || undefined;
      if (ref !== undefined) cutOf(ctx, ref);
      if (model.active.value === ref) return Unchanged(ref ? 'Its handles are shown' : 'No handles are shown');
      model.active.set(ref);
      return Changed(ref ? 'Showing the cut’s handles' : 'Hid the handles');
    },
  };

  return [
    add,
    update,
    apply,
    remove,
    clear,
    list,
    keepWhole,
    release,
    showCut,
    settingsCommand(ctx, model),
    getSettingsCommand(ctx, model),
    handles,
    representations,
    cancelDrag,
  ];
}

const Models = new WeakMap<object, ClippingModel>();

declare module '../../commands/types.js' {
  interface StructModels {
    /** The clipping area's own state (plugin › Tools › Clipping, Settings). */
    readonly clipping: ClippingModel;
  }
}

/** A snapshot's clipping state: the engine's custom state key. */
const StateKey = 'struct:clipping';

export const Clipping: StructFeature = {
  id: 'clipping',
  title: 'Clipping',
  depends: ['selection', 'tools'],
  tools: [ClipTool, ClipDrawTool],
  session: { transformers: [ClipVolumesShape3D as never] },
  models(ctx) {
    const model = new ClippingModel({
      data: ctx.engineData,
      transactions: ctx.commands.transactions,
      commands: () => ctx.commands as never,
    });
    Models.set(ctx.config, model);
    return { clipping: model };
  },
  commands: (ctx) => clippingCommands(ctx, Models.get(ctx.config)!),
  init(ctx) {
    const model = Models.get(ctx.config)!;
    const engine = ctx.engine;
    const cuts = () =>
      findCuts(engine.state.data, engine.managers.structure.component.state.options.clipObjects.objects);
    // a release is taken when the update changed the cut (an Unchanged one is not: the controller puts it back)
    model.commit = async (ref, params) => {
      const r = await ctx.commands.run('clipping.update', { ref, params }, { pressed: true });
      return r.ok && r.result.changed !== false;
    };
    const handles = new ClipHandles(
      engine,
      cuts,
      (cut) => drawnSphere(cut.targets.flatMap((r) => engine.state.data.cells.get(r) ?? [])),
      model.commit,
      model.fadeNormal,
      (on) => model.dragging.set(on),
    );
    model.cancelDrag = () => handles.cancel();
    const show = () => handles.update(model.active.value);
    const subs = [
      model.active.subscribe(show),
      model.fadeNormal.subscribe(show),
      ctx.views.subscribe(show),
      ctx.engineData.subscribe(() => {
        // a cut gone (an undo) takes its handles and the clip tool with it; a redo leaves the tool off
        if (model.active.value && !cuts().some((c) => c.ref === model.active.value)) {
          model.active.set(undefined);
          if (ctx.models.tool?.value?.id === 'clip') void ctx.commands.run('tool.clear', {}, PluginsOwn);
        } else handles.changed(model.active.value);
      }),
    ];
    const offs = [
      () => {
        for (const s of subs) s.unsubscribe();
        handles.hide();
      },
      ctx.checkpoint.add(model.level),
      ctx.engine.state.registerCustomState(StateKey, {
        get: () => model.level.checkpoint(),
        set: (saved) => model.level.restore(saved),
      }),
    ];
    // the scene's variant starts as the config's (the engine's options are pixel)
    const options = ctx.engine.managers.structure.component.state.options;
    if (options.clipObjects.variant !== ctx.config.clipping.variant) {
      void ctx.engine.managers.structure.component.setOptions({
        ...options,
        clipObjects: { ...options.clipObjects, variant: ctx.config.clipping.variant },
      });
    }
    return () => {
      for (const off of offs) off();
      Models.delete(ctx.config);
    };
  },
};
