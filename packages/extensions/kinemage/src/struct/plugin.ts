/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Kinemage's Struct* plugin part, loaded (the package's `_spec`, Plugin part, Commands): the engine hook registers v5's
// reader (`KINFormatProvider`: the parse, a visibility controller per kinemage, their shapes), undone with the part; a
// file with no kinemage fails the load (v5's reader warns and succeeds with nothing). The model lists the loaded
// kinemages; the commands list them, go to a view (the camera: a view effect), step and set the frames, set the masters
// and the groups (each a step: the controller's params). Imported only by the stub's `load`.

import { derive, State } from '@molstar/core/reactive';
import { StateObjectRef } from '@molstar/core/state';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  codedError,
  type StructCommand,
  type StructExtension,
  type StructExtensionContext,
} from '@molstar/struct-plugin';
import { optional } from '@molstar/struct-plugin/extension';
import {
  KINFormatProvider,
  KinemageShapeLinesProvider,
  KinemageShapeMeshProvider,
  KinemageShapePointsProvider,
  KinemageShapeSpheresProvider,
  KinemageVisibilityController,
  ParseKinemage,
  SelectKinemage,
} from '../model.js';
import type { KinemageData } from '../prop.js';
import {
  anyKinemage,
  clipRadiusFactor,
  type Engine,
  framesOf,
  readKinemages,
  resolveFrame,
  resolveKinemage,
  resolveView,
  setFrame,
  setShown,
  viewCamera,
} from './kinemages.js';
import {
  type FrameSequence,
  type GoToViewArgs,
  KinemageCategory,
  KinemageCommandIds as Ids,
  KinemageCommandListing,
  KinemageId,
  type KinemageInfo,
  type KinemageModel,
  KinFormatInfo,
  type SetFrameArgs,
  type SetGroupArgs,
  type SetMasterArgs,
} from './types.js';

/** v5's reader, whose parse fails on a file with no kinemage (v5's returns nothing: an empty success). */
const KinReader: typeof KINFormatProvider = {
  ...KINFormatProvider,
  parse: async (plugin, data) => {
    const parsed = await KINFormatProvider.parse(plugin, data);
    // v5's parser makes a kinemage of any text (each line it cannot read a console line): one without a list is none
    const kins = plugin.state.data.selectQ((q) =>
      q
        .byRef(StateObjectRef.resolveRef(data)!)
        .subtree()
        .filter((c) => c.transform.transformer === ParseKinemage),
    );
    const lists = kins
      .flatMap((c) => (c.obj?.data as KinemageData | undefined)?.kinemages ?? [])
      .reduce((n, k) => n + k.dotLists.length + k.vectorLists.length + k.ballLists.length + k.ribbonLists.length, 0);
    if (!parsed?.visControllers?.length || !lists) throw new Error('The file holds no kinemage (no list to draw)');
    return parsed;
  },
};

/** The engine and its revision (raised at each change of its tree), by the extension context's models. */
interface EnginePart {
  readonly engine: Engine;
  readonly revision: State<number>;
}
const Engines = new WeakMap<object, EnginePart>();

/** The same kinemages, each the same listing (`readKinemages` keeps one while its controller is unchanged). */
const sameList = (a: readonly KinemageInfo[], b: readonly KinemageInfo[]) =>
  a.length === b.length && a.every((k, i) => k === b[i]);

/** A command's listing (the stub's too): id, title, category, effect, icon, aliases. */
const listing = <K extends keyof typeof KinemageCommandListing>(id: K) => {
  const c = KinemageCommandListing[id];
  return { id, category: KinemageCategory, ...c, alias: [...c.alias] };
};
const kinemageParam = () =>
  optional(PD.Text('', { description: 'A kinemage by its number (from 1), title or ref; empty: the first' }));
const sequenceParam = () =>
  optional(
    PD.Select<FrameSequence>(
      'animate',
      [
        ['animate', 'Frames (animate)'],
        ['2animate', 'Frames (2animate)'],
      ],
      { description: "Which of the kinemage's frame sequences" },
    ),
  );

function commands(ctx: StructExtensionContext): StructCommand[] {
  const engine = () => {
    const part = Engines.get(ctx.models);
    if (!part) throw codedError('struct.extension.unknown', 'Kinemage is not loaded');
    return part.engine;
  };
  // blocked while no kinemage is loaded (the menu greys them, a key is refused)
  const when = () => (Engines.get(ctx.models) && anyKinemage(engine()) ? true : 'No kinemage is loaded.');

  const list: StructCommand<Record<never, never>, { kinemages: readonly KinemageInfo[] }> = {
    ...listing(Ids.list),
    safe: true,
    async run() {
      const kinemages = readKinemages(engine());
      const said = kinemages.map((k) => `${k.index}. ${k.title}`).join('; ');
      return { data: { kinemages }, changed: false, message: kinemages.length ? said : 'No kinemage is loaded' };
    },
  };

  const goToView: StructCommand<GoToViewArgs> = {
    ...listing(Ids.goToView),
    when,
    // how far the scene is clipped is read off the canvas
    usesCanvas: () => true,
    params: () => ({
      view: PD.Text('', { description: 'A view by its name or number (from 1)' }),
      kinemage: kinemageParam(),
    }),
    async run(args, _run, signal, options) {
      const e = engine();
      const k = resolveKinemage(e, args.kinemage);
      const view = resolveView(k, args.view ?? '');
      const camera = viewCamera(k.kinData, view.key);
      if (!camera) throw codedError('struct.scene.not-found', `The view "${view.name}" has no camera`);
      const said = `Went to the view "${view.name}"`;
      const failed = (r: Awaited<ReturnType<typeof ctx.commands.run>>) => {
        if (!r.ok)
          throw codedError(r.detail?.code ?? 'struct.view.none', r.message, undefined, undefined, r.detail?.data);
      };
      // a view whose center is off the scene's: the clipping's radius raised first so the scene is not clipped
      // (v5's `applyViewSnapshot`), through `canvas.set` (one step with it); the camera through its own command
      const sphere = e.canvas3d?.boundingSphere;
      const factor = sphere ? clipRadiusFactor(sphere, camera.target) : undefined;
      const now = ctx.models.canvas.committedLook().value.clipping.radiusFactor;
      if (factor !== undefined && factor > now) {
        const label = `Kinemage view: ${view.name}`;
        const r = await ctx.commands.group(
          label,
          async (scope) => {
            failed(await scope.run('canvas.set', { look: { clipping: { radiusFactor: factor } } }));
            failed(await scope.run('camera.set', { camera }));
          },
          undefined,
          { signal: options?.signal ?? signal },
        );
        failed(r);
        return { data: view, changed: true, message: said, label };
      }
      // the camera only: no step (the camera's moves never are)
      failed(
        await ctx.commands.run(
          'camera.set',
          { camera },
          { quiet: true, signal, ...(options?.origin ? { origin: options.origin } : {}) },
        ),
      );
      return { data: view, changed: false, message: said };
    },
  };

  /** A frame shown: `to(current, count)` picks it. */
  const frameCommand = (
    id: typeof Ids.nextFrame | typeof Ids.previousFrame | typeof Ids.setFrame,
    to: (args: SetFrameArgs, k: ReturnType<typeof resolveKinemage>, current: number, count: number) => number,
    params: () => PD.Params,
  ): StructCommand<SetFrameArgs, { frame: string }> => ({
    ...listing(id),
    when,
    params,
    async run(args) {
      const e = engine();
      const k = resolveKinemage(e, args.kinemage);
      const f = framesOf(k, args.sequence ?? 'animate');
      const index = to(args, k, f.current, f.groups.length);
      const frame = f.groups[index];
      const changed = await setFrame(e, k.ref, f, index);
      const said = `Frame ${index + 1} of ${f.groups.length}: "${frame}"`;
      return changed
        ? { data: { frame }, changed: true, message: `Showed ${said}`, label: `Kinemage frame: ${frame}` }
        : { data: { frame }, changed: false, message: `${said} is already shown` };
    },
  });
  const stepParams = () => ({ sequence: sequenceParam(), kinemage: kinemageParam() });
  const nextFrame = frameCommand(Ids.nextFrame, (_a, _k, i, n) => (i + 1) % n, stepParams);
  const previousFrame = frameCommand(Ids.previousFrame, (_a, _k, i, n) => (i - 1 + n) % n, stepParams);
  const setFrameCommand = frameCommand(
    Ids.setFrame,
    (a, k, _i, _n) => resolveFrame(k, framesOf(k, a.sequence ?? 'animate'), a.frame),
    () => ({
      frame: PD.Text('', { description: "A frame by its group's name or its number (from 1)" }),
      sequence: sequenceParam(),
      kinemage: kinemageParam(),
    }),
  );

  const setMaster: StructCommand<SetMasterArgs> = {
    ...listing(Ids.setMaster),
    when,
    params: () => ({
      name: PD.Text('', { description: "The master's name" }),
      on: PD.Boolean(true, { description: 'Show what it masters (off: hide it)' }),
      kinemage: kinemageParam(),
    }),
    async run(args) {
      const e = engine();
      const k = resolveKinemage(e, args.kinemage);
      const lower = (args.name ?? '').trim().toLowerCase();
      const m = k.masters.find((x) => x.name === args.name) ?? k.masters.find((x) => x.name.toLowerCase() === lower);
      if (!m) {
        throw codedError(
          'struct.scene.not-found',
          `"${k.title}" has no master "${args.name}": ${k.masters.map((x) => x.name).join(', ')}`,
          undefined,
          undefined,
          { what: 'master', ref: args.name },
        );
      }
      const on = args.on !== false;
      if (!(await setShown(e, k.ref, 'master', m.name, on)))
        return { changed: false, message: `The master "${m.name}" is already ${on ? 'on' : 'off'}` };
      return { changed: true, message: `Turned the master "${m.name}" ${on ? 'on' : 'off'}` };
    },
  };

  const setGroup: StructCommand<SetGroupArgs> = {
    ...listing(Ids.setGroup),
    when,
    params: () => ({
      name: PD.Text('', { description: 'A group by its name, a subgroup as Group:Subgroup' }),
      visible: PD.Boolean(true, { description: 'Show it (off: hide it)' }),
      kinemage: kinemageParam(),
    }),
    async run(args) {
      const e = engine();
      const k = resolveKinemage(e, args.kinemage);
      const text = (args.name ?? '').trim();
      const lower = text.toLowerCase();
      // a group by its name, then a subgroup by its key, then a subgroup by its own name where only one has it
      const all = [
        ...k.groups.map((g) => ({ kind: 'group' as const, key: g.key, name: g.name })),
        ...[...k.groups.flatMap((g) => g.subgroups), ...k.subgroups].map((s) => ({
          kind: 'subgroup' as const,
          key: s.key,
          name: s.name,
        })),
      ];
      const exact = all.find((x) => x.key === text);
      const loose = all.filter((x) => x.key.toLowerCase() === lower || x.name.toLowerCase() === lower);
      const item = exact ?? (loose.length === 1 ? loose[0] : undefined);
      if (!item) {
        const why = loose.length > 1 ? `name one: ${loose.map((x) => x.key).join(', ')}` : 'no such group';
        throw codedError('struct.scene.not-found', `"${k.title}": "${text}", ${why}`, undefined, undefined, {
          what: 'group',
          ref: text,
        });
      }
      const visible = args.visible !== false;
      const what = `${item.kind} "${item.key}"`;
      if (!(await setShown(e, k.ref, item.kind, item.key, visible)))
        return { changed: false, message: `The ${what} is already ${visible ? 'shown' : 'hidden'}` };
      return { changed: true, message: `${visible ? 'Showed' : 'Hid'} the ${what}` };
    },
  };

  return [list, goToView, nextFrame, previousFrame, setFrameCommand, setMaster, setGroup] as StructCommand[];
}

/** Kinemage, loaded: what the stub (`Kinemage`) declares. */
export const KinemageLoaded: StructExtension = {
  id: KinemageId,
  title: 'Kinemage',
  formats: [KinFormatInfo],
  engineHook({ engine, registrar, models }) {
    registrar.registryEntry({ formats: [KinReader] });
    const part: EnginePart = { engine, revision: new State(0) };
    Engines.set(models, part);
    const sub = engine.state.data.events.changed.subscribe(() => part.revision.set(part.revision.value + 1));
    registrar.add(() => {
      sub.unsubscribe();
      Engines.delete(models);
    });
  },
  models(ctx) {
    const part = Engines.get(ctx.models);
    if (!part) throw codedError('struct.extension.failed', 'Kinemage has no engine');
    const model: KinemageModel = {
      kinemages: derive(part.revision, () => readKinemages(part.engine), sameList),
    };
    return { ...model };
  },
  commands,
  session: {
    transformers: [
      ParseKinemage,
      SelectKinemage,
      KinemageVisibilityController,
      KinemageShapePointsProvider,
      KinemageShapeLinesProvider,
      KinemageShapeMeshProvider,
      KinemageShapeSpheresProvider,
    ] as never[],
  },
};
