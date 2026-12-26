/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `createStructPlugin` (plugin › Lifecycle): check the spec, compose the engine spec and create the engine, make the
// models, then the commands, then each feature's wiring, then the composed behaviors, and resolve; `dispose` runs it
// backwards. A creation that
// fails half way disposes what it made before it rejects (EC-241). Nothing public returns or accepts the engine.

import type { LabelProvider } from './models/hover-labels.js';
import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { GroupScope } from '@molstar/ui/commands/group';
import { CommandManager } from '@molstar/ui/commands/manager';
import type { CommandDefinition } from '@molstar/ui/commands/types';
import { paramField } from '@molstar/ui/forms/param-fields';
import { BehaviorsArea, behaviorCommands, behaviorsApi } from './behaviors/commands.js';
import { addComposed, BehaviorRegistry } from './behaviors/registry.js';
import type { CommandRunEvent } from './behaviors/types.js';
import { definitionOf, toDefinition } from './commands/adapter.js';
import { registerStructIcons } from './commands/icons.js';
import { addStructLabelWords } from './commands/label-words.js';
import { createApi } from './commands/api.js';
import { Generated, type GeneratedCommands } from './commands/menu-generated.js';
import { MenuHost } from './commands/menu-host.js';
import { Loads } from './commands/loads.js';
import type { RunFrame, RunObserver } from './commands/in-flight.js';
import { CommandRunner } from './commands/runner.js';
import type { StructCommandManager } from './commands/table.js';
import type {
  RunScope,
  StructCommand,
  StructCommandContext,
  StructModels,
  StructRunOptions,
  Standing,
} from './commands/types.js';
import { compose } from './compose.js';
import { applyConfigPatch, DefaultStructPluginConfig } from './config.js';
import { createEngineHost } from './engine/host.js';
import { StructInput } from './events/input.js';
import { StructEventStreams } from './events/streams.js';
import { type AssetReadSeam, memoryStorage } from './engine/ports.js';
import type { SettleSource } from './engine/settle.js';
import { inLane } from '@molstar/ui/commands/run-queue';
import { codeMessage } from './reporting/codes.js';
import { isSceneEdit } from './models/overlay.js';
import type { StructSceneModel } from './models/scene.js';
import { StructValues } from './values/value.js';
import { SceneFormats } from './commands/structure-format.js';
import { KeepLight } from './features/core/index.js';
import type { SettingsModel } from './features/settings/settings-model.js';
import { runTaskOf, StructTasks } from './models/tasks.js';
import type { ImageResult } from './features/export/plan.js';
import { StructTargetReader } from './selection/reader.js';
import { codedError, isCodedError } from './reporting/errors.js';
import { redactText } from './security/text.js';
import type { ExtensionHost, ExtensionHostPorts } from './extensions/host.js';
import { previewPort } from './features/look/preview-port.js';
import type { ExtensionInfo } from './extensions/types.js';
import { type StructIssue, StructLog } from './reporting/log.js';
import {
  type FeatureDisposal,
  isLazy,
  type LazyStructExtension,
  type SequenceTrackProvider,
  type StructAssetsContext,
  type StructExtension,
  type StructExtensionContext,
  type StructRunById,
  type StructFeature,
  type StructFeatureContext,
  type StructPluginSpec,
} from './spec.js';

import type { StructPlugin, StructPluginInternals, StructPluginOptions, StructView } from './plugin-types.js';

export type { StructPlugin, StructPluginInternals, StructPluginOptions, StructView } from './plugin-types.js';

function featureFailed(part: StructFeature, e: unknown): never {
  if (isCodedError(e) && e.code.startsWith('struct.compose.')) throw e;
  const code = 'struct.compose.feature-failed';
  const message = e instanceof Error ? e.message : String(e);
  throw codedError(code, codeMessage(code, { id: part.id, message }), message, e, { id: part.id });
}

/**
 * The built-ins' read seams (plugin › Security › Policy): the read policy's outermost, whatever the spec's order, so
 * nothing reads around it. A seam listed after the policy's would wrap it: `struct.compose.assets-outside-policy`. The
 * policy as an extension or a lazy part would read unjudged until it loads: `struct.compose.policy-not-built-in`.
 */
function policySeams(
  eager: readonly StructFeature[],
  composition: {
    readonly extensions: ReadonlySet<string>;
    readonly parts: readonly (StructFeature | LazyStructExtension)[];
  },
  ctx: StructAssetsContext,
): AssetReadSeam[] {
  for (const part of composition.parts) {
    const outside = isLazy(part) ? part.id === 'security' : part.readPolicy && composition.extensions.has(part.id);
    if (outside) {
      const code = 'struct.compose.policy-not-built-in';
      throw codedError(code, codeMessage(code, { id: part.id }), undefined, undefined, { id: part.id });
    }
  }
  const builtins = eager.filter((p) => p.assets && !composition.extensions.has(p.id));
  const policy = builtins.findIndex((p) => p.readPolicy);
  const after = policy < 0 ? undefined : builtins.slice(policy + 1).find((p) => !p.readPolicy);
  if (after) {
    const code = 'struct.compose.assets-outside-policy';
    throw codedError(code, codeMessage(code, { id: after.id }), undefined, undefined, { id: after.id });
  }
  return [...builtins.filter((p) => !p.readPolicy), ...builtins.filter((p) => p.readPolicy)].map((p) => p.assets!(ctx));
}

/**
 * The features' occurrences (plugin › Behaviors › Events): one emitted in a group's run is held with the group's (the
 * registry delivers it at the commit, drops it on a rollback); one emitted in any other lane run waits for that run's
 * end, heard through its `command` occurrence, and goes out only when it succeeded (its step recorded); one outside a
 * run goes out at once. The runner's observer is the registry with that wait in front.
 */
function afterRuns(registry: BehaviorRegistry) {
  const waiting = new Map<number, [kind: string, event: unknown, scope: RunScope][]>();
  const observer: RunObserver = {
    wants: (kind) => (kind === 'command' && waiting.size > 0) || registry.wants(kind),
    emit(kind, event, scope, held) {
      if (kind === 'command') {
        const e = event as CommandRunEvent;
        const list = waiting.get(e.run);
        if (registry.wants(kind)) registry.emit(kind, event, scope, held);
        if (!list) return;
        waiting.delete(e.run);
        if (e.result.ok) for (const [k, ev, s] of list) registry.emit(k, ev, s, held);
        return;
      }
      registry.emit(kind, event, scope, held);
    },
    groupBegin: () => registry.groupBegin(),
    groupEnd: (committed) => registry.groupEnd(committed),
  };
  return {
    observer,
    emit(kind: string, event: unknown, lane: RunFrame | undefined) {
      if (!lane) return registry.emit(kind, event, undefined);
      if (lane.command === 'group') return registry.emit(kind, event, lane.scope, true);
      let list = waiting.get(lane.run);
      if (!list) waiting.set(lane.run, (list = []));
      list.push([kind, event, lane.scope]);
    },
  };
}

/** The arguments that are a target in any command that has them (`a` to `d`: a measurement's atoms). */
const TargetFields = ['target', 'a', 'b', 'c', 'd'] as const;

/** Composes the engine spec, makes the engine, registers features and extensions (all or nothing), resolves. */
export async function createStructPlugin(
  spec: StructPluginSpec,
  options: StructPluginOptions = {},
): Promise<StructPlugin> {
  // The glyphs the commands name and the words their labels write (plugin › Commands, Icons, Label words), before any
  // command is made.
  registerStructIcons();
  addStructLabelWords();
  const config = applyConfigPatch(DefaultStructPluginConfig(), spec.config);
  const composition = compose(spec);
  const eager = composition.parts.filter((p): p is StructFeature => !isLazy(p));
  // The extension host's code (plugin › Extensions): asked for at once by a composition that is made with it, so it is
  // on its way while the engine is made (plugin › Lifecycle, Nothing queued).
  const lazyParts = composition.parts.filter(isLazy);
  const eagerExtensions = eager.filter((p) => composition.extensions.has(p.id));
  const needsHost = lazyParts.length > 0 || eagerExtensions.some((p) => (p as StructExtension).engineHook || p.session);
  let hostCode: Promise<typeof import('./extensions/host.js')> | undefined;
  const loadHost = () => (hostCode ??= import('./extensions/host.js'));
  // a failure is said where it is awaited
  if (needsHost) loadHost().catch(() => {});
  const log = new StructLog(config.reporting.log);
  for (const issue of composition.issues) log.report(issue);

  const undo: FeatureDisposal[] = [() => log.dispose()];
  const disposeAll = async () => {
    const list = undo.splice(0);
    for (let i = list.length - 1; i >= 0; i--) {
      try {
        await list[i]();
      } catch {
        // disposal goes on: what is left still goes
      }
    }
  };

  // The read seams (plugin › Security › Policy): made before the engine, their log and run scope bound once the
  // runner exists; the host's seam innermost, then each built-in feature's in the spec's order.
  let reportLate: (issue: StructIssue) => void = (issue) => log.report(issue);
  let scopeLate: () => RunScope | undefined = () => undefined;
  const assetsContext: StructAssetsContext = {
    config,
    report: (issue) => reportLate(issue),
    runs: { scope: () => scopeLate() },
  };

  try {
    const seams = [...(options.readSeam ? [options.readSeam] : []), ...policySeams(eager, composition, assetsContext)];
    const readSeam: AssetReadSeam | undefined = seams.length
      ? (manager) => seams.reduce((m, seam) => seam(m), manager)
      : undefined;
    const host = await createEngineHost({
      parts: eager,
      ...(options.assets ? { assets: options.assets } : {}),
      ...(readSeam ? { readSeam } : {}),
      ...(options.clock ? { clock: options.clock } : {}),
      ...(spec.finalize ? { finalize: spec.finalize } : {}),
      settle: config.settle,
      onClockPaused: () =>
        log.report({
          code: 'struct.plugin.clock-paused',
          severity: 'info',
          message: 'The clock draws no frames: settle does not wait for one',
          source: 'plugin',
        }),
      views: config.views,
      clickSlopPx: config.interaction.clickSlopPx,
    });
    undo.push(() => host.dispose());
    const errors = host.bridge.errors.subscribe((e) =>
      log.report({
        code: e.code as `struct.${string}`,
        severity: 'error',
        message: redactText(e.message),
        source: 'engine',
      }),
    );
    undo.push(() => errors.unsubscribe());

    const runner = new CommandRunner({ engine: host.engine, config, log, canvas: host.views });
    undo.push(() => runner.dispose());
    scopeLate = () => runner.scope();
    const ext: Record<string, Readonly<Record<string, object>>> = {};
    // What is running (plugin › Reporting › Tasks): the runner's runs and groups, the engine's tasks, a host's own.
    const tasks = new StructTasks({
      commands: () => commands,
      now: () => host.clock.now(),
      lane: () => runner.current(),
      report: (issue) => log.report(issue),
    });
    runner.tasks = tasks;
    const loads = new Loads({
      step: () => runner.history.steps.value[0]?.id,
      roots: () => (models.scene as StructSceneModel | undefined)?.roots.value ?? [],
      run: (id, args, o) => void manager.run(id, args, o as object),
    });
    runner.loads = loads;
    undo.push(() => loads.dispose());
    const engineTasks = host.bridge.tasks.listen(() => tasks.engine(host.bridge.tasks.value));
    undo.push(() => {
      engineTasks();
      runner.tasks = undefined;
      tasks.dispose();
    });
    const models: Record<string, unknown> = { history: runner.history, log: log.model, ext, tasks: tasks.model, loads };
    // The target reader (plugin › Targets): the core's, with the composed features' keywords and languages.
    // a lazy part's keywords are its stub's (plugin › Extensions › Lazy)
    const stubKeywords = lazyParts.map(
      (p) =>
        ({
          id: p.id,
          title: p.title,
          targets: { keywords: p.stub.keywords ?? [] },
          words: p.stub.words,
        }) as StructFeature,
    );
    const targets = new StructTargetReader({
      config,
      parts: [...eager, ...stubKeywords],
      engine: host.engine,
      scene: () => models.scene as StructSceneModel | undefined,
      report: (issue) => reportLate(issue),
    });
    runner.targets = targets;
    for (const part of [...eager, ...stubKeywords]) if (part.words?.length) await targets.addWords(part.id, part.words);
    const context = new State<StructCommandContext>({ models: models as unknown as StructModels, targets });
    const composedParts = new Set(composition.parts.map((p) => p.id));
    const manager = new CommandManager<StructCommandContext>({
      context,
      // the command menu's formats port (plugin › Commands › Menu): `target`, then the parts'
      // `structure` and `node` before any menu: a host's run resolves a name to its ref (plugin › Commands, The adapter)
      formats: { get: (name) => menuHost.formats.get(name) ?? SceneFormats.get(name) },
      // the parts say what a command takes as core's params (plugin › Commands)
      readParam: paramField,
      // an id no part here has: the feature or the extension that brings it (plugin › Reporting › Codes)
      unknown: async (id) =>
        (await import('./reporting/brought-by.js')).missingCommand(id, (part) => composedParts.has(part)),
      groupHooks: runner.groupHooks,
      // what a run does before it waits for the lane, however it was started (plugin › Commands › Runner)
      ahead: (run) => {
        const def = definitionOf(run.command);
        return def && runner.ahead(def, run, context.value);
      },
      awaited: (command, given, options) => {
        const def = definitionOf(command);
        return !!def && runner.awaits(def, given, context.value, options as StructRunOptions);
      },
      // a gesture's step ends at its end (a transaction's commit), not at the next other run (plugin › History)
      endGesture: (gesture, options) => runner.endGesture(gesture, options),
      // a browsed row's preview (plugin › Commands › Menu)
      preview: previewPort(),
      // a press is answered on the page before its work (plugin › Ports)
      ...(options.painted ? { painted: options.painted } : {}),
    });
    // `context` and `views` are plain states: nothing to stop once what feeds them is (a core `State` has no dispose).
    undo.push(() => manager.retire());
    // Every group carries a scope of its own: its runs carry it too, which is how the runner tells a group's runs from a
    // beside run's (plugin › Behaviors › Events). What it stands in bounds each of them (plugin › Commands › Runner, An
    // inner run).
    const group = manager.group.bind(manager);
    // what a group's own view runs change is its step's (plugin › History, The view of a step not kept)
    const inGroup = (g: GroupScope, within: Standing): GroupScope => {
      runner.bindGroup(g.signal, within);
      return {
        signal: g.signal,
        run: ((id: string, args?: object, o?: StructRunOptions) =>
          noTarget(args) ??
          runner.notCalled(() =>
            runner.ofStep(manager.registered(id)?.effect, () => g.run(id, args, { ...o, within } as object)),
          )) as GroupScope['run'],
        group: (label, inner, o: StructRunOptions = {}) => {
          const own = runner.groupStands({ ...o, within }, label);
          return g.group(label, (n) => inner(inGroup(n, own)), { ...o, scope: own.scope });
        },
      };
    };
    /** The page's own plugin run in a function's call: it would wait for the run that waits for the function. */
    const refusedInCall = (what: string) => {
      const code = 'struct.command.outer-run';
      const message = codeMessage(code, { id: what });
      report({ code, severity: 'error', message, source: 'command' });
      return { ok: false as const, code: 'blocked' as const, message, detail: { code } };
    };
    /** A target the page has not (`{ target: e.at }` of a click on nothing) is none, not the command's own default. */
    const noTarget = (args: object | undefined) => {
      const field = args && TargetFields.find((k) => Object.hasOwn(args, k) && args[k as never] === undefined);
      if (!field) return undefined;
      const code = 'struct.target.undefined';
      const message = codeMessage(code, { field });
      report({ code, severity: 'error', message, source: 'command' });
      return { ok: false as const, code: 'invalid' as const, field, message, detail: { code } };
    };
    /** Why a run that waited for a load never started: the load, or its own stop. */
    const notStarted = (e: unknown) => {
      if (!isCodedError(e)) return { ok: false as const, code: 'aborted' as const, message: 'Aborted.' };
      const { code, message, data } = e;
      return { ok: false as const, code: 'blocked' as const, message, detail: { code, data } };
    };
    manager.group = (label, fn, hooks, options = {}) => {
      if (runner.calling) return Promise.resolve(refusedInCall(label));
      const own = runner.groupStands(options as StructRunOptions, label);
      const { origin: asked, ...rest } = options;
      // ui tells a person's group: a press's own, whatever it may do; a page's, and one a run made, is its caller's
      const origin = runner.isTold(own) ? 'person' : asked === 'person' ? undefined : asked;
      const start = () =>
        runner.grouped(
          group(label, (g) => fn(inGroup(g, own)), hooks, {
            ...rest,
            signal: runner.outer(options.signal),
            origin,
            scope: own.scope,
          }),
        );
      const waits = runner.groupWaits(options as StructRunOptions, own);
      return runner.asked(options as StructRunOptions, waits ? waits.then(start, notStarted) : start());
    };
    // (a group's own runs do not pass here: they have the lane)
    const run = manager.run.bind(manager) as (id: string, args?: object, o?: StructRunOptions) => Promise<never>;
    manager.run = ((id: string, args: object = {}, o: StructRunOptions = {}) => {
      const def = manager.registered(id);
      const own = def && definitionOf(def);
      const none = def && noTarget(args);
      if (none) return Promise.resolve(none) as Promise<never>;
      if (runner.calling && !o.within && def && inLane(def.effect ?? 'commit'))
        return Promise.resolve(refusedInCall(id)) as Promise<never>;
      // ui knows a run by its own signal: a lane run given the one its maker got as its argument is refused, not queued
      const go = (p: StructRunOptions) => run(id, args, p.signal ? { ...p, signal: runner.outer(p.signal) } : p);
      if (own?.effect === 'history' && !o.within && !runner.calling) return runner.inTurn(() => go(o));
      const same =
        own?.unchanged && !manager.runs.value.length ? runner.unchanged(own, args, context.value, o) : undefined;
      if (same) {
        const { data, message } = same;
        return Promise.resolve({ ok: true, value: data, ...(message ? { message } : {}), result: same } as never);
      }
      return runner.asked(o, go(o));
    }) as typeof manager.run;
    // a press of a part (a toolbar's Undo) comes in its turn too, and is told as it is when it runs
    const press = manager.press.bind(manager);
    manager.press = (id, values) => {
      if (manager.registered(id)?.effect !== 'history') return press(id, values);
      void runner.inTurn(() => {
        press(id, values);
        const ended = () => !manager.runs.value.some((r) => r.command.id === id);
        return new Promise<void>((done) => {
          if (ended()) return done();
          const off = manager.runs.listen(() => {
            if (!ended()) return;
            off();
            done();
          });
        });
      });
    };
    const commands = manager as unknown as StructCommandManager;
    // Generated commands (plugin › Commands › Generated): an owner's override applied as each is made; their groups
    // join the parts' in the menu's groups.
    const composedIds = new Set(eager.map((p) => p.id));
    const menuHost = new MenuHost(commands, () => generated.groups);
    undo.push(() => menuHost.dispose());
    const generated = new Generated(
      commands,
      (command, owner) => {
        const override = composition.commandOverrides.get(command.id);
        if (override?.part === owner && override.patch === null) return undefined;
        const def = override?.part === owner ? ({ ...command, ...override.patch } as StructCommand) : command;
        return toDefinition(def, runner, (id) => composedIds.has(id));
      },
      () => menuHost.groupsChanged(),
    );
    // declared up front: a key, a binding or an override naming a generated id passes before `init`, before a lazy part
    // loads (EC-10)
    for (const part of composition.parts)
      generated.declare(part.id, isLazy(part) ? part.stub.generated : part.generated);
    const registry = new BehaviorRegistry({
      models: models as unknown as StructModels,
      commands: () => commands,
      report: (issue) => log.report(issue),
      maxDepth: config.behaviors.maxDepth,
      ambient: () => runner.ambient(),
      // a generated id is a command before it is made (EC-10)
      accepts: (id) => generated.accepts(id),
      track: (work) => void host.engine.pendingWork.track('task', 'behavior params', work),
    });
    models.behaviors = registry.model;
    const after = afterRuns(registry);
    runner.observer = after.observer;
    undo.push(() => {
      runner.observer = undefined;
      registry.dispose();
    });
    // `plugin.events` over the registry's delivery (plugin › Events); completed first at disposal
    const streams = new StructEventStreams({
      listen: (kind, fn) => registry.listen(kind, fn),
      threw: (kind, e) => registry.threw(kind, e),
    });
    undo.push(() => streams.dispose());
    log.observer = {
      entry: (e) => registry.wants('log') && registry.emit('log', e, undefined),
      issue: (i) => registry.wants('issue') && registry.emit('issue', i, undefined),
    };
    undo.push(() => {
      log.observer = undefined;
    });
    // the pointer and key input: the canvas's through the bridge (plugin › Events › Pointer)
    const input = new StructInput({
      registry,
      config,
      engine: host.engine,
      models: models as unknown as StructModels,
      now: () => host.clock.now(),
      clock: host.clock,
      report: (issue) => log.report(issue),
      loci: (target) => {
        const r = targets.resolveLoci(target);
        let out: StructureElement.Loci | undefined;
        for (const l of r.loci.values()) if (!out && !StructureElement.Loci.isEmpty(l)) out = l;
        return out;
      },
    });
    host.bridge.followInput(input);
    undo.push(() => input.dispose());
    // a structure gone (or an undo that took it): no double click across it
    const forget = host.bridge.data.listen((c) => c.removed.length && input.forget());
    undo.push(forget);
    // A part's own behaviors at run time; those its `init` registers come after the composed list.
    let early: (() => void)[] | undefined = [];
    const behaviorsOf = (owner: string): StructExtensionContext['behaviors'] => ({
      list: () => registry.list(),
      register: async (behavior, params) => {
        if (early) await new Promise<void>((r) => early!.push(r));
        try {
          registry.add(behavior, owner, params ? { params } : {});
          return { ok: true, result: { changed: true } };
        } catch (e) {
          const message = (e as Error).message;
          return { ok: false, code: 'invalid', message, detail: { message, code: (e as { code: string }).code } };
        }
      },
    });

    const report = (issue: StructIssue, ctx?: Parameters<StructLog['report']>[1]) => {
      const run = runner.current();
      log.report(issue, { ...(run ? { run: run.run, command: run.command } : {}), ...ctx });
    };
    reportLate = (issue) => report(issue);
    // The composed features' settings, each its params' values (the settings model replaces them when it lands).
    const settings: Record<string, Readonly<Record<string, unknown>>> = {};
    for (const part of eager)
      if (part.settings) settings[part.settingsArea ?? part.id] = PD.getDefaultValues(part.settings);
    const extensionContext: StructExtensionContext = {
      models: models as unknown as StructModels,
      targets,
      settings,
      report,
      config,
      storage: options.storage ?? memoryStorage(),
      ...(options.persistKey !== undefined ? { persistKey: options.persistKey } : {}),
      runs: { scope: () => runner.scope(), calls: runner.calls },
      behaviors: behaviorsOf('host'),
      canvasClicks: { take: (take) => input.takeCanvasClicks(take) },
      // the manager's runs and groups by id (plugin › Extensions)
      commands: {
        run: (id, args, o) => (commands.run as StructRunById)(id, args, o),
        group: (label, fn, hooks, o) => commands.group(label, fn as never, hooks, o),
        registered: (id) => commands.registered(id),
      },
      checkpoint: { add: (level) => runner.levels.add(level), ...runner.marks.of('host') },
      clock: host.clock,
    };
    // The lazy parts' sequence tracks (plugin › Sequence › Tracks): listed from their stubs, each drawing the loaded
    // part's own layer (a track not loaded yet draws nothing, said once as a track that failed)
    const loadedTracks = new Map<string, SequenceTrackProvider>();
    const lazyTracks: SequenceTrackProvider[] = lazyParts.flatMap((stub) =>
      (stub.stub.sequenceTracks ?? []).map(
        (t): SequenceTrackProvider => ({
          id: t.id,
          label: t.label,
          owner: stub.id,
          loaded: () => loadedTracks.has(t.id),
          ...(t.auto ? { auto: t.auto } : {}),
          layer: (c) => {
            const loaded = loadedTracks.get(t.id);
            if (!loaded) throw new Error(`${stub.title} is not loaded yet`);
            return loaded.layer(c);
          },
          // its words, its reads and where it applies: the loaded part's own once it is in
          get cell() {
            return loadedTracks.get(t.id)?.cell;
          },
          applies: (c) => (loadedTracks.get(t.id)?.applies ?? t.applies)?.(c) ?? true,
          prepare: (c) => loadedTracks.get(t.id)?.prepare?.(c),
          version: (c) => loadedTracks.get(t.id)?.version?.(c),
          get readsPositions() {
            return loadedTracks.get(t.id)?.readsPositions;
          },
        }),
      ),
    );
    // The lazy parts' label lines (plugin › Interaction › Labels): declared by their stubs, each the loaded part's own
    // `line` (none before it loads)
    const loadedLabels = new Map<string, LabelProvider>();
    const lazyLabels: LabelProvider[] = lazyParts.flatMap((stub) =>
      (stub.stub.labels ?? []).map((l) => ({
        ...l,
        line: (target: Parameters<LabelProvider['line']>[0], c: Parameters<LabelProvider['line']>[1]) =>
          loadedLabels.get(l.id)?.line(target, c),
      })),
    );
    // The features' own settle sources (plugin › Settle): the runner's first.
    const settleSources: SettleSource[] = [runner.settleSource, input.settleSource];
    // a held clock's step waits for the features' and the engine's work, never the runs in flight (its holder's is one)
    // nor the pointer's frames (plugin › Ports, The held clock)
    host.clock.settle = async (signal, timeoutMs) => {
      const o = { frames: false, ...(signal ? { signal } : {}), ...(timeoutMs !== undefined ? { timeoutMs } : {}) };
      await host.settle(o, settleSources.slice(2));
    };
    const featureContext: StructFeatureContext = {
      ...extensionContext,
      engine: host.engine,
      runs: {
        calls: runner.calls,
        guard: (g) => runner.addGuard(g),
        scope: () => runner.scope(),
        scopeAssets: (p) => runner.scopeAssets(p),
        keepFiles: (files) => runner.keepFiles(files),
        signals: (bound) => runner.signals(bound),
        finish: (work) => runner.addFinish(work),
        narrow: (scope, work) => runner.narrow(scope, work),
        turn: () => runner.turn,
        idle: () => runner.idle(),
        replaces: () => runner.replaces(),
        replacing: () => runner.replacing(),
        showing: (signal, work) => runner.showing(signal, work),
      },
      commands,
      checkpoint: {
        add: (level) => runner.levels.add(level),
        list: () => runner.levels.list,
        ...runner.marks.of('host'),
      },
      composed: eager.filter((part) => !composition.extensions.has(part.id)),
      parts: eager,
      lazy: lazyParts,
      ...(options.media ? { media: options.media } : {}),
      events: {
        wants: (kind) => registry.wants(kind),
        emit: (kind, event) => after.emit(kind, event, runner.current()),
      },
      input: {
        registerHover: (sink, owner) => input.registerHover(sink, owner),
        gesture: (g) => input.gesture(g),
        keyInput: (key, modifiers, scope) => input.keyInput(key, modifiers, scope),
      },
      labels: [...eager.flatMap((p) => p.labels ?? []), ...lazyLabels],
      sequenceTracks: [...eager.flatMap((p) => p.sequenceTracks ?? []), ...lazyTracks],
      tools: eager.flatMap((p) => p.tools ?? []),
      engineData: host.bridge.data,
      views: host.views.views,
      canvas: host.views.status,
      canvasMade: (signal) => host.views.made(signal),
      canvasEvents: host.bridge.canvas,
      engineRepresentations: host.bridge.representations,
      engineTransitions: host.bridge.transitions,
      engineAnimation: host.bridge.animation,
      engineSnapshotApplied: host.bridge.snapshotApplied,
      settle: {
        add(source) {
          settleSources.push(source);
          return () => {
            const i = settleSources.indexOf(source);
            if (i >= 0) settleSources.splice(i, 1);
          };
        },
      },
      // each part's own, in `contextOf`
      generated: { register: (source) => generated.register(source, 'host'), accepts: (id) => generated.accepts(id) },
      extensions: {
        load: (owner) => extHost?.load(owner) ?? unknownExtension(owner),
        get session() {
          return extHost?.session;
        },
      },
    };
    // An extension sees the narrower context: no engine, no guards, only checkpoint levels added (plugin › Composition);
    // each part registers its own behaviors through its own.
    const contexts = new Map<string, StructFeatureContext>();
    const contextOf = (part: StructFeature): StructFeatureContext => {
      let c = contexts.get(part.id);
      if (!c) {
        const base = composition.extensions.has(part.id) ? extensionContext : featureContext;
        const own = {
          register: (source: GeneratedCommands) => generated.register(source, part.id),
          accepts: (id: string) => generated.accepts(id),
        };
        contexts.set(
          part.id,
          (c = {
            ...base,
            behaviors: behaviorsOf(part.id),
            generated: own,
            checkpoint: { ...base.checkpoint, ...runner.marks.of(part.id) },
          } as StructFeatureContext),
        );
      }
      return c;
    };

    let disposed = false;
    let disposing: Promise<void> = Promise.resolve();
    // The extension host's ports (plugin › Extensions): made at its first use.
    const extensionList = new State<readonly ExtensionInfo[]>([]);
    let extHost: ExtensionHost | undefined;
    let hostMade: Promise<ExtensionHost> | undefined;
    // One host per plugin, however many ask at once (plugin › Extensions); none once disposal began.
    const hostOf = () => (hostMade ??= makeHost());
    const patch = (command: StructCommand, owner: string) => {
      const o = composition.commandOverrides.get(command.id);
      if (o?.part === owner && o.patch === null) return undefined;
      return o?.part === owner ? ({ ...command, ...o.patch } as StructCommand) : command;
    };
    const makeHost = async () => {
      const { ExtensionHost } = await loadHost();
      const ports: ExtensionHostPorts = {
        engine: host.engine,
        models: models as unknown as StructModels,
        ext,
        commands,
        list: extensionList,
        addWords: (owner, words) => targets.addWords(owner, words),
        patch,
        define: (command, owner) => {
          const def = patch(command, owner);
          return def && toDefinition(def, runner, (id) => composedIds.has(id) || !!extHost?.has(id));
        },
        context: (part) =>
          composition.extensions.has(part.id)
            ? contextOf(part)
            : { ...extensionContext, behaviors: behaviorsOf(part.id) },
        behaviors: registry,
        overrides: (spec.overrides ?? {}) as ExtensionHostPorts['overrides'],
        menu: menuHost,
        config,
        report: (issue) => log.report(issue),
        task: (label, work) => runTask(label, () => work()),
        composed: new Set(composition.parts.map((p) => p.id)),
        tracks: loadedTracks,
        labels: loadedLabels,
      };
      const made = new ExtensionHost(ports);
      // disposal began while its chunk loaded: nothing of it stays
      if (disposed) {
        await made.dispose();
        throw codedError('struct.plugin.disposed', codeMessage('struct.plugin.disposed'));
      }
      extHost = made;
      undo.push(() => made.dispose());
      return made;
    };
    const unknownExtension = (id: string) =>
      Promise.resolve({
        ok: false as const,
        code: 'struct.extension.unknown' as const,
        message: codeMessage('struct.extension.unknown', { id }),
      });
    const runTask = runTaskOf(tasks);

    // The models, then the commands, then each feature's wiring (plugin › Lifecycle).
    for (const part of eager) {
      if (!part.models) continue;
      let made: Readonly<Record<string, object>>;
      try {
        made = part.models(contextOf(part));
      } catch (e) {
        featureFailed(part, e);
      }
      if (composition.extensions.has(part.id)) {
        ext[part.id] = made;
        continue;
      }
      for (const [name, model] of Object.entries(made)) {
        if (name in models) {
          const code = 'struct.compose.duplicate-model';
          throw codedError(code, codeMessage(code, { name }), undefined, undefined, { name, feature: part.id });
        }
        models[name] = model;
      }
    }
    // The commands' context changes as the scene's roots do (plugin › Commands, Priority and aliases): what reads it (a
    // `when`'s reason, a priority, the menu's rows and Suggested) follows a load while the menu is open.
    const sceneModel = models.scene as StructSceneModel | undefined;
    if (sceneModel) {
      let roots = sceneModel.roots.value;
      const rootsSub = sceneModel.roots.subscribe((r) => {
        if (r === roots) return;
        roots = r;
        context.set({ ...context.value });
      });
      undo.push(() => rootsSub.unsubscribe());
    }

    // and as the canvas is made, attached or not made: what needs a view can be pressed while one is made
    const canvasSub = host.views.status.listen(() => context.set({ ...context.value }));
    undo.push(canvasSub);

    // One value of the scene by a name (plugin › Values): every eager part's words.
    const values = new StructValues({
      scene: sceneModel,
      state: host.engine.state.data,
      data: host.bridge.data,
      transactions: commands.transactions,
    });
    // The scene is another: a drag of a row, an eye or a value is of a thing no longer there (plugin › Models › Overlay).
    const dropEdits = () => commands.transactions.drop(isSceneEdit);
    const opened = (models as Partial<StructModels>).session?.lastOpen.listen(() => {
      dropEdits();
      values.forget();
    });
    // a story's step shown (the engine's whole state set)
    const shown = host.bridge.snapshotApplied.subscribe(dropEdits);
    undo.push(() => {
      opened?.();
      shown.unsubscribe();
      values.dispose();
    });
    for (const part of eager) if (part.values) values.add(part.values(contextOf(part)));

    const composed = new Set(eager.map((p) => p.id));
    const owners = new Map<string, string>();
    const definitions: CommandDefinition<StructCommandContext>[] = [];
    const overridden = new Set<string>();
    for (const part of eager) {
      let commands: readonly StructCommand[];
      try {
        commands = part.commands?.(contextOf(part)) ?? [];
      } catch (e) {
        featureFailed(part, e);
      }
      // the core's: the behaviors' commands (plugin › Behaviors › Commands)
      if (part.id === 'core') commands = [...commands, ...behaviorCommands(registry)];
      for (const command of commands) {
        const owner = owners.get(command.id);
        if (owner !== undefined) {
          const code = 'struct.compose.duplicate-command';
          throw codedError(code, codeMessage(code, { id: command.id, a: owner, b: part.id }), undefined, undefined, {
            id: command.id,
            owners: [owner, part.id],
          });
        }
        owners.set(command.id, part.id);
        const override = composition.commandOverrides.get(command.id);
        if (override?.part === part.id) overridden.add(command.id);
        if (override?.part === part.id && override.patch === null) continue;
        const def = override?.part === part.id ? ({ ...command, ...override.patch } as StructCommand) : command;
        definitions.push(toDefinition(def, runner, (id) => composed.has(id)));
      }
    }
    for (const lazyPart of lazyParts) {
      for (const c of lazyPart.stub.commands ?? [])
        if (composition.commandOverrides.get(c.id)?.part === lazyPart.id) overridden.add(c.id);
    }
    // An override names a command its own part registers, or a generated one under a prefix its part declared (EC-10:
    // applied when it is made); an id another part registers is no override of this one's.
    for (const [id, o] of composition.commandOverrides) {
      const registeredBy = owners.get(id);
      const ok =
        registeredBy === undefined ? overridden.has(id) || generated.owns(o.part, id) : registeredBy === o.part;
      if (!ok) {
        const part = `${o.part}.command.${id}`;
        throw codedError(
          'struct.compose.unknown-override',
          codeMessage('struct.compose.unknown-override', { id: part }),
          undefined,
          undefined,
          { id: part },
        );
      }
    }
    // A declared prefix covers only its owner's ids: another part's command under it is two owners of one id.
    for (const [owner, prefixes] of generated.declared)
      for (const [id, by] of owners)
        if (by !== owner && prefixes.some((p) => id.startsWith(`${p.prefix}.`))) {
          const code = 'struct.compose.duplicate-command';
          throw codedError(code, codeMessage(code, { id, a: by, b: owner }), undefined, undefined, {
            id,
            owners: [by, owner],
          });
        }
    // Kept past `dispose`: a run of a disposed plugin is refused with `struct.plugin.disposed` (the runner's).
    manager.register(definitions);

    // The extension host (plugin › Extensions), loaded only for a composition with extensions or at the first mount:
    // the lazy parts' stubs, the eager extensions' engine hooks and session parts.
    if (needsHost) await (await hostOf()).compose(lazyParts, eagerExtensions);

    for (const part of eager) {
      let dispose: undefined | FeatureDisposal;
      try {
        dispose = await part.init?.(contextOf(part));
      } catch (e) {
        featureFailed(part, e);
      }
      if (dispose) undo.push(dispose);
    }

    // What the menu reads (plugin › Commands › Menu): the composed parts (a format named twice fails creation), their
    // groups and the generated sources' registered as they are until a menu model shows them from `groupMin`.
    menuHost.add(eager);

    // The composed behaviors, after every feature's wiring (plugin › Behaviors › Composed): the person's kept layer
    // read first, then each in order; one whose override's params its params refuse fails creation.
    const kept = models.settings as SettingsModel | undefined;
    if (kept?.ids.includes(BehaviorsArea.id)) {
      const area = BehaviorsArea.id;
      registry.keep({
        read: () => kept.get(area),
        write: (id, l) => kept.set(area, { [id]: l }),
        listen: (fn) => kept.group(area).listen(fn),
      });
    }
    const keepLight = composition.behaviors.find((b) => b.behavior.id === KeepLight.id);
    if (keepLight?.patch.enabled && !config.persist.keep.restore) {
      const code = 'struct.compose.invalid-options';
      const problem = 'the scene is kept with config.persist.keep.restore, which is off';
      throw codedError(code, codeMessage(code, { id: KeepLight.id, problem }), undefined, undefined, {
        id: KeepLight.id,
      });
    }
    // a scene not kept has no behavior that keeps it, nor a switch for it
    const behaviors = config.persist.keep.restore
      ? composition.behaviors
      : composition.behaviors.filter((b) => b.behavior.id !== KeepLight.id);
    addComposed(registry, behaviors, (owner) => composition.extensions.has(owner), { engine: host.engine });
    for (const go of early.splice(0)) go();
    early = undefined;

    // a view's camera, look and images are the camera, canvas and export features' (each in the minimal spec)
    const viewOf = (v: { id: string; size: StructView['size']; dispose(): void }): StructView => {
      const m = models as unknown as StructModels;
      return {
        id: v.id,
        size: v.size,
        get camera() {
          return m.camera.view(v.id);
        },
        get canvas() {
          return m.canvas.look(v.id);
        },
        async image(request = {}) {
          const { signal, ...args } = request;
          const r = await commands.run(
            'export.image',
            { size: 'viewport', ...args, view: v.id },
            signal ? { signal } : {},
          );
          // a failure rejects with its specific code, else the run's outcome as the error's code
          if (!r.ok) throw Object.assign(new Error(r.message), { code: r.detail?.code ?? r.code, outcome: r.code });
          return r.value as ImageResult;
        },
        dispose: v.dispose,
      };
    };
    const views = new State<readonly StructView[]>([]);
    const viewsSub = host.views.views.subscribe((list) => {
      const before = views.value;
      views.set(list.map(viewOf));
      // `plugin.events.canvas`: each view attached or detached
      if (!registry.wants('canvas')) return;
      for (const v of list)
        if (!before.some((b) => b.id === v.id)) registry.emit('canvas', { kind: 'attached', viewId: v.id }, undefined);
      for (const b of before)
        if (!list.some((v) => v.id === b.id)) registry.emit('canvas', { kind: 'detached', viewId: b.id }, undefined);
    });
    undo.push(() => viewsSub.unsubscribe());
    // `plugin.events.frame`: after a frame drew, only while observed; `plugin.events.canvas`: the attached canvas
    // resized, its context lost or restored (the bridge's, from the engine's own subjects)
    const frames = host.bridge.canvas.subscribe((e) => {
      const viewId = () => views.value[0]?.id ?? config.views.defaultId;
      if (e.kind === 'drew') {
        if (registry.wants('frame')) registry.emit('frame', { viewId: viewId(), time: host.clock.now() }, undefined);
      } else if (e.kind === 'resized' || e.kind === 'context-lost' || e.kind === 'context-restored') {
        if (registry.wants('canvas')) registry.emit('canvas', { kind: e.kind, viewId: viewId() }, undefined);
      }
    });
    undo.push(() => frames.unsubscribe());

    const plugin: StructPluginInternals = {
      spec,
      config,
      commands,
      api: createApi((id, args, o) => manager.run(id, args, o)),
      behaviors: behaviorsApi(registry, (id, args, o) => manager.run(id, args, o)),
      runTask,
      extensions: {
        list: extensionList.asReadonly,
        load: (id) => extHost?.load(id) ?? unknownExtension(id),
        mount: async (extension) => {
          if (disposed) throw codedError('struct.plugin.disposed', codeMessage('struct.plugin.disposed'));
          return (await hostOf()).mount(extension);
        },
      },
      models: models as unknown as StructModels,
      value: values.value,
      targets,
      issues: log.issues,
      events: streams.events,
      on: (kind, fn, filter) => streams.on(kind, fn, filter),
      settle: (o) => (disposed ? Promise.resolve({ settled: true, pending: [] }) : host.settle(o, settleSources)),
      describe: (o) =>
        disposed
          ? Promise.resolve('Disposed: nothing is shown')
          : import('./reporting/describe.js')
              .then((m) => m.describePlugin(plugin, o))
              // (its code is not to be had: an answer still)
              .catch((e: Error) => `Not described: ${e.message}`),
      views: views.asReadonly,
      canvas: host.views.status,
      attachCanvas: async (canvas, o) => {
        const { backends } = (models as Partial<StructModels>).canvas ?? {};
        // said in the issues too: who made the page may read those alone (a page's console is not always at hand)
        const warn = (message: string) =>
          log.report({ code: 'struct.view.nothing-drawn', severity: 'warning', message, source: 'view' });
        const v = await host.views.attach(canvas, { ...o, warn, ...(backends ? { backends } : {}) });
        return views.value.find((s) => s.id === v.id) ?? viewOf(v);
      },
      detachCanvas: (view) => host.views.detach(typeof view === 'string' || view === undefined ? view : view.id),
      dispose() {
        if (disposed) return disposing;
        disposed = true;
        // A tool on ends first (its `end` runs, plugin › Tools › Tool mode); then what is in flight stops, while what it
        // runs on is still there.
        const tool = (models as Partial<StructModels>).tool?.value;
        disposing = (tool ? manager.run('tool.clear', {}).then(() => runner.stop()) : runner.stop()).then(disposeAll);
        return disposing;
      },
      host,
      runner,
      log,
      registry,
      input,
      streams,
      menuHost,
      tasks,
      addCommands: (owner, added) =>
        manager.register(
          added.flatMap((c) => {
            const def = patch(c, owner);
            return def ? [toDefinition(def, runner, (id) => composedIds.has(id))] : [];
          }),
        ),
    };
    return plugin;
  } catch (e) {
    await disposeAll();
    throw e;
  }
}
