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
import { type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { CommandManager } from '@molstar/ui/commands/manager';
import type { CommandDefinition } from '@molstar/ui/commands/types';
import { BehaviorsArea, behaviorCommands, behaviorsApi } from './behaviors/commands.js';
import { addComposed, BehaviorRegistry } from './behaviors/registry.js';
import type { CommandRunEvent, StructBehaviors } from './behaviors/types.js';
import { toDefinition } from './commands/adapter.js';
import { createApi } from './commands/api.js';
import { Generated, type GeneratedCommands } from './commands/menu-generated.js';
import { MenuHost } from './commands/menu-host.js';
import { CommandRunner, type RunFrame, type RunObserver } from './commands/runner.js';
import type { StructApi, StructCommandManager } from './commands/table.js';
import type { RunScope, StructCommand, StructCommandContext, StructModels } from './commands/types.js';
import { compose } from './compose.js';
import { applyConfigPatch, DefaultStructPluginConfig, type StructPluginConfig } from './config.js';
import type { CanvasHost } from './engine/canvas-host.js';
import { createEngineHost, type EngineHost } from './engine/host.js';
import { StructInput } from './events/input.js';
import { StructEventStreams } from './events/streams.js';
import type { StructEvents, StructOn } from './events/types.js';
import {
  type AssetManagerProvider,
  type AssetReadSeam,
  memoryStorage,
  type StructClock,
  type StructMediaPort,
  type StructStorage,
} from './engine/ports.js';
import type { SettleOptions, SettleResult, SettleSource } from './engine/settle.js';
import { codeMessage } from './reporting/codes.js';
import type { StructSceneModel } from './models/scene.js';
import type { SettingsModel } from './features/settings/settings-model.js';
import { type RunTask, runTaskOf, StructTasks } from './models/tasks.js';
import type { CameraState } from './features/camera/model.js';
import type { CanvasLook } from './features/canvas/look.js';
import type { ImageRequest, ImageResult } from './features/export/plan.js';
import { StructTargetReader } from './selection/reader.js';
import type { TargetReader } from './selection/types.js';
import { codedError, isCodedError } from './reporting/errors.js';
import type { ExtensionHost, ExtensionHostPorts } from './extensions/host.js';
import { runLoadingStubs } from './extensions/stub-run.js';
import { previewPort } from './features/look/preview-port.js';
import type { ExtensionInfo, StructExtensions } from './extensions/types.js';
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

/** What one instance is given: its ports, Node-safe by default (plugin › Ports). */
export interface StructPluginOptions {
  /** Default: a new `DefaultAssetManager` per plugin, disposed with it. */
  assets?: AssetManagerProvider;
  /** Default: a manual clock. */
  clock?: StructClock;
  /** The read policy's seam over the assets port (the security part's). */
  readSeam?: AssetReadSeam;
  /** What is kept between visits. Default: in memory for the run. */
  storage?: StructStorage;
  /** Namespaces storage; one plugin per key on a page. Default none. */
  persistKey?: string;
  /** What plays a description's audio. Default none: `audio.*` is unsupported (headless). */
  media?: StructMediaPort;
}

/** A view on a canvas: one in v6 ('main'), the API plural. */
export interface StructView {
  readonly id: string;
  readonly size: ReadonlyState<readonly [w: number, h: number]>;
  /** Also `plugin.models.camera.view(id)` (the camera feature's). */
  readonly camera: ReadonlyState<CameraState>;
  /** The look: `scene.canvas[id]` in the session, edited by `canvas.set` (the canvas feature's). */
  readonly canvas: ReadonlyState<CanvasLook>;
  /** The one image path (`export.image` for this view): PNG bytes by default; rejects with the run's failure. */
  image(request?: Partial<ImageRequest>): Promise<ImageResult>;
  dispose(): void;
}

/** The one object a host gets. */
export interface StructPlugin {
  readonly spec: StructPluginSpec;
  /** The composed configuration. */
  readonly config: StructPluginConfig;
  /** `@molstar/ui`'s `CommandManager`, its `run` and `group` typed: every action is a command. */
  readonly commands: StructCommandManager;
  /** Typed helpers that run the same commands. */
  readonly api: StructApi;
  /** What it does on its own: list, register, update, switch off (plugin › Behaviors). */
  readonly behaviors: StructBehaviors;
  /** Reactive, read-only from outside. */
  readonly models: StructModels;
  /** Read text into targets, resolve them, print them back (plugin › Targets). */
  readonly targets: TargetReader;
  /** What composition and the current open reported. */
  readonly issues: ReadonlyState<readonly StructIssue[]>;
  /** What happened: a read-only stream per kind, beside the models' states (plugin › Events). */
  readonly events: StructEvents;
  /** A listener of one kind with a filter (surface, button, modifiers); returns the unlisten. */
  readonly on: StructOn;
  settle(options?: SettleOptions): Promise<SettleResult>;
  /** The attached views; one in v6. */
  readonly views: ReadonlyState<readonly StructView[]>;
  attachCanvas(host: CanvasHost, options?: { id?: string }): Promise<StructView>;
  /** The view, else every view; the scene stays. */
  detachCanvas(view?: StructView | string): void;
  /**
   * A host's own work as a task (in `models.tasks`, shown and cancelled as a command's; never a history step): a core
   * `Task`, or a label and an async function (plugin › Reporting › Tasks).
   */
  readonly runTask: RunTask;
  /** The extensions (plugin › Extensions): listed with their state, a lazy one loaded, one mounted at run time. */
  readonly extensions: StructExtensions;
  /** Stops what is in flight, then disposes creation backwards, awaiting each feature's disposal. */
  dispose(): Promise<void>;
}

/** The plugin's internals for its own modules and tests (never on the public type). */
export interface StructPluginInternals extends StructPlugin {
  readonly host: EngineHost;
  readonly runner: CommandRunner;
  readonly log: StructLog;
  /** The behaviors and the occurrences they hear (`plugin.events` builds on it). */
  readonly registry: BehaviorRegistry;
  /** The pointer and key input: the viewer forwards its surfaces' gestures and keys here. */
  readonly input: StructInput;
  readonly streams: StructEventStreams;
  /** What the command menu reads (plugin › Commands › Menu): the parts, the formats' slot, the groups. */
  readonly menuHost: MenuHost;
  /** The tasks behind `models.tasks` (the runner's and the bridge's writer). */
  readonly tasks: StructTasks;
}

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

/** Composes the engine spec, makes the engine, registers features and extensions (all or nothing), resolves. */
export async function createStructPlugin(
  spec: StructPluginSpec,
  options: StructPluginOptions = {},
): Promise<StructPlugin> {
  const config = applyConfigPatch(DefaultStructPluginConfig(), spec.config);
  const composition = compose(spec);
  const eager = composition.parts.filter((p): p is StructFeature => !isLazy(p));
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
      log.report({ code: e.code as `struct.${string}`, severity: 'error', message: e.message, source: 'engine' }),
    );
    undo.push(() => errors.unsubscribe());

    const runner = new CommandRunner({ engine: host.engine, config, log });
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
    const engineTasks = host.bridge.tasks.listen(() => tasks.engine(host.bridge.tasks.value));
    undo.push(() => {
      engineTasks();
      runner.tasks = undefined;
      tasks.dispose();
    });
    const models: Record<string, unknown> = { history: runner.history, log: log.model, ext, tasks: tasks.model };
    // The target reader (plugin › Targets): the core's, with the composed features' keywords and languages.
    // a lazy part's keywords are its stub's (plugin › Extensions › Lazy)
    const stubKeywords = composition.parts
      .filter(isLazy)
      .map((p) => ({ id: p.id, title: p.title, targets: { keywords: p.stub.keywords ?? [] } }) as StructFeature);
    const targets = new StructTargetReader({
      config,
      parts: [...eager, ...stubKeywords],
      engine: host.engine,
      scene: () => models.scene as StructSceneModel | undefined,
    });
    const context = new State<StructCommandContext>({ models: models as unknown as StructModels, targets });
    const manager = new CommandManager<StructCommandContext>({
      context,
      // the command menu's formats port (plugin › Commands › Menu): `target`, then the parts'
      formats: { get: (name) => menuHost.formats.get(name) },
      groupHooks: runner.groupHooks,
      // a browsed row's preview (plugin › Commands › Menu)
      preview: previewPort(),
    });
    // `context` and `views` are plain states: nothing to stop once what feeds them is (a core `State` has no dispose).
    undo.push(() => manager.retire());
    // Every group carries a scope of its own (its origin's, else a person's): its runs carry it too, which is how the
    // runner tells a group's runs from a beside run's (plugin › Behaviors › Events).
    const group = manager.group.bind(manager);
    manager.group = (label, fn, hooks, options = {}) =>
      group(label, fn, hooks, { ...options, scope: options.scope ?? { origin: options.origin ?? 'person' } });
    // A stub command's run loads its extension first, then runs (plugin › Extensions › Lazy): one outcome, the loaded
    // command's. The stub's own definition replays the same way for what runs it from inside (keys, the menu, a group).
    const run = manager.run.bind(manager);
    manager.run = runLoadingStubs(manager, context, () => extHost);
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
      runs: { scope: () => runner.scope() },
      behaviors: behaviorsOf('host'),
      canvasClicks: { take: (take) => input.takeCanvasClicks(take) },
      // the manager's runs and groups by id (plugin › Extensions)
      commands: {
        run: (id, args, o) => (commands.run as StructRunById)(id, args, o),
        group: (label, fn, hooks, o) => commands.group(label, fn as never, hooks, o),
        registered: (id) => commands.registered(id),
      },
      checkpoint: { add: (level) => runner.levels.add(level) },
      clock: host.clock,
    };
    // The lazy parts' sequence tracks (plugin › Sequence › Tracks): listed from their stubs, each drawing the loaded
    // part's own layer (a track not loaded yet draws nothing, said once as a track that failed)
    const loadedTracks = new Map<string, SequenceTrackProvider>();
    const lazyTracks: SequenceTrackProvider[] = composition.parts.filter(isLazy).flatMap((stub) =>
      (stub.stub.sequenceTracks ?? []).map((t) => ({
        id: t.id,
        label: t.label,
        owner: stub.id,
        loaded: () => loadedTracks.has(t.id),
        ...(t.auto ? { auto: t.auto } : {}),
        layer: (c: Parameters<SequenceTrackProvider['layer']>[0]) => {
          const loaded = loadedTracks.get(t.id);
          if (!loaded) throw new Error(`${stub.title} is not loaded yet`);
          return loaded.layer(c);
        },
      })),
    );
    // The lazy parts' label lines (plugin › Interaction › Labels): declared by their stubs, each the loaded part's own
    // `line` (none before it loads)
    const loadedLabels = new Map<string, LabelProvider>();
    const lazyLabels: LabelProvider[] = composition.parts.filter(isLazy).flatMap((stub) =>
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
        guard: (g) => runner.addGuard(g),
        scope: () => runner.scope(),
        scopeAssets: (p) => runner.scopeAssets(p),
        finish: (work) => runner.addFinish(work),
        narrow: (scope, work) => runner.narrow(scope, work),
        idle: () => runner.idle(),
      },
      commands,
      checkpoint: { add: (level) => runner.levels.add(level), list: () => runner.levels.list },
      composed: eager.filter((part) => !composition.extensions.has(part.id)),
      lazy: composition.parts.filter(isLazy),
      ...(options.media ? { media: options.media } : {}),
      events: {
        wants: (kind) => registry.wants(kind),
        emit: (kind, event) => after.emit(kind, event, runner.current()),
      },
      input: {
        registerHover: (sink, owner) => input.registerHover(sink, owner),
        keyInput: (key, modifiers, scope) => input.keyInput(key, modifiers, scope),
      },
      labels: [...eager.flatMap((p) => p.labels ?? []), ...lazyLabels],
      sequenceTracks: [...eager.flatMap((p) => p.sequenceTracks ?? []), ...lazyTracks],
      tools: eager.flatMap((p) => p.tools ?? []),
      engineData: host.bridge.data,
      views: host.views.views,
      canvasEvents: host.bridge.canvas,
      engineRepresentations: host.bridge.representations,
      engineTransitions: host.bridge.transitions,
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
          (c = { ...base, behaviors: behaviorsOf(part.id), generated: own } as StructFeatureContext),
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
      const { ExtensionHost } = await import('./extensions/host.js');
      const ports: ExtensionHostPorts = {
        engine: host.engine,
        models: models as unknown as StructModels,
        ext,
        commands,
        list: extensionList,
        run: (id, args, o) => run(id, args, o),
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
    for (const lazyPart of composition.parts.filter(isLazy)) {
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
    const lazyParts = composition.parts.filter(isLazy);
    const eagerExtensions = eager.filter((p) => composition.extensions.has(p.id));
    if (lazyParts.length || eagerExtensions.some((p) => (p as StructExtension).engineHook || p.session))
      await (await hostOf()).compose(lazyParts, eagerExtensions);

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
    addComposed(registry, composition.behaviors, (owner) => composition.extensions.has(owner), { engine: host.engine });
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
    // `plugin.events.frame`: after a frame drew, only while observed
    const frames = host.bridge.canvas.subscribe((e) => {
      if (e.kind !== 'drew' || !registry.wants('frame')) return;
      registry.emit(
        'frame',
        { viewId: views.value[0]?.id ?? config.views.defaultId, time: host.clock.now() },
        undefined,
      );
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
      targets,
      issues: log.issues,
      events: streams.events,
      on: (kind, fn, filter) => streams.on(kind, fn, filter),
      settle: (o) => (disposed ? Promise.resolve({ settled: true, pending: [] }) : host.settle(o, settleSources)),
      views: views.asReadonly,
      attachCanvas: async (canvas, o) => {
        const v = await host.views.attach(canvas, o);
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
    };
    return plugin;
  } catch (e) {
    await disposeAll();
    throw e;
  }
}
