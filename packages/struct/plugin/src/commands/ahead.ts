/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What comes before a run waits for the lane (plugin › Commands › Runner, Before the lane; plugin › Loading, A load under
// way): what its command reads, the loads it waits for and its own place among them, and the loads a scene that was
// replaced no longer wants.

import type { AssetManager } from '@molstar/core/util/assets';
import type { AheadOf, RunAhead } from '@molstar/ui/commands/manager';
import { structuresThatCame } from '../models/scene-current.js';
import type { StructSceneModel } from '../models/scene.js';
import type { RunTasks } from '../models/tasks.js';
import { redactText } from '../security/text.js';
import type { StructTargetReader } from '../selection/reader.js';
import { structuresCalled } from '../selection/where.js';
import type { RunFrame, RunsInFlight } from './in-flight.js';
import type { Lane } from './lane.js';
import { firstMissed, type LoadEntry, type Loads, missed, type SceneNames, waitsFor } from './loads.js';
import { depthOf } from './run-scope.js';
import type { Standings } from './standing.js';
import { orStopped, type RunStops } from './stops.js';
import { structuresOf } from './structure-format.js';
import type {
  PreparedRun,
  RunScope,
  Standing,
  StructCommand,
  StructCommandContext,
  StructRunOptions,
} from './types.js';

export interface AheadHost {
  readonly lane: Lane;
  readonly inFlight: RunsInFlight;
  readonly standings: Standings;
  readonly stops: RunStops;
  isDisposed(): boolean;
  loads(): Loads;
  tasks(): RunTasks | undefined;
  targets(): StructTargetReader | undefined;
  /** Whether a run goes before the lane at all. */
  mayStart(def: StructCommand, args: object, ctx: StructCommandContext, options: StructRunOptions): boolean;
  /** The context a run of this scope reads by. */
  scoped(ctx: StructCommandContext, scope: RunScope): StructCommandContext;
}

export class Ahead {
  /** Each load's by its task, until it is over. */
  readonly #landing = new Map<number, LoadEntry>();
  /**
   * The last load asked for before a scene was replaced (`replacesScene`), by the run or group it is part of: once that
   * is done, and not taken back, those up to it are stopped.
   */
  readonly #replacing = new Map<number, number>();
  readonly #host: AheadHost;

  constructor(host: AheadHost) {
    this.#host = host;
  }

  /** The load whose task is `task`, until it is over. */
  load(task: number): LoadEntry | undefined {
    return this.#landing.get(task);
  }

  /** The run or group `root` replaced the scene as it was when `asked` was the last load asked for. */
  replacing(root: number, asked: number): void {
    this.#replacing.set(root, asked);
  }

  /** The run or group `root` failed: nothing it replaced stays. */
  notReplaced(root: number): void {
    this.#replacing.delete(root);
  }

  /** The run or group `root` is over (`isDone`: and not taken back). */
  sceneReplaced(root: number, isDone: boolean) {
    const asked = this.#replacing.get(root);
    if (asked === undefined) return;
    this.#replacing.delete(root);
    if (isDone) this.#host.loads().replaced(asked);
  }

  /**
   * What comes before a run waits for the lane (plugin › Commands › Runner, Before the lane), as ui's `ahead`: what its
   * command reads (`before`), the loads asked for before it (a load's own order, an edit of what they bring).
   */
  ahead(def: StructCommand, run: RunAhead<StructCommandContext>, ctx: StructCommandContext): AheadOf | undefined {
    const options = run.options as StructRunOptions;
    const { inFlight: runs, standings, stops } = this.#host;
    const loads = this.#host.loads();
    if (!def.before && !def.loads && !def.replacesScene && !loads.isAny) return undefined;
    const given = options.signal;
    if (this.#host.isDisposed() || standings.isOfRun(given)) return undefined;
    const settled = standings.settled(options);
    const { scope, pressed } = settled.standing;
    const standing = settled.options;
    const who = { pressed: !!pressed, isBehavior: depthOf(scope) > 0, origin: scope.origin };
    const scene = (ctx.models as { scene?: StructSceneModel }).scene;
    const { loads: waits, byName } = waitsFor({ def, given: run.given, ...who }, loads.pending, this.#names(ctx));
    if (def.replacesScene && !def.loads && !waits.length) {
      const asked = loads.last;
      return { start: () => Promise.resolve({ asked }), ended: () => {} };
    }
    if (!def.before && !def.loads && !waits.length) return undefined;
    let args = run.prepare() as object | undefined;
    let may = !!args && this.#host.mayStart(def, args, ctx, options);
    const label = may || waits.length ? def.loads?.((args ?? run.given) as never, standing) : undefined;
    if (!waits.length && !(may && (def.before || label !== undefined))) return undefined;
    // (one that shows another scene stops them)
    const isReplaced = !!def.replacesScene?.((args ?? run.given) as never);
    const earlier = label === undefined || isReplaced ? [] : [...loads.pending];
    const load = label === undefined ? undefined : loads.add(def, run.given, label, standing, who.pressed);
    // one task from the press to its end, the lane run its part: one sign, one Cancel
    const tasks = options.quiet ? undefined : this.#host.tasks();
    const task = runs.next();
    const frame: RunFrame = { run: task, command: def.id, scope, ...(pressed ? { pressed } : {}) };
    if (load) this.#landing.set(task, load);
    let stopNow = () => {};
    /** Its listeners, taken off with its end (a stop in the lane is heard by them too): a signal with one is kept. */
    const unheard: (() => void)[] = [];
    /**
     * `work` in flight, as a run is: it can be stopped, and what waits for the runs waits for it, until it is stopped
     * (`isUndone`: until it took back what it did, or the plugin ends).
     */
    const inFlight = async <T>(
      signal: AbortSignal,
      work: (signal: AbortSignal) => Promise<T>,
      isUndone = false,
    ): Promise<T> => {
      const stop = new AbortController();
      const own = AbortSignal.any([signal, stop.signal]);
      const stopping = () => {
        load?.set('stopping');
        tasks?.stopping(task);
      };
      own.addEventListener('abort', stopping, { once: true });
      unheard.push(() => own.removeEventListener('abort', stopping));
      const done = orStopped(work(own), isUndone ? stops.plugin : own);
      runs.set(task, { frame, args: args ?? run.given, stop, done: done.catch(() => {}) });
      try {
        return await done;
      } finally {
        runs.delete(task);
      }
    };
    let prepared: PreparedRun | undefined;
    /** One whose `again` failed: asked no more, let go of with the run. */
    let spent: PreparedRun | undefined;
    const before = async (signal: AbortSignal) => {
      if (!def.before || !may) return;
      try {
        const own = this.#host.scoped(ctx, scope);
        const reads =
          own.assets && tasks ? { ...own, assets: listedReads(own.assets, (id) => tasks.own(id, task)) } : own;
        const made = await def.before(args as never, reads, signal, standing);
        prepared = made;
        // stopped while it was made: nobody else lets go of it
        if (isOver) made?.dispose(false);
      } catch (e) {
        prepared = new FailedBefore(e);
      }
    };
    let isOver = false;
    const start = async (signal: AbortSignal) => {
      const isAny = byName || !who.pressed || !scene || !structuresThatCame(scene).length;
      const lost = isAny ? await firstMissed(waits, (over) => orStopped(over, signal)) : undefined;
      if (lost) throw missed(lost, def.nothing);
      if (waits.length) {
        // what it acts on is there now: read of it, not of the scene before
        args = run.prepare() as object | undefined;
        may = !!args && this.#host.mayStart(def, args, ctx, options);
      }
      await before(signal);
      // a load that failed holds nobody's place: its failure is told now
      if (!(prepared instanceof FailedBefore))
        for (const e of earlier) {
          if (e.isOver) continue;
          load!.set('waiting', e.label);
          tasks?.progress(task, { current: 0, max: 0, label: `After ${e.label}` });
          await orStopped(e.over, signal);
        }
      load?.set('waiting');
      return {
        ...(prepared ? { prepared } : {}),
        aheadRun: task,
        ...(load ? { asked: load.id - 1 } : {}),
      };
    };
    return {
      start: (signal, cancel) => {
        stopNow = cancel;
        load?.stops(cancel);
        if (signal.aborted) return Promise.reject(signal.reason);
        const title = label === undefined ? def.title : `Loading ${redactText(label)}`;
        tasks?.begin(frame, title, undefined, true, def.id, options.holds ?? def.holds ?? false, () => stopNow());
        return inFlight(signal, start);
      },
      ...(def.before
        ? {
            again: async (signal, cancel) => {
              stopNow = cancel;
              load?.stops(cancel);
              if (!prepared?.again) return undefined;
              try {
                return (await inFlight(signal, (s) => prepared!.again!(s), true)) ? { prepared } : undefined;
              } catch (e) {
                spent = prepared;
                prepared = new FailedBefore(e);
                return { prepared };
              }
            },
          }
        : {}),
      ended: (outcome) => {
        isOver = true;
        runs.delete(task);
        this.#landing.delete(task);
        for (const off of unheard) off();
        tasks?.end(task);
        spent?.dispose(false);
        prepared?.dispose(outcome.ok);
        load?.end(outcome.ok, outcome.ok || outcome.code === 'aborted' ? undefined : outcome.message);
      },
    };
  }

  /** Whether a structure a run names is not there and a load on its way brings it (ui's `awaited`). */
  awaits(def: StructCommand, given: object, ctx: StructCommandContext, options: StructRunOptions): boolean {
    if (!this.#host.loads().isAny) return false;
    const { scope, pressed } = this.#host.standings.settled(options).standing;
    const who = { pressed: !!pressed, isBehavior: depthOf(scope) > 0, origin: scope.origin };
    const { loads, byName } = waitsFor({ def, given, ...who }, this.#host.loads().pending, this.#names(ctx));
    return byName && loads.length > 0;
  }

  /** The scene's structures by name. */
  #names(ctx: StructCommandContext): SceneNames {
    return {
      model: (ctx.models as { scene?: StructSceneModel }).scene,
      targets: this.#host.targets(),
      // (one that several have is there: refused, not waited for)
      isThere: (name) => structuresCalled(name, structuresOf(ctx)).length > 0,
    };
  }

  /**
   * What a group of a page's or a script's waits for (plugin › Loading › A load under way): the loads the same code
   * asked for before it, whatever its runs name. Undefined: nothing. Rejects when one did not land.
   */
  groupWaits(options: StructRunOptions, own: Standing): Promise<void> | undefined {
    const { signal } = options;
    const { origin } = own.scope;
    if (!this.#host.loads().isAny || own.pressed || own.run !== undefined || depthOf(own.scope) > 0) return undefined;
    if (this.#host.lane.run?.own === own.scope || this.#host.standings.isOfRun(signal)) return undefined;
    const waits = this.#host.loads().pending.filter((e) => !e.pressed && e.origin === origin);
    if (!waits.length) return undefined;
    return (async () => {
      const { plugin } = this.#host.stops;
      const stop = signal ? AbortSignal.any([signal, plugin]) : plugin;
      const lost = await firstMissed(waits, (over) => orStopped(over, stop));
      if (lost) throw missed(lost);
    })();
  }
}

/** `assets`, each read told by its task's id: whose part it is. */
function listedReads(assets: AssetManager, own: (task: number) => void): AssetManager {
  return Object.assign(Object.create(assets) as AssetManager, {
    resolve: ((asset, type, options) => {
      const task = assets.resolve(asset, type, options);
      own(task.id);
      return task;
    }) as AssetManager['resolve'],
  });
}

/** `StructCommand.before` failed: its run fails with it, at its turn. */
export class FailedBefore implements PreparedRun {
  constructor(readonly error: unknown) {}
  dispose() {}
}
