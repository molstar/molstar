/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What each run and group stands in (plugin › Commands › Runner, An inner run): who asked for it, what it may read, the
// run it is part of and who is told, by the signals and the scopes the runs were given.

import type { Lane } from './lane.js';
import type { RunFrame, RunsInFlight } from './in-flight.js';
import { asks, innerScope } from './run-scope.js';
import { NoStep, type RunScope, type Standing, type StructRunOptions } from './types.js';

export type RunnerStart = Pick<
  StructRunOptions,
  'origin' | 'scope' | 'signal' | 'callerSignal' | 'pressed' | 'within' | typeof NoStep
>;

export class Standings {
  readonly #lane: Lane;
  readonly #inFlight: RunsInFlight;
  /** The open group's scope: its runs carry it (`@molstar/ui`'s group scope), what marks them as its. */
  #groupScope: RunScope | undefined;
  /** Each run by the signal its command was given: a run made with it is that run's (its origin travels with it). */
  readonly #bySignal = new WeakMap<AbortSignal, RunFrame>();
  /** Each run by the manager's own signal of it (`options.signal`), what a group joins it by. */
  readonly #byOuter = new WeakMap<AbortSignal, RunFrame>();

  /** The scopes of the open group's runs that are not the group's own. */
  #ofGroup = new WeakSet<RunScope>();
  /** The groups' standings by the signal their runs take: a run given it (`commands.run`) is the group's too. */
  readonly #bands = new WeakMap<AbortSignal, Standing>();
  /** The groups that are no step (`unrecorded`), by their scope. */
  readonly #unrecorded = new WeakSet<RunScope>();
  /** The groups a press made, each by its scope with its run id. */
  readonly #pressedGroups = new WeakMap<RunScope, number>();
  readonly #outer = new WeakMap<AbortSignal, AbortSignal>();

  constructor(lane: Lane, inFlight: RunsInFlight) {
    this.#lane = lane;
    this.#inFlight = inFlight;
  }

  /** The open group's scope. */
  get group(): RunScope | undefined {
    return this.#groupScope;
  }

  groupOpened(scope: RunScope): void {
    this.#groupScope = scope;
  }

  groupEnded(): void {
    this.#groupScope = undefined;
    this.#ofGroup = new WeakSet();
  }

  /** A run starts: `signal` is its command's, `callerSignal` the manager's of it. */
  started(signal: AbortSignal, callerSignal: AbortSignal, frame: RunFrame): void {
    this.#bySignal.set(signal, frame);
    this.#byOuter.set(callerSignal, frame);
    this.#outer.set(signal, callerSignal);
  }

  /** Whether the signal is one a run gave its command. */
  isOfRun(signal: AbortSignal | undefined): boolean {
    return !!signal && this.#bySignal.has(signal);
  }

  /** The id of the group a press made with this scope. */
  pressedGroup(scope: RunScope): number | undefined {
    return this.#pressedGroups.get(scope);
  }

  /** Whether the group with this scope is no step. */
  isUnrecorded(scope: RunScope): boolean {
    return this.#unrecorded.has(scope);
  }

  /** What a run or a group given this signal is part of: the run or the group whose signal it is. */
  #standingOf(signal: AbortSignal | undefined): Standing | undefined {
    if (!signal) return undefined;
    const frame = this.#bySignal.get(signal) ?? this.#byOuter.get(signal);
    if (!frame) return this.#bands.get(signal);
    const { scope, run, lane, group, pressed } = frame;
    return {
      scope,
      run,
      ...(lane !== undefined ? { lane } : {}),
      ...(group !== undefined ? { group } : {}),
      ...(pressed ? { pressed } : {}),
    };
  }

  /**
   * What a run or a group with these options may do and who hears of it (plugin › Commands › Runner, An inner run): the
   * one place that says it, for a run, a group's, a joined group's and one given another's signal.
   */
  stands(options: RunnerStart): Standing {
    const { within } = options;
    const by = this.#standingOf(options.callerSignal ?? options.signal);
    const lane = this.#lane.run;
    let scope = asks(options);
    let inLane: number | undefined;
    for (const outer of [within, by]) {
      if (!outer) continue;
      const of = lane && (lane.run === outer.run || lane.run === outer.lane || this.isOfGroup(outer.scope));
      if (of) inLane = lane.run;
      // what is in the lane is narrower while an open there reads as its file
      const now = of && lane.scope !== lane.own ? innerScope(outer.scope, lane.scope) : outer.scope;
      const inner = innerScope(scope, now);
      if (inner !== outer.scope && this.isOfGroup(outer.scope)) this.#ofGroup.add(inner);
      scope = inner;
    }
    const outer = by ?? within;
    const pressed = options.pressed ?? (outer ? !!outer.pressed : options.origin === 'person');
    return {
      scope: scope ?? { origin: 'person' },
      ...(outer?.run !== undefined ? { run: outer.run } : {}),
      ...(inLane !== undefined ? { lane: inLane } : {}),
      ...(outer?.group !== undefined ? { group: outer.group } : {}),
      ...(pressed ? { pressed: true } : {}),
    };
  }

  /**
   * `stands`, and the options as all that comes after reads them (the guards, the command, its `before`, its dry run):
   * a raw one, which may ask for more than it has, goes no further. `origin` is a person's by name for a press only, as
   * what is handed on in it says who is told.
   */
  settled(options: StructRunOptions): { readonly standing: Standing; readonly options: StructRunOptions } {
    const standing = this.stands(options);
    const { scope, pressed } = standing;
    const origin = scope.origin === 'person' && !pressed ? undefined : scope.origin;
    return { standing, options: { ...options, origin, scope, pressed: !!pressed } };
  }

  /** `stands` for a group: a scope of its own, by which the runner knows its runs, unless it joins the lane's. */
  groupStands(options: RunnerStart, label: string): Standing {
    const s = this.stands(options);
    const own = this.#lane.run?.own === s.scope || this.isOfGroup(s.scope) ? s : { ...s, scope: { ...s.scope } };
    if (own !== s && options[NoStep]) this.#unrecorded.add(own.scope);
    // one a press made is told once, by its title: its runs are part of it
    if (!own.pressed || own.run !== undefined) return own;
    const run = this.#inFlight.next();
    this.#pressedGroups.set(own.scope, run);
    return { ...own, run, group: label };
  }

  /** Whether a group is a press's own, not one a run made: ui tells its end (`commands.outcomes`). */
  isTold(group: Standing): boolean {
    return this.#pressedGroups.has(group.scope) && this.#pressedGroups.get(group.scope) === group.run;
  }

  /** A run's signal as ui knows it: the one a command got as its argument is the runner's own. */
  outer(signal: AbortSignal | undefined): AbortSignal | undefined {
    return (signal && this.#outer.get(signal)) ?? signal;
  }

  /** A group's runs take `signal`: one given it alone is the group's. A joined group's is its outer's. */
  bindGroup(signal: AbortSignal, standing: Standing) {
    if (!this.#bands.has(signal)) this.#bands.set(signal, standing);
  }

  /** Whether a scope is the open group's, or a run's of it. */
  isOfGroup(scope: RunScope): boolean {
    return !!this.#groupScope && (scope === this.#groupScope || this.#ofGroup.has(scope));
  }
}
