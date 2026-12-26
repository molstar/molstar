/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.models.tasks` and `plugin.runTask` (plugin › Reporting › Tasks): what is running, by id. A command run is one
// task (`run:<n>`, `run` the id `plugin.events.command` carries), its progress what it reports through `onProgress`; a
// run inside a group or inside another run is a child of it; the engine's tasks during a lane run are its children
// (`engine:<n>`); a host's own work (`runTask`) is one too (`task:<n>`), nested under the lane run it is called in.
// Cancel is the signal only: `cancel(id)` aborts the root's run (through the manager, so the run ends `aborted`) and
// every descendant's own. Tasks are never history steps.
//
// Progress allocates nothing per update: a task's progress is written in place and its publish coalesced to one per
// microtask (a new task object for the keyed state, the list's version raised; the list is made when read).

import { derive, KeyedState, type ReadonlyState, State } from '@molstar/core/reactive';
import type { Task } from '@molstar/core/task';
import { madeBy, type RunFrame } from '../commands/in-flight.js';
import type { StructCommandManager } from '../commands/table.js';
import type { StructOrigin } from '../commands/types.js';
import type { EngineTask } from '../engine/bridge.js';
import type { StructIssue } from '../reporting/log.js';

export type TaskProgress =
  | { readonly current: number; readonly max: number; readonly label?: string }
  | 'indeterminate';

/** A running task: a command run, engine work inside one, or a host's own work. */
export interface StructTask {
  readonly id: string;
  /** "Loading 1CBS", "Computing interactions". */
  readonly label: string;
  /** Nested: a group's runs, a load's engine work, a host's task inside a run. */
  readonly parent?: string;
  /** The command run it belongs to (`plugin.events.command`'s run id). */
  readonly run?: number;
  readonly progress?: TaskProgress;
  /**
   * The line the work says now when it has one (an engine task's progress message: "Downloading... 1.20 MB", a read
   * whose length is unknown reports its bytes only there); undefined when it says none.
   */
  readonly message?: string;
  /** False: it cannot stop once started (a command's `cancellable: false`, engine work outside a run), no Cancel. */
  readonly cancellable: boolean;
  /** It was stopped and has not ended yet: what it did is taken back. */
  readonly stopping?: true;
  /** The plugin's clock when it started: a view shows it after `config.reporting.tasks.showAfterMs`. */
  readonly started: number;
  /** It holds the app while it runs (its command's or run's `holds`, a host task's option): a viewer's overlay. */
  readonly holds?: boolean;
  /** Who asked for the run it is; none for work of no run (the engine's, a host's own task). */
  readonly origin?: StructOrigin;
  /** What made the run it is (`CommandRunEvent.by`). */
  readonly by?: 'press' | 'behavior';
}

/** What `plugin.runTask`'s async form is given. */
export interface TaskContext {
  /** Its task's id in `models.tasks`: the `parent` of the work it starts as tasks of their own (its parts). */
  readonly id: string;
  progress(p: { current: number; max: number; label?: string } | 'indeterminate'): void;
  readonly signal: AbortSignal;
}

/** `plugin.runTask`'s options: the caller's signal aborts it too; inside a lane run it nests under the run. */
export interface RunTaskOptions {
  readonly signal?: AbortSignal;
  /** Default true. */
  readonly cancellable?: boolean;
  /** Another task to nest under; default the lane run it is called in, if any. */
  readonly parent?: string;
  /** It holds the app while it runs (a viewer's overlay; v5's `useOverlay`); default false. */
  readonly holds?: boolean;
}

/** `plugin.runTask`: a core `Task`, or a label and an async function. */
export interface RunTask {
  <T>(task: Task<T>, options?: RunTaskOptions): Promise<T>;
  <T>(label: string, work: (ctx: TaskContext) => Promise<T>, options?: RunTaskOptions): Promise<T>;
}

/** `plugin.models.tasks`: a read-only facade; `cancel` aborts a task's root (no `*.cancel` commands). */
export interface StructTasksModel {
  /** By id, a state per key. */
  readonly byId: Pick<KeyedState<string, StructTask>, 'get' | 'has' | 'key' | 'values'>;
  /** In the order they started. */
  readonly list: ReadonlyState<readonly StructTask[]>;
  /** A task is running. */
  readonly busy: ReadonlyState<boolean>;
  /** The task's children, in the order they started. */
  children(id: string): readonly StructTask[];
  /** Aborts the root of `id`'s tree and every descendant's own; false: none, or not cancellable. */
  cancel(id: string): boolean;
}

declare module '../commands/types.js' {
  interface StructModels {
    /** What is running (plugin › Reporting › Tasks). */
    readonly tasks: StructTasksModel;
  }
}

export interface TasksOptions {
  readonly commands: () => StructCommandManager;
  readonly now: () => number;
  /** The lane run in flight: a host task or engine work started now is its child. */
  readonly lane: () => RunFrame | undefined;
  report(issue: StructIssue): void;
}

/** What the runner tells: each run and group from its start to its end, and a run's progress. */
export interface RunTasks {
  begin(
    frame: RunFrame,
    label: string,
    parent: number | undefined,
    cancellable: boolean,
    uiCommand: string,
    holds?: boolean,
    /** What its Cancel does; none: its `@molstar/ui` run is stopped, the one that starts now. */
    cancel?: () => void,
  ): void;
  /** An engine task (a read a run makes before the lane) is that run's part. */
  own(engineTask: number, run: number): void;
  progress(run: number, p: { current: number; max: number; label?: string }): void;
  /** It was stopped, by its Cancel or another way. */
  stopping(run: number): void;
  end(run: number): void;
}

export const runTaskId = (run: number) => `run:${run}`;

type Writable<T> = { -readonly [K in keyof T]: T[K] };
type Progress = Writable<Exclude<TaskProgress, string>>;

/** A task as the model holds it: written in place. */
interface Entry {
  task: Omit<Writable<StructTask>, 'progress'> & { progress?: Progress | 'indeterminate' };
  /** Aborts it: its run through the manager, a host task's controller. */
  cancel?: () => void;
  /** The `@molstar/ui` run it stands for. */
  ui?: number;
  dirty: boolean;
}

export class StructTasks implements RunTasks {
  readonly #entries = new Map<string, Entry>();
  readonly #runs = new Map<number, Entry>();
  readonly #byId = new KeyedState<string, StructTask>();
  readonly #version = new State(0);
  readonly #o: TasksOptions;
  readonly #claimed = new Set<number>();
  readonly #dirty: Entry[] = [];
  #scheduled = false;
  #serial = 0;
  /** What `plugin.models.tasks` is: no way to write. */
  readonly model: StructTasksModel;

  constructor(options: TasksOptions) {
    this.#o = options;
    const byId = this.#byId;
    const list = derive(this.#version, () => [...this.#entries.values()].map((e) => e.task as StructTask));
    this.model = {
      byId: {
        get: (k) => byId.get(k),
        has: (k) => byId.has(k),
        key: (k) => byId.key(k),
        get values() {
          return byId.values;
        },
      },
      list,
      busy: derive(this.#version, () => this.#entries.size > 0),
      children: (id) => list.value.filter((t) => t.parent === id),
      cancel: (id) => this.#cancelTree(id),
    };
  }

  // --- The runner's ------------------------------------------------------------------------------------------------

  begin(
    frame: RunFrame,
    label: string,
    parent: number | undefined,
    cancellable: boolean,
    uiCommand: string,
    holds = false,
    cancel?: () => void,
  ): void {
    const id = runTaskId(frame.run);
    // Its `@molstar/ui` run: the one of its command that is `running` and not yet a task's. Exact: the manager calls a
    // command right after its run turns `running` (a beside run in the same tick as it is added, a lane run when the
    // lane reaches it, one at a time), so no other unclaimed run of the command is running then; a queued one never is.
    // (`CommandRun` carries no signal to match by: a ui run id or signal on it would make this a lookup.)
    let ui: number | undefined;
    for (const r of cancel ? [] : this.#o.commands().runs.value)
      if (r.command.id === uiCommand && r.status === 'running' && !this.#claimed.has(r.id) && (ui ?? Infinity) > r.id)
        ui = r.id;
    const entry = this.#add({
      id,
      label,
      run: frame.run,
      ...(parent !== undefined ? { parent: runTaskId(parent) } : {}),
      cancellable,
      started: this.#o.now(),
      ...(holds ? { holds: true } : {}),
      origin: frame.scope.origin,
      ...madeBy(frame),
    });
    this.#runs.set(frame.run, entry);
    if (cancel) entry.cancel = cancel;
    if (ui !== undefined) {
      const uiId = ui;
      this.#claimed.add(uiId);
      entry.ui = uiId;
      entry.cancel = () => this.#o.commands().cancel(uiId);
    }
  }

  progress(run: number, p: { current: number; max: number; label?: string }): void {
    const e = this.#runs.get(run);
    if (e) this.write(e, p.current, p.max, p.label);
  }

  stopping(run: number): void {
    const e = this.#runs.get(run);
    if (!e || e.task.stopping) return;
    e.task = { ...e.task, stopping: true, cancellable: false };
    this.#byId.set(e.task.id, e.task);
    this.#version.set(this.#version.value + 1);
  }

  end(run: number): void {
    const e = this.#runs.get(run);
    this.#runs.delete(run);
    if (!e) return;
    this.#remove(e);
    // its reads end with it, what of them is still being stopped is nobody's to see
    for (const x of [...this.#entries.values()])
      if (x.task.parent === e.task.id && x.task.id.startsWith('engine:')) this.#remove(x);
  }

  /** The runs of the engine tasks that are not the lane run's, while they are listed. */
  readonly #owned = new Map<number, number>();

  own(engineTask: number, run: number): void {
    this.#owned.set(engineTask, run);
  }

  /** The engine's tasks reporting progress: each a child of the lane run in flight, else a root that cannot stop. */
  engine(list: readonly EngineTask[]): void {
    let live: Set<string> | undefined;
    for (const t of list) {
      const id = `engine:${t.id}`;
      (live ??= new Set()).add(id);
      const e = this.#entries.get(id);
      if (e) {
        const p = t.progress;
        e.task.message = t.message || undefined;
        if (p === 'indeterminate') this.write(e, 'indeterminate');
        else this.write(e, p.current, p.max);
        continue;
      }
      const owner = this.#owned.get(t.task);
      const run = owner ?? this.#o.lane()?.run;
      const parent = run === undefined ? undefined : this.#runs.get(run);
      if (owner !== undefined && !parent) continue;
      this.#add({
        id,
        label: t.label,
        // a child of the lane run while it is one; an orphan (no run) cannot stop
        ...(parent ? { parent: parent.task.id, run: run! } : {}),
        progress: t.progress === 'indeterminate' ? t.progress : { ...t.progress },
        ...(t.message ? { message: t.message } : {}),
        cancellable: !!parent && parent.task.cancellable,
        started: this.#o.now(),
      });
    }
    for (const e of [...this.#entries.values()])
      if (e.task.id.startsWith('engine:') && !live?.has(e.task.id)) this.#remove(e);
    for (const [task, run] of this.#owned)
      if (!this.#runs.has(run) && !list.some((t) => t.task === task)) this.#owned.delete(task);
  }

  // --- A host's ----------------------------------------------------------------------------------------------------

  /** A host task listed now, its work run by `run-task.ts`: its entry, its signal, its progress writer, its end. */
  host(label: string, options: RunTaskOptions) {
    const id = `task:${++this.#serial}`;
    const ctl = new AbortController();
    const signal = options.signal ? AbortSignal.any([ctl.signal, options.signal]) : ctl.signal;
    const lane = this.#o.lane();
    const parent = options.parent ?? (lane && this.#runs.has(lane.run) ? runTaskId(lane.run) : undefined);
    const cancellable = options.cancellable ?? true;
    const entry = this.#add({
      id,
      label,
      ...(parent !== undefined ? { parent } : {}),
      ...(lane && options.parent === undefined ? { run: lane.run } : {}),
      cancellable,
      started: this.#o.now(),
      ...(options.holds ? { holds: true } : {}),
    });
    if (cancellable) entry.cancel = () => ctl.abort();
    return {
      id,
      signal,
      progress: (p: TaskProgress) =>
        p === 'indeterminate' ? this.write(entry, p) : this.write(entry, p.current, p.max, p.label),
      end: () => this.#remove(entry),
      report: (issue: StructIssue) => this.#o.report(issue),
    };
  }

  dispose(): void {
    for (const e of this.#entries.values()) e.cancel?.();
  }

  // --- Inside ------------------------------------------------------------------------------------------------------

  /** A task's progress, in place; published once a microtask. */
  write(e: Entry, current: number | 'indeterminate', max = 0, label?: string): void {
    const t = e.task;
    if (current === 'indeterminate') t.progress = current;
    else if (t.progress && t.progress !== 'indeterminate') {
      t.progress.current = current;
      t.progress.max = max;
      if (label !== undefined || t.progress.label !== undefined) t.progress.label = label;
    } else t.progress = label === undefined ? { current, max } : { current, max, label };
    if (!e.dirty) {
      e.dirty = true;
      this.#dirty.push(e);
    }
    if (!this.#scheduled) {
      this.#scheduled = true;
      queueMicrotask(this.#flush);
    }
  }

  /** What is written goes out now (else at the microtask). */
  publish(): void {
    this.#flush();
  }

  readonly #flush = () => {
    if (!this.#scheduled) return;
    this.#scheduled = false;
    const dirty = this.#dirty;
    for (let i = 0; i < dirty.length; i++) {
      const e = dirty[i];
      e.dirty = false;
      // a new task object a publish (its progress the same, written in place): what follows a key is told
      if (this.#entries.get(e.task.id) !== e) continue;
      e.task = { ...e.task };
      this.#byId.set(e.task.id, e.task);
    }
    dirty.length = 0;
    this.#version.set(this.#version.value + 1);
  };

  #cancelTree(id: string): boolean {
    let e = this.#entries.get(id);
    if (!e?.task.cancellable) return false;
    for (let up = e; up.task.parent !== undefined; ) {
      const p = this.#entries.get(up.task.parent);
      if (!p) break;
      e = up = p;
    }
    if (!e.task.cancellable) return false;
    const root = e.task.id;
    // the root's run aborts its children through its signal; a host task below it has its own
    for (const x of [...this.#entries.values()]) if (x === e || this.#within(x, root)) x.cancel?.();
    return true;
  }

  #within(x: Entry, root: string): boolean {
    for (let p = x.task.parent; p !== undefined; p = this.#entries.get(p)?.task.parent) if (p === root) return true;
    return false;
  }

  #add(task: Entry['task']): Entry {
    const e: Entry = { task, dirty: false };
    this.#entries.set(task.id, e);
    this.#byId.set(task.id, task);
    this.#version.set(this.#version.value + 1);
    return e;
  }

  #remove(e: Entry) {
    const id = e.task.id;
    if (this.#entries.get(id) !== e) return;
    this.#entries.delete(id);
    this.#byId.delete(id);
    if (e.ui !== undefined) this.#claimed.delete(e.ui);
    this.#version.set(this.#version.value + 1);
  }
}

/** `plugin.runTask` over the tasks: listed at once, its work run by its own chunk (`run-task.ts`). */
export function runTaskOf(tasks: StructTasks): RunTask {
  return (<T>(
    what: Task<T> | string,
    second?: ((ctx: TaskContext) => Promise<T>) | RunTaskOptions,
    third?: RunTaskOptions,
  ): Promise<T> => {
    const options = (typeof what === 'string' ? third : (second as RunTaskOptions | undefined)) ?? {};
    const label = typeof what === 'string' ? what : what.name;
    const host = tasks.host(label, options);
    const work = typeof what === 'string' ? (second as (ctx: TaskContext) => Promise<T>) : what;
    return import('./run-task.js').then((m) => m.runTaskWork(host, label, work));
  }) as RunTask;
}
