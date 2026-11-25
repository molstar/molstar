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

import { derive, KeyedState, type ReadonlyState, State } from '@molstar/core/reactive';
import { Task } from '@molstar/core/task';
import type { RunFrame } from '../commands/runner.js';
import type { StructCommandManager } from '../commands/table.js';
import type { EngineTask } from '../engine/bridge.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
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
  /** False: it cannot stop once started (a command's `cancellable: false`), no Cancel is shown. */
  readonly cancellable: boolean;
  /** The plugin's clock when it started: a view shows it after `config.reporting.tasks.showAfterMs`. */
  readonly started: number;
}

/** What `plugin.runTask`'s async form is given. */
export interface TaskContext {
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
}

/** `plugin.runTask`: a core `Task`, or a label and an async function. */
export interface RunTask {
  <T>(task: Task<T>, options?: RunTaskOptions): Promise<T>;
  <T>(label: string, work: (ctx: TaskContext) => Promise<T>, options?: RunTaskOptions): Promise<T>;
}

/** `plugin.models.tasks`: read-only from outside; `cancel` aborts a task's root run (no `*.cancel` commands). */
export interface StructTasksModel {
  /** By id, a state per key. */
  readonly byId: Pick<KeyedState<string, StructTask>, 'get' | 'has' | 'key' | 'values'>;
  /** In the order they started. */
  readonly list: ReadonlyState<readonly StructTask[]>;
  /** A task is running. */
  readonly busy: ReadonlyState<boolean>;
  /** The task's children, in the order they started. */
  children(id: string): readonly StructTask[];
  /** Aborts the root of `id`'s tree (a command run's signal, a host task's) and every descendant's; false: none, or not cancellable. */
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
  begin(frame: RunFrame, label: string, parent: number | undefined, cancellable: boolean, uiCommand: string): void;
  progress(run: number, p: { current: number; max: number; label?: string }): void;
  end(run: number): void;
}

export const runTaskId = (run: number) => `run:${run}`;

export class StructTasks implements StructTasksModel, RunTasks {
  readonly #byId = new KeyedState<string, StructTask>();
  readonly #list = new State<readonly StructTask[]>([]);
  readonly #o: TasksOptions;
  /** A run's `@molstar/ui` run id (what the manager cancels), a host task's controller. */
  readonly #cancel = new Map<string, () => void>();
  /** The `@molstar/ui` runs a task stands for, while it runs. */
  readonly #claimed = new Set<number>();
  readonly #ui = new Map<string, number>();
  #serial = 0;
  readonly byId: StructTasksModel['byId'] = this.#byId;
  readonly list: ReadonlyState<readonly StructTask[]> = this.#list.asReadonly;
  readonly busy: ReadonlyState<boolean> = derive(this.#list, (l) => l.length > 0);

  constructor(options: TasksOptions) {
    this.#o = options;
  }

  children(id: string): readonly StructTask[] {
    return this.#list.value.filter((t) => t.parent === id);
  }

  cancel(id: string): boolean {
    let task = this.#byId.get(id);
    if (!task?.cancellable) return false;
    while (task.parent !== undefined) {
      const up = this.#byId.get(task.parent);
      if (!up) break;
      task = up;
    }
    if (!task.cancellable) return false;
    const root = task.id;
    // the root's run aborts its children through its signal; a host task below it has its own
    for (const t of [...this.#list.value]) if (t.id === root || this.#within(t, root)) this.#cancel.get(t.id)?.();
    return true;
  }

  // --- The runner's ------------------------------------------------------------------------------------------------

  begin(frame: RunFrame, label: string, parent: number | undefined, cancellable: boolean, uiCommand: string): void {
    const id = runTaskId(frame.run);
    // Its `@molstar/ui` run: the one of its command that is `running` and not yet a task's. Exact: the manager calls a
    // command right after its run turns `running` (a beside run in the same tick as it is added, a lane run when the
    // lane reaches it, one at a time), so no other unclaimed run of the command is running then; a queued one never is.
    // (`CommandRun` carries no signal to match by: a ui run id or signal on it would make this a lookup, plugin ›
    // Reporting › Tasks.)
    const runs = this.#o.commands().runs.value;
    let ui: number | undefined;
    for (const r of runs)
      if (r.command.id === uiCommand && r.status === 'running' && !this.#claimed.has(r.id) && (ui ?? Infinity) > r.id)
        ui = r.id;
    if (ui !== undefined) {
      const uiId = ui;
      this.#claimed.add(uiId);
      this.#ui.set(id, uiId);
      this.#cancel.set(id, () => this.#o.commands().cancel(uiId));
    }
    this.#add({
      id,
      label,
      run: frame.run,
      ...(parent !== undefined ? { parent: runTaskId(parent) } : {}),
      cancellable,
      started: this.#o.now(),
    });
  }

  progress(run: number, p: { current: number; max: number; label?: string }): void {
    const id = runTaskId(run);
    const t = this.#byId.get(id);
    if (t) this.#set({ ...t, progress: { current: p.current, max: p.max, ...(p.label ? { label: p.label } : {}) } });
  }

  end(run: number): void {
    this.#remove(runTaskId(run));
  }

  /** The engine's tasks reporting progress: each a child of the lane run in flight, else a root that cannot stop. */
  engine(list: readonly EngineTask[]): void {
    const live = new Set<string>();
    for (const e of list) {
      const id = `engine:${e.id}`;
      live.add(id);
      const t = this.#byId.get(id);
      if (t) {
        if (t.progress !== e.progress) this.#set({ ...t, progress: e.progress });
        continue;
      }
      const lane = this.#o.lane();
      this.#add({
        id,
        label: e.label,
        ...(lane ? { parent: runTaskId(lane.run), run: lane.run } : {}),
        progress: e.progress,
        cancellable: !!lane,
        started: this.#o.now(),
      });
    }
    for (const t of this.#list.value) if (t.id.startsWith('engine:') && !live.has(t.id)) this.#remove(t.id);
  }

  // --- A host's ----------------------------------------------------------------------------------------------------

  /** `plugin.runTask` (plugin › Reporting › Tasks). */
  readonly runTask: RunTask = (<T>(
    what: Task<T> | string,
    second?: ((ctx: TaskContext) => Promise<T>) | RunTaskOptions,
    third?: RunTaskOptions,
  ): Promise<T> => {
    const options = (typeof what === 'string' ? third : (second as RunTaskOptions | undefined)) ?? {};
    const label = typeof what === 'string' ? what : what.name;
    const id = `task:${++this.#serial}`;
    const ctl = new AbortController();
    const signal = options.signal ? AbortSignal.any([ctl.signal, options.signal]) : ctl.signal;
    const lane = this.#o.lane();
    const parent = options.parent ?? (lane ? runTaskId(lane.run) : undefined);
    const cancellable = options.cancellable ?? true;
    this.#add({
      id,
      label,
      ...(parent !== undefined ? { parent } : {}),
      ...(lane && options.parent === undefined ? { run: lane.run } : {}),
      cancellable,
      started: this.#o.now(),
    });
    if (cancellable) this.#cancel.set(id, () => ctl.abort());
    const progress = (p: TaskProgress) => {
      const t = this.#byId.get(id);
      if (t) this.#set({ ...t, progress: p });
    };
    const aborted = () => codedError('struct.task.aborted', codeMessage('struct.task.aborted', { label }));
    let work: Promise<T>;
    if (signal.aborted) work = Promise.reject(aborted());
    else if (typeof what === 'string') work = (second as (ctx: TaskContext) => Promise<T>)({ progress, signal });
    else {
      // a core Task: its progress is the task's, the task's signal requests its abort
      let requestAbort: ((reason?: string) => void) | undefined;
      const onAbort = () => requestAbort?.('Cancelled');
      signal.addEventListener('abort', onAbort, { once: true });
      work = what
        .run((p) => {
          requestAbort = p.canAbort ? p.requestAbort : undefined;
          const n = p.root.progress;
          progress(n.isIndeterminate ? 'indeterminate' : { current: n.current, max: n.max, label: n.message });
          if (signal.aborted) onAbort();
        }, 0)
        .finally(() => signal.removeEventListener('abort', onAbort));
    }
    return work.then(
      (v) => {
        this.#remove(id);
        return v;
      },
      (e) => {
        this.#remove(id);
        // an abort rejects as `aborted`, never logged as an error
        if (signal.aborted || Task.isAbort(e)) throw aborted();
        const code = 'struct.task.failed';
        this.#o.report({
          code,
          severity: 'error',
          message: codeMessage(code, { label, message: e instanceof Error ? e.message : String(e) }),
        });
        throw e;
      },
    );
  }) as RunTask;

  dispose(): void {
    for (const cancel of this.#cancel.values()) cancel();
    this.#cancel.clear();
  }

  // --- Inside ------------------------------------------------------------------------------------------------------

  #within(t: StructTask, root: string): boolean {
    for (let p = t.parent; p !== undefined; p = this.#byId.get(p)?.parent) if (p === root) return true;
    return false;
  }

  #add(t: StructTask) {
    this.#byId.set(t.id, t);
    this.#list.set([...this.#list.value, t]);
  }

  #set(t: StructTask) {
    this.#byId.set(t.id, t);
    this.#list.set(this.#list.value.map((x) => (x.id === t.id ? t : x)));
  }

  #remove(id: string) {
    if (!this.#byId.has(id)) return;
    this.#byId.delete(id);
    this.#cancel.delete(id);
    const ui = this.#ui.get(id);
    if (ui !== undefined) {
      this.#ui.delete(id);
      this.#claimed.delete(ui);
    }
    this.#list.set(this.#list.value.filter((t) => t.id !== id));
  }
}
