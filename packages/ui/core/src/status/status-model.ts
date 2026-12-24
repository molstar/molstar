/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { batch, KeyedState, type ReadonlyState, ReactiveModel, State } from '@molstar/core/reactive';
import type { Action } from '../components/action/action.js';
import { type LogEntry, LogModel } from '../log/log-model.js';

// What a status line shows (status §1): the latest message (it fades; an error stays until dismissed), the running
// tasks. DOM-free (status §1): its timer is injected, its messages go into a
// `LogModel`, so a headless host posts, reads and saves the same.

export type StatusKind = 'info' | 'success' | 'warning' | 'error';

/**
 * A message posted: its log entry (no source: a message), its kind, its scope (status §1: what it is about, a plain
 * string the app chooses, e.g. a pane's id; the line of that scope shows it; none: the line that takes the rest), and
 * its actions.
 */
export type StatusMessage = LogEntry & {
  readonly kind: StatusKind;
  readonly scope?: string;
  readonly actions?: readonly Action[];
  /** How long it stays on show (ms, status §1: `messageMs`, or as posted); none for an error (it stays). */
  readonly ms?: number;
};

/** What `post` takes beside the text and the kind. */
export interface StatusPostOptions {
  /** Said after the text, muted (what to do: "Check the id, or try another source."; how long it took: "12 ms"). */
  readonly detail?: string;
  /** What it is about (status §1): the line of that scope shows it. */
  readonly scope?: string;
  /** What it offers to do (status §1: Retry, Show): buttons after its text; a run dismisses it unless it posts again. */
  readonly actions?: readonly Action[];
  /**
   * Written into the log (default true); false: shown and said only (status §1: already in the log, written by what
   * failed, or a cancel, which logs nothing).
   */
  readonly log?: boolean;
  /**
   * A step costly to redo (a load, a removal): it stays longer (status §1, `messageMs`), its Undo within reach.
   */
  readonly costly?: boolean;
  /**
   * How long this one stays (ms at the default setting, scaled by the person's: status §1), in place of `messageMs`'s
   * time. For a message whose actions are an offer to read and answer ("Open the newer copy?", about 20 s). Not for a
   * routine one that only carries an Undo: it would stay long after it was read (`costly` is for a step whose Undo
   * matters more). Ignored for an error (it stays) and unless positive and finite.
   */
  readonly ms?: number;
  /**
   * Said (default true); false: shown (and logged) only, not said (status §1: the part it came from said the same
   * words, a help view's key change, so one path speaks).
   */
  readonly spoken?: boolean;
}

/** The default time a message stays (ms, status §1): most actions are read at a glance. */
export const DefaultFadeMs = 3000;

/**
 * How long a message stays (status §1): `base` (the person's setting), twice it for a costly step (a load, a removal),
 * and more for a long message (40 ms a character past 60, the reading time), at most three times `base`.
 */
export function messageMs(base: number, text: string, costly = false): number {
  const reading = Math.max(0, text.length - 60) * 40;
  return Math.round(Math.min(base * 3, base * (costly ? 2 : 1) + reading));
}

/** The longest time a timer takes (a longer one would run out at once). */
const MostMs = 2 ** 31 - 1;

/** How long a message posted with its own time stays (status §1): `ms` scaled by the person's setting; none if unfit. */
function ownMs(base: number, ms: number | undefined): number | undefined {
  if (ms === undefined || !Number.isFinite(ms) || ms <= 0) return undefined;
  return Math.min(MostMs, Math.round((ms * base) / DefaultFadeMs));
}

export interface StatusTask {
  readonly id: string;
  readonly label: string;
  /** A part of that task (status §1: a load's download, parse, build): shown in its pill, not a pill of its own. */
  readonly parent?: string;
  /** 0..1, or undefined when indeterminate. */
  readonly progress?: number;
  /** Words for its progress ("1.2 of 3.4 MB", "1.20 MB"): shown beside its label instead of the share. */
  readonly detail?: string;
  /**
   * A part for the tasks list only: not shown as a part in its root's pill (an engine step whose name is the app's
   * own, not a person's words).
   */
  readonly listOnly?: boolean;
  /** It holds the whole app while it runs (an export): the app shows it over everything, not in the status line. */
  readonly overlay?: boolean;
  abort?(): void;
}

/** The fade's timer (the globals by default; a test or a host gives its own). */
export interface StatusTimers {
  setTimeout(fn: () => void, ms: number): unknown;
  clearTimeout(id: unknown): void;
}

export interface StatusModelOptions {
  /** How long a message stays on show (`DefaultFadeMs`, a setting: `setFadeMs`); errors stay until dismissed. */
  readonly fadeMs?: number;
  /**
   * How long a task runs before it shows (ms, status §1; default 0: at once): one that ends before is never seen, and
   * one that shows is said once, by its label. A task's parts show with it.
   */
  readonly taskWaitMs?: number;
  /** The log its messages are written into (one is made when absent). */
  readonly log?: LogModel;
  readonly timers?: StatusTimers;
}

/** Tasks given together that wait for one timer. */
interface TaskWait {
  readonly ids: Set<string>;
  timer: unknown;
}

const GlobalTimers: StatusTimers = {
  setTimeout: (fn, ms) => setTimeout(fn, ms),
  clearTimeout: (id) => clearTimeout(id as ReturnType<typeof setTimeout>),
};

/**
 * The status (status §1): `post` a message (on show, said, in the log), `announce` (said only), `dismiss`; tasks from
 * two writers (`putTask`/`removeTask` one by one, `setTasks` mirroring a source whole, never dropping put ones), kept
 * by id (`taskIds`, `task(id)`) so a progress event tells one pill.
 */
export class StatusModel extends ReactiveModel {
  #fadeMs: number;
  /** When the message on show started fading, and how long it had then (its timer held while hovered or focused). */
  #fadeFrom = 0;
  #fadeLeft = 0;
  #held = false;
  /** The log its messages go into (the status line's history; a Log view shows it). */
  readonly log: LogModel;
  readonly #timers: StatusTimers;
  readonly #ownsLog: boolean;
  readonly #current = new State<StatusMessage | undefined>(undefined);
  readonly #spoken = new State('');
  // none twice in a row is no change: a waiting task's progress wakes nobody
  readonly #tasks = new State<readonly StatusTask[]>([], (a, b) => a === b || (!a.length && !b.length));
  readonly #lineTasks = new KeyedState<string, StatusTask>();
  readonly #taskIds = new State<readonly string[]>([], sameIds);
  readonly #parts = new KeyedState<string, readonly string[]>();
  readonly #tree = new State<readonly StatusTaskRow[]>([], sameTree);
  /** The tasks put one by one (`putTask`): `setTasks` leaves them. */
  readonly #put = new Set<string>();
  readonly #asked = new State<{ readonly id: string; readonly back?: () => boolean } | undefined>(undefined);
  /** Every task given, those still waiting too (`taskWaitMs`): the states hold what shows. */
  #given: readonly StatusTask[] = [];
  readonly #taskWaitMs: number;
  /** The tasks given that still wait, each with those that came with it (one timer for all of them). */
  readonly #waits = new Map<string, TaskWait>();
  /** The tasks given that waited their time. */
  readonly #past = new Set<string>();
  /** The tasks that came on show, said or under one that was: none is said again. */
  readonly #shown = new Set<string>();
  #fade: unknown;
  /** The ids of messages not logged: below zero, apart from the log's. */
  #unlogged = 0;

  constructor(options: StatusModelOptions = {}) {
    super();
    this.#fadeMs = options.fadeMs ?? DefaultFadeMs;
    this.#taskWaitMs = options.taskWaitMs ?? 0;
    this.#ownsLog = !options.log;
    this.log = options.log ?? new LogModel();
    this.#timers = options.timers ?? GlobalTimers;
  }

  /** How long a message stays on show (ms); errors stay. */
  get fadeMs(): number {
    return this.#fadeMs;
  }

  /** The person's setting (status §1: 3 s by default): the next message takes it (`messageMs`). */
  setFadeMs(ms: number): void {
    this.#fadeMs = Math.max(0, ms);
  }

  /**
   * Holds the fade of the message on show while it is hovered or focused (status §1, the toast's band held with it);
   * released, it goes on from where it was. Only that message (`id`); an error never fades.
   */
  hold(id: number, on: boolean): void {
    if (this.#current.value?.id !== id || this.#current.value.kind === 'error' || on === this.#held) return;
    this.#held = on;
    if (on) {
      if (this.#fade === undefined) return;
      this.#fadeLeft = Math.max(0, this.#fadeLeft - (Date.now() - this.#fadeFrom));
      this.#timers.clearTimeout(this.#fade);
      this.#fade = undefined;
    } else this.#startFade(id, this.#fadeLeft);
  }

  #startFade(id: number, ms: number): void {
    this.#timers.clearTimeout(this.#fade);
    this.#fadeFrom = Date.now();
    this.#fadeLeft = ms;
    this.#fade = this.#timers.setTimeout(() => this.dismiss(id), ms);
  }

  /** The message on show, if any. */
  get current(): ReadonlyState<StatusMessage | undefined> {
    return this.#current.asReadonly;
  }

  /**
   * What the one polite live region says: the latest message posted or announced. A repeat of the same words differs
   * by a trailing no-break space, so it is said again.
   */
  get spoken(): ReadonlyState<string> {
    return this.#spoken.asReadonly;
  }

  /** Every task that shows (past its wait, `taskWaitMs`), overlay ones too. */
  get tasks(): ReadonlyState<readonly StatusTask[]> {
    return this.#tasks.asReadonly;
  }

  /** The ids of the tasks the status line shows (all but `overlay`), in order; told when they change, not on progress. */
  get taskIds(): ReadonlyState<readonly string[]> {
    return this.#taskIds.asReadonly;
  }

  /** A task by id (a root or a part, not an overlay one): told when its record changes (its progress), undefined once gone. */
  task(id: string): ReadonlyState<StatusTask | undefined> {
    return this.#lineTasks.key(id);
  }

  /** A task's parts' ids (status §1), in order; told when they change, not on progress. */
  parts(id: string): ReadonlyState<readonly string[] | undefined> {
    return this.#parts.key(id);
  }

  /** Every task but overlay ones as a tree, depth first (a tasks view's rows); told when the ids change. */
  get taskTree(): ReadonlyState<readonly StatusTaskRow[]> {
    return this.#tree.asReadonly;
  }

  /** Says `text` to screen readers only: nothing on show, nothing in the log (a selection's result). */
  announce(text: string): void {
    if (!text) return;
    this.#spoken.set(text === this.#spoken.value ? `${text} ` : text);
  }

  /**
   * Shows a message (it fades after its time, `messageMs` or its own `ms`, unless an error), says it, and writes it into the log. `scope`: what it
   * is about (status §1: the line of that scope shows it; the app maps scopes to its parts, a pane each). `actions`:
   * what it offers (status §1: a failed command's Retry, Undo), each press dismissing it unless its run posts again
   * (one that names a command: the line dismisses it).
   */
  post(text: string, kind: StatusKind = 'info', options: StatusPostOptions = {}): StatusMessage {
    const entry = (
      options.log === false
        ? {
            id: --this.#unlogged,
            kind,
            text,
            time: this.log.now(),
            ...(options.detail ? { detail: options.detail } : {}),
          }
        : this.log.write({ text, kind, detail: options.detail })
    ) as StatusMessage;
    const actions = options.actions?.length
      ? options.actions.map(
          (a): Action =>
            a.command !== undefined
              ? a
              : {
                  ...a,
                  run: (at) => {
                    a.run?.(at);
                    // Only this message: a run that posted again (a Retry failing anew) keeps its new one.
                    this.dismiss(entry.id);
                  },
                },
        )
      : undefined;
    const ms =
      kind === 'error' ? undefined : (ownMs(this.#fadeMs, options.ms) ?? messageMs(this.#fadeMs, text, options.costly));
    const message: StatusMessage = {
      ...entry,
      ...(options.scope === undefined ? {} : { scope: options.scope }),
      ...(actions ? { actions } : {}),
      ...(ms === undefined ? {} : { ms }),
    };
    batch(() => {
      this.#current.set(message);
      if (options.spoken !== false) this.announce(text);
    });
    this.#timers.clearTimeout(this.#fade);
    this.#fade = undefined;
    this.#held = false;
    if (ms !== undefined) this.#startFade(message.id, ms);
    return message;
  }

  /** Hides the message on show (only that one, if `id` is given). */
  dismiss(id?: number): void {
    if (id !== undefined && this.#current.value?.id !== id) return;
    this.#timers.clearTimeout(this.#fade);
    this.#fade = undefined;
    this.#current.set(undefined);
  }

  /** Adds or replaces a task by id (it shows past its wait); it stays until `removeTask`, whatever `setTasks` sets. */
  putTask(task: StatusTask): void {
    this.#put.add(task.id);
    const tasks = this.#given;
    const i = tasks.findIndex((t) => t.id === task.id);
    this.#give(i < 0 ? [...tasks, task] : tasks.map((t, j) => (j === i ? task : t)));
  }

  /**
   * Asks the list of what runs (`TaskList`) to bring a task's row into view and give it the focus: a pill's press,
   * with `back` to give the focus back there (false: what had it is gone). Forgotten once a list did, or as the task ends.
   */
  showTask(id: string, back?: () => boolean): void {
    this.#asked.set({ id, back });
  }

  /** The task asked for that no list has shown yet. */
  get asked(): ReadonlyState<{ readonly id: string; readonly back?: () => boolean } | undefined> {
    return this.#asked.asReadonly;
  }

  /** A list gave the task asked for the focus: no other does. */
  tookTask(): void {
    this.#asked.set(undefined);
  }

  removeTask(id: string): void {
    this.#put.delete(id);
    if (this.#given.some((t) => t.id === id)) this.#give(this.#given.filter((t) => t.id !== id));
  }

  /** Sets the tasks one source mirrors: every task but those put one by one, which stay until removed. */
  setTasks(tasks: readonly StatusTask[]): void {
    if (!this.#put.size) {
      this.#give(tasks);
      return;
    }
    const given = new Set<string>();
    for (const t of tasks) given.add(t.id);
    const put = this.#given.filter((t) => this.#put.has(t.id) && !given.has(t.id));
    this.#give(put.length ? [...tasks, ...put] : tasks);
  }

  /** Takes every task there is now, and shows those past their wait (status §1, A task's wait). */
  #give(tasks: readonly StatusTask[]): void {
    this.#given = tasks;
    if (this.#taskWaitMs <= 0) return this.#setTasks(tasks);
    const ids = new Set<string>();
    for (const t of tasks) ids.add(t.id);
    for (const [id, wait] of this.#waits) {
      if (ids.has(id)) continue;
      this.#waits.delete(id);
      wait.ids.delete(id);
      if (!wait.ids.size) this.#timers.clearTimeout(wait.timer);
    }
    for (const id of this.#past) if (!ids.has(id)) this.#past.delete(id);
    for (const id of this.#shown) if (!ids.has(id)) this.#shown.delete(id);
    const fresh = new Set<string>();
    for (const id of ids) if (!this.#waits.has(id) && !this.#past.has(id)) fresh.add(id);
    if (fresh.size) {
      const wait: TaskWait = { ids: fresh, timer: undefined };
      for (const id of fresh) this.#waits.set(id, wait);
      wait.timer = this.#timers.setTimeout(() => {
        for (const id of wait.ids) {
          this.#waits.delete(id);
          this.#past.add(id);
        }
        this.#showDue();
      }, this.#taskWaitMs);
    }
    this.#showDue();
  }

  /**
   * Shows the tasks whose root, or a part of it, waited its time (a part on show stays so under a root that came later);
   * a root that comes on show is said, once.
   */
  #showDue(): void {
    // all still wait, none shows: nothing to write (their progress wakes nobody)
    if (!this.#past.size && !this.#tasks.value.length) return;
    const byId = new Map<string, StatusTask>();
    for (const t of this.#given) if (!byId.has(t.id)) byId.set(t.id, t);
    const roots = new Map<string, string>();
    const due = new Set<string>();
    for (const t of byId.values()) {
      let root = t;
      const seen = new Set([t.id]);
      for (let up = byId.get(t.parent ?? ''); up && !seen.has(up.id); up = byId.get(up.parent ?? '')) {
        seen.add(up.id);
        root = up;
      }
      roots.set(t.id, root.id);
      if (this.#past.has(t.id)) due.add(root.id);
    }
    batch(() => {
      this.#setTasks(this.#given.filter((t) => due.has(roots.get(t.id)!)));
      const come = this.#taskIds.value.filter((id) => !this.#shown.has(id));
      for (const t of this.#tasks.value) this.#shown.add(t.id);
      if (come.length) this.announce(come.map((id) => byId.get(id)!.label).join(', '));
    });
  }

  /**
   * The tasks, the line's by id, its roots (a task whose parent is not listed is one), the parts of each and the tree:
   * the records first, so a pill made for a new id reads its task.
   */
  #setTasks(tasks: readonly StatusTask[]): void {
    const byId = new Map<string, StatusTask>();
    for (const t of tasks) if (!t.overlay && !byId.has(t.id)) byId.set(t.id, t);
    const ids: string[] = [];
    // the tree's parts (the list's) and the pill's (those not `listOnly`)
    const all = new Map<string, string[]>();
    const parts = new Map<string, string[]>();
    for (const t of byId.values()) {
      const parent = t.parent !== undefined && t.parent !== t.id && byId.has(t.parent) ? t.parent : undefined;
      if (parent === undefined) ids.push(t.id);
      else {
        const list = all.get(parent);
        if (list) list.push(t.id);
        else all.set(parent, [t.id]);
        if (!t.listOnly) {
          const pill = parts.get(parent);
          if (pill) pill.push(t.id);
          else parts.set(parent, [t.id]);
        }
      }
    }
    const tree: StatusTaskRow[] = [];
    const seen = new Set<string>();
    const walk = (id: string, level: number) => {
      if (seen.has(id)) return;
      seen.add(id);
      tree.push({ id, level });
      for (const p of all.get(id) ?? []) walk(p, level + 1);
    };
    for (const id of ids) walk(id, 0);
    batch(() => {
      if (this.#asked.value && !byId.has(this.#asked.value.id)) this.#asked.set(undefined);
      this.#lineTasks.replace(byId);
      const keep = new Map<string, readonly string[]>();
      for (const [id, list] of parts) {
        const was = this.#parts.get(id);
        keep.set(id, was && sameIds(was, list) ? was : list);
      }
      this.#parts.replace(keep);
      this.#taskIds.set(ids);
      this.#tree.set(tree);
      this.#tasks.set(tasks);
    });
  }

  protected override onRetire(): void {
    this.#timers.clearTimeout(this.#fade);
    this.#fade = undefined;
    for (const wait of this.#waits.values()) this.#timers.clearTimeout(wait.timer);
    this.#waits.clear();
    if (this.#ownsLog) this.log.dispose();
  }
}

/** A row of the tasks' tree (`taskTree`): a task's id and its depth (0: a root). */
export interface StatusTaskRow {
  readonly id: string;
  readonly level: number;
}

function sameTree(a: readonly StatusTaskRow[], b: readonly StatusTaskRow[]): boolean {
  if (a.length !== b.length) return false;
  for (let i = 0; i < a.length; i++) if (a[i].id !== b[i].id || a[i].level !== b[i].level) return false;
  return true;
}

function sameIds(a: readonly string[], b: readonly string[]): boolean {
  if (a.length !== b.length) return false;
  for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) return false;
  return true;
}
