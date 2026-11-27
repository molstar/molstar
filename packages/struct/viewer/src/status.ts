/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The plugin's results and tasks on the stage's status column (F-SHELL-11; viewer › Stage › Status): `@molstar/ui`'s
// `StatusModel` fed from `plugin.events.command` and `plugin.models.tasks`. Every finished action a person or a host
// asked for and every failure lands there, never inline: a commit with Undo, an undo with Redo, a failure with Retry
// and Show (the Log), a cancelled run as "Cancelled …, nothing changed" (not logged). A running task past
// `config.reporting.tasks.showAfterMs` shows with its progress and Cancel (the run's signal, no `*.cancel` command).
// What holds the app (a task that holds it: an export, an alignment) is the busy overlay's (F-SHELL-12).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ShellBusy } from '@molstar/ui/shell/shell-view';
import { StatusModel, type StatusTask, type StatusTimers } from '@molstar/ui/status/status-model';
import type { StructPlugin } from '@molstar/struct-plugin';

export interface StatusBridgeOptions {
  /** Opens the Log at its problems (a failure's Show). */
  showLog?(): void;
  readonly timers?: StatusTimers;
  /** The busy overlay shows once a task that holds the app has run this long (`viewerSpec.busy.showAfterMs`, 1,000 ms). */
  readonly busyAfterMs?: number;
}

/** `StatusBridgeOptions.busyAfterMs`'s default: past the status line's wait (500), short enough to say why it waits. */
export const BusyAfterMs = 1000;

const Recorded = new Set(['commit', 'output']);

/** A load's result that left something out because it is loaded already (`skipped`, EC-50). */
function loadedAlready(value: unknown): string[] {
  const skipped = (value as { skipped?: readonly { what: string; reason?: string }[] } | undefined)?.skipped;
  return (skipped ?? []).filter((s) => s.reason === 'loaded already').map((s) => s.what);
}

/** The status model over the plugin; `dispose` stops listening. */
export function statusBridge(
  plugin: StructPlugin,
  options: StatusBridgeOptions = {},
): { status: StatusModel; busy: ReadonlyState<ShellBusy | undefined>; dispose(): void } {
  const timers = options.timers ?? {
    setTimeout: (fn: () => void, ms: number) => setTimeout(fn, ms),
    clearTimeout: (id: unknown) => clearTimeout(id as ReturnType<typeof setTimeout>),
  };
  // its messages go into the plugin's one log (reporting: one log), as Messages (no source); a run's failure is the
  // runner's entry already (plugin › Reporting › Log), and a cancel logs nothing
  const status = new StatusModel({ timers, log: plugin.models.log });
  const run = (id: string, args: object = {}) =>
    void (plugin.commands as unknown as UntypedRun).run(id, args, { origin: 'person' });

  const heard = plugin.events.command.subscribe((e) => {
    // a quiet run (a view's preview) is nobody's task: nothing said, success or not (its failure is in the Log)
    if (e.quiet) return;
    // the viewer's own navigation succeeds silently (the view it opens says it); its failures show, as every one does
    if (e.id.startsWith('view.') && e.result.ok) return;
    const def = plugin.commands.get(e.id);
    const title = def?.title ?? e.id;
    const r = e.result;
    if (r.ok) {
      const effect = def?.effect ?? 'commit';
      if (e.id === 'history.undo') {
        status.post(r.message ?? 'Undone', 'info', { actions: [{ label: 'Redo', run: () => run('history.redo') }] });
      } else if (e.id === 'history.redo') {
        status.post(r.message ?? 'Redone', 'info', { actions: [{ label: 'Undo', run: () => run('history.undo') }] });
      } else if (r.message && Recorded.has(effect)) {
        const undo = effect === 'commit' && r.result.changed !== false;
        // a load that skipped what is loaded already offers a copy of those (EC-50), beside Undo when others committed
        const skipped = loadedAlready(r.value);
        const actions = [
          ...(undo ? [{ label: 'Undo', run: () => run('history.undo') }] : []),
          ...(skipped.length
            ? [
                {
                  label: 'Load a copy',
                  // by ids, only the skipped ones; a url load has no ids
                  run: () =>
                    run(e.id, { ...e.args, copy: true, ...('ids' in (e.args as object) ? { ids: skipped } : {}) }),
                },
              ]
            : []),
        ];
        status.post(r.message, undo ? 'success' : skipped.length ? 'info' : 'success', { actions });
      }
      return;
    }
    if (r.code === 'aborted') {
      // said, not logged: nothing happened
      status.post(`Cancelled ${title.toLowerCase()} · nothing changed`, 'info', { log: false });
      return;
    }
    const actions = [
      ...(r.code === 'failed' ? [{ label: 'Retry', run: () => run(e.id, e.args) }] : []),
      ...(options.showLog ? [{ label: 'Show', run: () => options.showLog?.() }] : []),
    ];
    status.post(r.message, r.code === 'blocked' ? 'warning' : 'error', {
      ...(r.hint ? { detail: r.hint } : {}),
      actions,
      // a run that threw is logged by the runner with its code and source; a refusal before it ran is not
      ...(r.code === 'failed' ? { log: false } : {}),
    });
  });

  // Tasks: the roots running past the wait and their parts (a run's engine work, a host task's own), each with its
  // progress and Cancel (the root's signal: plugin › Reporting › Tasks).
  const tasks = plugin.models.tasks;
  const showAfter = plugin.config.reporting.tasks.showAfterMs;
  const seen = new Set<string>();
  let timer: unknown;
  // the task on the busy overlay now (Busy, below): the overlay's, no longer the pill's
  const held = new State<string | undefined>(undefined);
  const mirror = () => {
    const list = tasks.list.value;
    const live = new Set(list.map((t) => t.id));
    for (const id of seen) if (!live.has(id)) seen.delete(id);
    const shown: StatusTask[] = [];
    let waiting = false;
    const byId = new Map(list.map((t) => [t.id, t]));
    const rootOf = (t: (typeof list)[number]) => {
      let r = t;
      for (let up = byId.get(r.parent ?? ''); up && up !== t; up = byId.get(up.parent ?? '')) r = up;
      return r;
    };
    for (const t of list) {
      // a root and its parts show once the root has run past the wait
      if (!seen.has(rootOf(t).id)) {
        waiting = true;
        continue;
      }
      const p = t.progress;
      shown.push({
        id: t.id,
        label: t.label,
        ...(t.parent !== undefined && byId.has(t.parent) ? { parent: t.parent } : {}),
        ...(p && p !== 'indeterminate' && p.max > 0 ? { progress: p.current / p.max } : {}),
        ...(t.cancellable ? { abort: () => void tasks.cancel(t.id) } : {}),
        // one that holds the app is the pill's until the overlay takes it (Busy, below)
        ...(held.value !== undefined && rootOf(t).id === held.value ? { overlay: true } : {}),
      });
    }
    status.setTasks(shown);
    if (waiting && timer === undefined) {
      timer = timers.setTimeout(() => {
        timer = undefined;
        for (const t of tasks.list.value) seen.add(t.id);
        mirror();
      }, showAfter);
    }
  };
  const watched = tasks.list.subscribe(() => {
    if (showAfter <= 0) for (const t of tasks.list.value) seen.add(t.id);
    mirror();
  });

  // What holds the app (F-SHELL-12; viewer › Stage › Busy): a running root task that says so (`StructTask.holds`: its
  // command's or its run's choice, plugin › Reporting › Tasks), once it has run `busyAfterMs`: a short one never flashes
  // the overlay (the pill has it until then, past the line's shorter wait). Every other task is the pill's only. Its label
  // the task's progress line, else its own; its Cancel the task's.
  const busyAfter = options.busyAfterMs ?? BusyAfterMs;
  const holdingNow = () => tasks.list.value.find((t) => t.holds && !t.parent);
  let holdTimer: unknown;
  const holding = tasks.list.subscribe(() => {
    const t = holdingNow();
    if (!t) {
      if (holdTimer !== undefined) timers.clearTimeout(holdTimer);
      holdTimer = undefined;
      held.set(undefined);
    } else if (held.value !== t.id && holdTimer === undefined) {
      if (busyAfter <= 0) held.set(t.id);
      else
        holdTimer = timers.setTimeout(() => {
          holdTimer = undefined;
          held.set(holdingNow()?.id);
        }, busyAfter);
    }
  });
  const heldShown = held.subscribe(() => mirror());
  const busy = derive([tasks.list, held], (list, id): ShellBusy | undefined => {
    if (id === undefined) return undefined;
    // a holding task that ended while another runs: the overlay follows the one running now
    const t = list.find((x) => x.id === id) ?? list.find((x) => x.holds && !x.parent);
    if (!t) return undefined;
    const p = t.progress;
    return {
      label: p && p !== 'indeterminate' && p.label ? p.label : t.label,
      ...(p && p !== 'indeterminate' && p.max > 0 ? { progress: p.current / p.max } : {}),
      ...(t.cancellable ? { cancel: () => void tasks.cancel(t.id) } : {}),
    };
  });

  return {
    status,
    busy,
    dispose() {
      heard.unsubscribe();
      watched.unsubscribe();
      holding.unsubscribe();
      heldShown.unsubscribe();
      if (timer !== undefined) timers.clearTimeout(timer);
      if (holdTimer !== undefined) timers.clearTimeout(holdTimer);
      status.retire();
    },
  };
}

/** `plugin.commands.run` by an id held as text. */
interface UntypedRun {
  run(id: string, args: object, options: { origin: 'person' }): Promise<unknown>;
}
