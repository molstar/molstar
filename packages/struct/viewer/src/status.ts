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
import type { Busy } from '@molstar/ui/components/busy/busy';
import { StatusModel, type StatusTask, type StatusTimers } from '@molstar/ui/status/status-model';
import type { StructPlugin } from '@molstar/struct-plugin';
import { gestureWords } from './gesture-words.js';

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

/** The steps costly to redo (a load, a removal): their messages stay longer (ui's status §1, `costly`). */
const Costly = /^data\.load|\.remove\b/;

type ListedTask = StructPlugin['models']['tasks']['list']['value'][number];

/** What a root task says of its work for its pill and the overlay: a share done and the words beside it. */
export interface TaskLead {
  /** 0..1; undefined: indeterminate. */
  readonly progress?: number;
  /** "1.2 of 3.4 MB" for bytes, the size alone ("1.20 MB") for an unsized download, a line of the work ("Waiting for server") else; none: the share says it. */
  readonly detail?: string;
}

const Mb = 1e6;
const size = (n: number, unit: number) => (n / unit).toFixed(unit === Mb ? 1 : 0);

/**
 * What a part's engine line says its numbers count. The one place that reads the data source's own words
 * (`@molstar/core` `util/data-source.ts`): `readResponseBody` reports bytes as "Downloading..." (unsized: "Downloading...
 * 1.20 MB"), `fetchDataMany` its files as "Downloading files...". An engine change of those words fails
 * `progress.test.ts`, which pins them.
 */
export function messageKind(message: string | undefined): 'bytes' | 'files' | undefined {
  if (!message) return undefined;
  if (message.startsWith('Downloading files')) return 'files';
  return message.startsWith('Downloading') ? 'bytes' : undefined;
}

/** Bytes in decimal units, as a browser's downloads say them. */
function bytesWords(current: number, max: number): string {
  return max >= Mb ? `${size(current, Mb)} of ${size(max, Mb)} MB` : `${size(current, 1e3)} of ${size(max, 1e3)} kB`;
}

/**
 * What a root task shows of its progress (viewer › Stage › Status): its own when it reports one, else a part's: the
 * latest-started download's bytes (so a parse part never takes the bar over, and a second download leads once it
 * starts), else the latest download of files ("3 of 12 files"), else the latest part with a total; an unsized
 * download says its size alone ("1.20 MB": a compressed body's length is unknown). `group` is the root and its
 * parts, in the order they started.
 */
export function taskLead(group: readonly ListedTask[]): TaskLead {
  const sized = (t: ListedTask) => {
    const p = t.progress;
    return p && p !== 'indeterminate' && p.max > 0 ? p : undefined;
  };
  const latest = (pick: (t: ListedTask) => boolean) => {
    for (let i = group.length - 1; i >= 1; i--) if (pick(group[i])) return group[i];
    return undefined;
  };
  const share = (t: ListedTask, detail?: string): TaskLead => {
    const p = sized(t)!;
    return { progress: p.current / p.max, ...(detail ? { detail } : {}) };
  };
  if (sized(group[0])) return share(group[0]);
  const bytes = latest((t) => messageKind(t.message) === 'bytes');
  if (bytes) {
    const p = sized(bytes);
    if (p) return share(bytes, bytesWords(p.current, p.max));
    // the label already says it downloads: the size alone ("25.89 MB"), nothing before one is known
    const size = lineOf(bytes.message!).replace(/^Downloading\s*/, '');
    return size ? { detail: size } : {};
  }
  const files = latest((t) => messageKind(t.message) === 'files' && !!sized(t));
  if (files) {
    const p = sized(files)!;
    return share(files, `${p.current} of ${p.max} files`);
  }
  const part = latest((t) => !!sized(t));
  if (part) return share(part);
  // the latest part with a line of its own (a read's "Waiting for server...")
  for (let i = group.length - 1; i >= 0; i--) {
    const m = group[i].message;
    if (m) return { detail: lineOf(m) };
  }
  return {};
}

/**
 * A person's words for a part: the engine's own task names ("Update Tree") are internal and never shown. A part says
 * what it does by its line: a download "Downloading" (files: "Downloading files"), another its line ("Parsing");
 * one with no line is nothing a person asked for, so it is not listed. Host tasks, runs and an engine task that is a
 * root (no run) keep their labels.
 */
export function partLabel(t: ListedTask, isPart: boolean): string | undefined {
  if (!isPart || !t.id.startsWith('engine:')) return t.label;
  const kind = messageKind(t.message);
  if (kind === 'bytes') return 'Downloading';
  if (kind === 'files') return 'Downloading files';
  return t.message ? lineOf(t.message) || undefined : undefined;
}

const lineOf = (m: string) => m.replace(/\.{3}/g, '').replace(/\s+/g, ' ').trim();

/** A load's result that left something out because it is loaded already (`skipped`, EC-50). */
function loadedAlready(value: unknown): string[] {
  const skipped = (value as { skipped?: readonly { what: string; reason?: string }[] } | undefined)?.skipped;
  return (skipped ?? []).filter((s) => s.reason === 'loaded already').map((s) => s.what);
}

/** `x` is `rootId`'s task or a part of it, at any depth (the list is in start order: the root first). */
function within(list: readonly ListedTask[], x: ListedTask, rootId: string): boolean {
  for (let up: ListedTask | undefined = x; up; up = list.find((t) => t.id === up!.parent))
    if (up.id === rootId) return true;
  return false;
}

/** How long a message stays, in seconds (Settings › Appearance; styles §8.5): its least, most and default. */
export const MessageSeconds = { min: 2, max: 15, default: 3 } as const;

/** A message's seconds from the `layout` settings: the kept value in range, else the default. */
export function messageSeconds(layout: Record<string, unknown>): number {
  const v = layout.messageSeconds;
  return typeof v === 'number' && Number.isFinite(v)
    ? Math.min(MessageSeconds.max, Math.max(MessageSeconds.min, v))
    : MessageSeconds.default;
}

/** A message's time from the `layout` settings, followed (Settings › Appearance › Messages); returns the unsubscribe. */
export function followMessageSeconds(plugin: StructPlugin, status: StatusModel): () => void {
  const layout = plugin.models.settings.group('layout');
  const apply = () => status.setFadeMs(messageSeconds(layout.value) * 1000);
  apply();
  const sub = layout.subscribe(apply);
  return () => sub.unsubscribe();
}

/** The status model over the plugin; `dispose` stops listening. */
export function statusBridge(
  plugin: StructPlugin,
  options: StatusBridgeOptions = {},
): { status: StatusModel; busy: ReadonlyState<Busy | undefined>; dispose(): void } {
  const timers = options.timers ?? {
    setTimeout: (fn: () => void, ms: number) => setTimeout(fn, ms),
    clearTimeout: (id: unknown) => clearTimeout(id as ReturnType<typeof setTimeout>),
  };
  // its messages go into the plugin's one log (reporting: one log), as Messages (no source); a run's failure is the
  // runner's entry already (plugin › Reporting › Log), and a cancel logs nothing
  const status = new StatusModel({ timers, log: plugin.models.log });
  const run = (id: string, args: object = {}) =>
    void (plugin.commands as unknown as UntypedRun).run(id, args, { origin: 'person' });

  // a gesture's runs (a drag's sends) say one line, the last value's, once their step is made; one put back (a cancel)
  // says nothing
  let open: { readonly gesture: string; say(): void } | undefined;
  // a gesture whose runs are steps of their own: the same words again are not posted again
  let said: { gesture: string; text: string } | undefined;
  // the last gesture's run that failed
  let broke: { gesture: string; id: string; code: string } | undefined;
  const ended = plugin.events.history.subscribe((e) => {
    if (e.kind !== 'committed' || !open || e.gesture !== open.gesture) return;
    const { say } = open;
    open = undefined;
    say();
  });
  // a gesture with words of its own where a run failed: its later successes say nothing (the failure stays the line)
  const failed = new Set<string>();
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
        status.post(r.message ?? 'Undone', 'info', {
          actions: [{ label: 'Redo', icon: 'redo-2', run: () => run('history.redo') }],
        });
      } else if (e.id === 'history.redo') {
        status.post(r.message ?? 'Redone', 'info', {
          actions: [{ label: 'Undo', icon: 'undo-2', run: () => run('history.undo') }],
        });
      } else if (r.message && Recorded.has(effect)) {
        // a gesture that names what the person pressed (a parent's eye) says that, not each run's own words
        const words = e.gesture !== undefined ? gestureWords(plugin, e.gesture) : undefined;
        if (e.gesture !== undefined && words !== undefined && failed.has(e.gesture)) return;
        const text = words ?? r.message;
        if (e.gesture !== undefined && !e.gestureOpen) {
          if (said?.gesture === e.gesture && said.text === text) return;
        }
        said = e.gesture !== undefined ? { gesture: e.gesture, text } : undefined;
        const undo = effect === 'commit' && r.result.changed !== false;
        // (it is there already: what the gesture did is said, and nothing when it did nothing)
        if (e.gestureOpen && !undo) return;
        // a load that skipped what is loaded already offers a copy of those (EC-50), beside Undo when others committed
        const skipped = loadedAlready(r.value);
        const actions = [
          ...(undo ? [{ label: 'Undo', icon: 'undo-2' as const, run: () => run('history.undo') }] : []),
          ...(skipped.length
            ? [
                {
                  label: 'Load a copy',
                  icon: 'copy' as const,
                  // by ids, only the skipped ones; a url load has no ids
                  run: () =>
                    run(e.id, { ...e.args, copy: true, ...('ids' in (e.args as object) ? { ids: skipped } : {}) }),
                },
              ]
            : []),
        ];
        // a load or a removal is costly to redo: its message stays longer (ui's status §1)
        const say = () =>
          status.post(text, undo ? 'success' : skipped.length ? 'info' : 'success', {
            actions,
            ...(Costly.test(e.id) ? { costly: true } : {}),
          });
        if (e.gestureOpen) open = { gesture: e.gesture!, say };
        else say();
      }
      return;
    }
    if (e.gesture !== undefined && open?.gesture === e.gesture) open = undefined;
    // a drag that fails says so at once, not again at each frame
    if (e.gesture !== undefined) {
      if (broke?.gesture === e.gesture && broke.id === e.id && broke.code === r.code) return;
      broke = { gesture: e.gesture, id: e.id, code: r.code };
    }
    if (e.gesture !== undefined && gestureWords(plugin, e.gesture) !== undefined) failed.add(e.gesture);
    if (r.code === 'aborted') {
      // said, not logged: nothing happened
      status.post(`Cancelled ${title.toLowerCase()} · nothing changed`, 'info', { log: false });
      return;
    }
    const actions = [
      ...(r.code === 'failed' ? [{ label: 'Retry', icon: 'refresh-cw' as const, run: () => run(e.id, e.args) }] : []),
      ...(options.showLog ? [{ label: 'Show', icon: 'scroll-text' as const, run: () => options.showLog?.() }] : []),
    ];
    status.post(r.message, r.code === 'blocked' ? 'warning' : 'error', {
      ...(r.hint ? { detail: r.hint } : {}),
      actions,
      // a run that threw is logged by the runner with its code and source; a refusal before it ran is not
      ...(r.code === 'failed' ? { log: false } : {}),
    });
  });

  // a person's run refused before it started (it cannot run now, its values do not fit) is no run of the runner's: told
  // by the manager (ui's commands §4.10), said here unless where it was asked says it; not the Log's: nothing ran
  const refusals = plugin.commands.outcomes.subscribe((o) => {
    if (o.kind === 'blocked' && !o.open) status.post(o.message, 'warning', { log: false });
    else if (o.kind === 'failed' && o.code && !o.open) status.post(o.message, 'error', { log: false });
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
    // each root with its parts, in the order they started: what a root's pill shows of its work (`taskLead`)
    const groups = new Map<string, ListedTask[]>();
    for (const t of list) {
      const r = rootOf(t).id;
      const g = groups.get(r);
      if (g) g.push(t);
      else groups.set(r, [t]);
    }
    for (const t of list) {
      // a root and its parts show once the root has run past the wait
      if (!seen.has(rootOf(t).id)) {
        waiting = true;
        continue;
      }
      const label = partLabel(t, t.parent !== undefined && byId.has(t.parent));
      if (label === undefined) continue;
      const p = t.progress;
      // a root takes the lead part's share and words, so a download's bytes are on its pill and not only on its part
      const lead = rootOf(t) === t ? taskLead(groups.get(t.id)!) : undefined;
      shown.push({
        id: t.id,
        label,
        // an engine step is the list's, never a part in the pill: the root's words say it
        ...(t.id.startsWith('engine:') && t.parent !== undefined && byId.has(t.parent) ? { listOnly: true } : {}),
        ...(t.parent !== undefined && byId.has(t.parent) ? { parent: t.parent } : {}),
        ...(lead
          ? lead.progress !== undefined
            ? { progress: lead.progress }
            : {}
          : p && p !== 'indeterminate' && p.max > 0
            ? { progress: p.current / p.max }
            : {}),
        ...(lead?.detail ? { detail: lead.detail } : {}),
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
  const busy = derive([tasks.list, held], (list, id): Busy | undefined => {
    if (id === undefined) return undefined;
    // a holding task that ended while another runs: the overlay follows the one running now
    const t = list.find((x) => x.id === id) ?? list.find((x) => x.holds && !x.parent);
    if (!t) return undefined;
    const p = t.progress;
    // the same lead as its pill: the largest part's share, its words after the label
    const lead = taskLead(list.filter((x) => within(list, x, t.id)));
    const label = p && p !== 'indeterminate' && p.label ? p.label : t.label;
    return {
      label: lead.detail ? `${label} · ${lead.detail}` : label,
      ...(lead.progress !== undefined ? { progress: lead.progress } : {}),
      ...(t.cancellable ? { cancel: () => void tasks.cancel(t.id) } : {}),
    };
  });

  return {
    status,
    busy,
    dispose() {
      ended.unsubscribe();
      heard.unsubscribe();
      refusals.unsubscribe();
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
