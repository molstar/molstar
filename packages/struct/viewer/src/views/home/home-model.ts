/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Home's state, with no DOM (viewer › Home): the session line (the plugin's summary), the wells (one per load action of the composition),
// each well's form, wait and field check, and what a load from Home does next (Scene opens). The view only draws it.

import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import { formParams } from '@molstar/ui/forms/form-params';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { LoadAction, SessionSummary, StructPlugin, StructResult } from '@molstar/struct-plugin';
import { BuiltInWells, type FieldCheck, formatSummary, type WellSpec } from './home-forms.js';

/** The session line (F-HOME-1): the plugin's session summary (plugin › Session, Summary), read as it is. */
export type HomeSession = SessionSummary;

/** One load action as a well (F-LOAD-9). */
export interface HomeWell {
  readonly id: string;
  readonly action: LoadAction;
  /** The footer's action ("Download", "Load"); none for Open files (choosing or dropping files opens them). */
  readonly label: string | undefined;
  /** The form of its params; none when the action has none. */
  readonly form: ParamsFormModel | undefined;
  /** Open files: the picker and the drop target. */
  readonly files: boolean;
  /** Open now: the first well until the person folds or opens one, then as they left it (kept across a rebuild). */
  readonly open: boolean;
  setOpen(open: boolean): void;
  /** A load of this well is in flight. */
  readonly busy: ReadonlyState<boolean>;
  /** Runs the action; a check on what is typed that fails stays at the field and nothing runs; a failed load is said there. */
  run(): Promise<StructResult | undefined>;
}

export interface HomeHost {
  readonly plugin: StructPlugin;
  /** Whether Home is the view the person is looking at (F-HOME-3). */
  shows(): boolean;
  /** Brings the Scene view up. */
  openScene(): void;
}

interface UntypedRun {
  run(id: string, args: object, options: { origin: 'person' }): Promise<StructResult>;
}

const person = { origin: 'person' } as const;

/** A well's extension action: the command's own params, none a form can draw, no check. */
function actionSpec(plugin: StructPlugin, action: LoadAction): WellSpec {
  return {
    label: 'Load',
    params: (p) => {
      const def = p.commands.get(action.command);
      return formParams(def?.params?.(p.commands.context.value, {}) ?? {});
    },
    args: (values) => values,
  };
}

/** Reads a dropped or picked file as the dispatcher takes it: its name and bytes (the engine reads no DOM `File`). */
export async function readFiles(files: readonly File[]): Promise<{ name: string; bytes: Uint8Array }[]> {
  return Promise.all(files.map(async (f) => ({ name: f.name, bytes: new Uint8Array(await f.arrayBuffer()) })));
}

export class HomeModel {
  readonly #host: HomeHost;
  readonly #wells = new State<readonly HomeWell[]>([]);
  readonly #inflight = new State(0);
  /** Open files' wait: its well is made with the model's, drops on it and its picker share it. */
  readonly #filesBusy = new State(false);
  readonly #made = new Map<string, { well: HomeWell; signature: string }>();
  /** What the person opened or folded, by well key (a well made again keeps it). */
  readonly #opened = new Map<string, boolean>();
  /** Takes a well's failed load off its field, by well key: at its next run, or a person's load that made something. */
  readonly #failed = new Map<string, () => void>();
  #stops: (() => void)[] = [];

  /**
   * The session line, absent while nothing is loaded (the wells are the empty state): `models.session.summary`, none
   * in a composition without the session feature.
   */
  readonly session: ReadonlyState<HomeSession | undefined>;
  /** Every load action of the composition, in the registry's order, then the formats' changes folded in. */
  readonly wells: ReadonlyState<readonly HomeWell[]> = this.#wells.asReadonly;
  /** A load from Home is in flight. */
  readonly busy: ReadonlyState<boolean> = derive(this.#inflight, (n) => n > 0);

  constructor(host: HomeHost) {
    this.#host = host;
    const { plugin } = host;
    this.session = 'session' in plugin.models ? plugin.models.session.summary : new State(undefined).asReadonly;
    // Home reads the line while it lives: the summary follows the scene (and counts the facts) while read
    this.#stops.push(listen(this.session, () => {}));
    const refresh = () => this.#refreshWells();
    this.#stops.push(listen(plugin.models.loadActions, refresh), listen(plugin.models.formats, refresh));
    // A load a person made while Home is shown brings Scene up (F-HOME-3): not a no-op, not another origin.
    const loaded = plugin.events.loaded.subscribe((e) => {
      if (e.origin !== 'person' || !e.made.length) return;
      // the status line's Retry worked: the field's failure is over too
      for (const clear of [...this.#failed.values()]) clear();
      if (host.shows()) host.openScene();
    });
    this.#stops.push(() => loaded.unsubscribe());
    refresh();
  }

  #refreshWells(): void {
    const { plugin } = this.#host;
    const wells: HomeWell[] = [];
    const live = new Set<string>();
    const seen = new Map<string, number>();
    for (const action of plugin.models.loadActions.value) {
      // unique by construction: a repeated command and title gets its occurrence
      const base = `${action.command}|${action.title}`;
      const n = seen.get(base) ?? 0;
      seen.set(base, n + 1);
      const key = n ? `${base}#${n}` : base;
      live.add(key);
      const spec = BuiltInWells[action.command] ?? actionSpec(plugin, action);
      const signature = spec.signature?.(plugin) ?? '';
      let kept = this.#made.get(key);
      // a well is made again only when what its form lists changed (a format registered), keeping what was typed
      if (!kept || kept.signature !== signature) {
        kept = {
          well: this.#makeWell(action, spec, key, signature, wells.length === 0, kept?.well.form?.values.value),
          signature,
        };
        this.#made.set(key, kept);
      }
      wells.push(kept.well);
    }
    for (const key of this.#made.keys()) if (!live.has(key)) this.#made.delete(key);
    this.#wells.set(wells);
  }

  #makeWell(
    action: LoadAction,
    spec: WellSpec,
    key: string,
    signature: string,
    first: boolean,
    values?: Record<string, any>,
  ): HomeWell {
    const { plugin } = this.#host;
    const params = spec.params(plugin);
    const files = action.command === 'data.load-files';
    const opened = this.#opened;
    const busy = files ? this.#filesBusy : new State(false);
    let form: ParamsFormModel | undefined;
    const well: HomeWell = {
      // the id includes what the form lists: a well made again is a new row of the view, with its new form
      id: `${key}@${signature}`,
      action,
      label: files ? undefined : spec.label,
      get form() {
        return form;
      },
      files,
      get open() {
        return opened.get(key) ?? first;
      },
      setOpen: (o) => void opened.set(key, o),
      busy: busy.asReadonly,
      run: async () => {
        if (busy.value || !form) return;
        const v = form.values.value as Record<string, any>;
        const bad: FieldCheck | undefined = spec.check?.(v);
        if (bad) {
          form.setError(bad.path, bad.message);
          return;
        }
        this.#failed.get(key)?.();
        const r = await this.#run(busy, action.command, { ...action.args, ...spec.args(v, plugin) });
        // a failure stays at the field that names what was asked for (the status line's goes), unless it was typed over
        const path = spec.source?.(v);
        if (path && r && !r.ok && (r.code === 'failed' || r.code === 'invalid') && form.values.value === v) {
          const { message } = r;
          const at = form;
          at.setError(path, message);
          this.#failed.set(key, () => {
            this.#failed.delete(key);
            if (at.errors.value[path] === message) at.setError(path, undefined);
          });
        }
        return r;
      },
    };
    if (Object.keys(params).length) {
      const made: ParamsFormModel = new ParamsFormModel(params, values as never, {
        // what is typed again leaves the check on the field behind
        onChange: (next, changed) => {
          for (const path of Object.keys(made.errors.value)) made.setError(path, undefined);
          // choosing or dropping files opens them at once (they are the action); the field is empty again
          if (files && changed === 'files' && (next as Record<string, any>).files?.length) void this.#openPicked(made);
        },
      });
      form = made;
    }
    return well;
  }

  async #openPicked(form: ParamsFormModel): Promise<void> {
    const v = form.values.value as Record<string, any>;
    const picked = (v.files as { file?: File }[]).flatMap((f) => (f.file ? [f.file] : []));
    form.setAt('files', null);
    await this.openFiles(picked, BuiltInWells['data.load-files'].args(v, this.#host.plugin));
  }

  async #run(busy: State<boolean>, command: string, args: object): Promise<StructResult | undefined> {
    busy.set(true);
    this.#inflight.set(this.#inflight.value + 1);
    try {
      return await (this.#host.plugin.commands as unknown as UntypedRun).run(command, args, person);
    } finally {
      busy.set(false);
      this.#inflight.set(this.#inflight.value - 1);
    }
  }

  /**
   * Files from the picker or a drop on a well: the one dispatcher, one step for the gesture (F-LOAD-4). The shell's
   * whole-area drop goes to the same command.
   */
  async openFiles(files: readonly File[], options: object = {}): Promise<StructResult | undefined> {
    if (!files.length) return undefined;
    const read = await readFiles(files);
    return this.#run(this.#filesBusy, 'data.load-files', { files: read, ...options });
  }

  /** Clear (F-HOME-1): no confirm, Undo brings it back (the status line's chip). */
  async clear(): Promise<StructResult> {
    return (this.#host.plugin.commands as unknown as UntypedRun).run('session.clear', { confirm: true }, person);
  }

  /** The readable formats, by category (the picker's help). */
  formats(): string {
    return formatSummary(this.#host.plugin);
  }

  dispose(): void {
    for (const stop of this.#stops) stop();
    this.#stops = [];
  }
}
