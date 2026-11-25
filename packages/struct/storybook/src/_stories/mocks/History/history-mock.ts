/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The History mock's stand-in plugin (reporting.md: tasks, one log, codes; plugin-context.md, Commands and undo): a
// fake document, `@molstar/ui`'s `HistoryModel`, `LogModel` and `StatusModel` over it, and the stand-in commands the
// drafts name (`history.undo`, `history.redo`, `data.load-entry`, `representation.set`, `canvas.set`, ...). Fake data,
// no engine; deleted with the mock.

import { State } from '@molstar/core/reactive';
import { HistoryModel, type HistoryOrigin } from '@molstar/ui/history/history-model';
import { LogModel } from '@molstar/ui/log/log-model';
import { StatusModel } from '@molstar/ui/status/status-model';
import { type CommandResult, FakeStructPlugin } from '../../support/fake-plugin.js';

/** What the fake document holds and the checkpoints restore (the scene and the look; never the camera, the selection). */
export interface Doc {
  structure: string | undefined;
  type: 'cartoon' | 'ball-and-stick' | 'spacefill';
  theme: 'chain-id' | 'element-symbol' | 'secondary-structure';
  water: boolean;
  ligand: 'ball-and-stick' | 'spacefill';
  background: 'white' | 'gray' | 'black';
}

export const typeWords: Record<Doc['type'], string> = {
  cartoon: 'cartoon',
  'ball-and-stick': 'ball & stick',
  spacefill: 'spacefill',
};
export const themeWords: Record<Doc['theme'], string> = {
  'chain-id': 'chain ID',
  'element-symbol': 'element',
  'secondary-structure': 'secondary structure',
};

export const person: HistoryOrigin = { kind: 'person' };
export const script: HistoryOrigin = { kind: 'script' };
export const link: HistoryOrigin = { kind: 'link' };

/** `config.reporting.tasks.showAfterMs`: a task is drawn only once it has run this long. */
export const ShowAfterMs = 500;

const ok = (changed = true): CommandResult => ({ ok: true, changed });
const sleep = (ms: number, signal: AbortSignal) =>
  new Promise<void>((resolve) => {
    const t = setTimeout(resolve, ms);
    signal.addEventListener(
      'abort',
      () => {
        clearTimeout(t);
        resolve();
      },
      { once: true },
    );
  });

export interface HistoryMockOptions {
  /** Which steps the session starts with: none (Empty), or the usual ones. */
  session?: 'empty' | 'steps';
  /** Steps undone after the session (the undone tail). */
  undo?: number;
  /** The view shown first. */
  view?: 'history' | 'log';
  /** A load started at once (a task running). */
  load?: { id: string; fail?: boolean; stepMs?: number };
  /** The log is written with an open's issues and a failure (the Problems story). */
  failure?: boolean;
}

export type Tab = 'history' | 'log';

export class HistoryMock {
  readonly doc = new State<Doc>({
    structure: undefined,
    type: 'cartoon',
    theme: 'chain-id',
    water: true,
    ligand: 'ball-and-stick',
    background: 'white',
  });
  readonly plugin = new FakeStructPlugin({ scene: [] });
  readonly log: LogModel;
  readonly status: StatusModel;
  readonly history: HistoryModel<Doc>;
  /** The view shown in the panel: History, or its Log. */
  readonly view: State<Tab>;
  /** The last snapshot removed from the list, until restored (the list keeps its own last removal). */
  readonly removed = new State<string | undefined>(undefined);
  /** A load in flight: what its Cancel aborts. */
  readonly loading = new State<string | undefined>(undefined);
  readonly ready: Promise<void>;
  #abort: AbortController | undefined;
  #clock: number;
  #logClock: number;
  #disposed = false;
  readonly #timers = new Set<ReturnType<typeof setTimeout>>();

  constructor(options: HistoryMockOptions = {}) {
    // A clock that moves 41 s a call: the steps' times read as a session.
    this.#clock = Date.UTC(2026, 10, 24, 9, 12, 0);
    this.#logClock = Date.UTC(2026, 10, 24, 9, 12, 0);
    this.log = new LogModel({ now: () => (this.#logClock += 1700) });
    this.status = new StatusModel({ log: this.log });
    this.history = new HistoryModel<Doc>(
      { checkpoint: () => this.doc.value, restore: async (c) => this.doc.set(c) },
      // Five checkpoints kept: the older steps are listed "Too old to undo" (EC-131).
      { now: () => (this.#clock += 41_000), checkpoints: 5 },
    );
    this.view = new State<Tab>(options.view ?? 'history');
    this.#register();
    this.ready = this.#start(options);
  }

  async #start(options: HistoryMockOptions) {
    if ((options.session ?? 'steps') === 'steps') await this.#session();
    this.#seedLog(options);
    // The log's clock follows the steps': both are fake.
    this.#logClock = this.#clock;
    for (let i = 0; i < (options.undo ?? 0); i++) await this.history.undo();
    if (options.failure) this.#failure('1XYZ');
    if (options.load && !this.#disposed) {
      this.plugin.commands.run('data.load-entry', options.load);
    }
  }

  /** The session the History story shows: steps of several origins, a group, and a change outside the commands. */
  async #session() {
    const h = this.history;
    const set = (patch: Partial<Doc>) => async () => void this.doc.set({ ...this.doc.value, ...patch });
    await h.run('Load 1CBS', person, set({ structure: '1CBS' }));
    await h.run('Show as ball & stick', person, set({ type: 'ball-and-stick' }));
    // Something changed the scene outside the commands: the steps before cannot be undone safely (F-HIST-5, EC-133).
    h.invalidate('The scene changed outside the commands (a script wrote to the engine directly)');
    await h.run('Color by element', person, set({ theme: 'element-symbol' }));
    await h.run('Change the background to gray', person, set({ background: 'gray' }));
    await h.run('Hide the water', person, set({ water: false }));
    await h.group('Apply the preset Ligand focus', person, async (ctx) => {
      await h.run('Polymer as cartoon', person, set({ type: 'cartoon', theme: 'chain-id' }), { within: ctx });
      await h.run('Ligand as spacefill', person, set({ ligand: 'spacefill' }), { within: ctx });
    });
    await h.run('Color by secondary structure', link, set({ theme: 'secondary-structure' }));
    await h.run('Show the ligand as ball & stick', script, set({ ligand: 'ball-and-stick' }));
  }

  /** The log of that session: messages, a load's lines by source, an open's issues (reporting.md, One log). */
  #seedLog(options: HistoryMockOptions) {
    const w = this.log.write.bind(this.log);
    w({ text: 'Loaded 1CBS from the PDB', kind: 'success', detail: '640 ms' });
    w({ text: 'Downloading 1CBS', source: 'data', detail: '84 kB' });
    w({ text: 'Parsed 3,624 atoms in 2 chains', source: 'data', detail: '41 ms' });
    w({
      text: 'Skipped 2 atoms: unknown element "X"',
      kind: 'warning',
      source: 'data',
      detail: 'struct.data.unknown-element',
    });
    w({ text: 'Built the model and the structure', source: 'engine', detail: '88 ms' });
    w({ text: 'Showed as ball & stick: 2 components', detail: '12 ms' });
    w({
      text: 'The scene changed outside the commands: earlier steps cannot be undone',
      kind: 'warning',
      source: 'engine',
      detail: 'struct.history.changed-outside',
    });
    w({ text: 'Colored by element: 2 components', detail: '9 ms' });
    w({ text: 'Lost the WebGL context; restoring it', kind: 'warning', source: 'engine' });
    w({ text: 'Restored the WebGL context', source: 'engine' });
    w({ text: 'Hid the water: 1 component', detail: '6 ms' });
    w({ text: 'Applied the preset Ligand focus: 2 components', detail: '23 ms' });
    w({
      text: 'Anvil: no membrane found for 1CBS',
      kind: 'warning',
      source: 'ext:anvil',
      detail: 'struct.ext.anvil.no-membrane',
    });
    w({ text: 'Frame 1 drawn in 18 ms', kind: 'debug', source: 'engine' });
    if (options.failure) {
      w({ text: 'Colored by secondary structure: 2 components', detail: '11 ms' });
    }
    this.log.flush();
  }

  #failure(id: string) {
    this.log.write({ text: `Downloading ${id}`, source: 'data' });
    this.log.write({
      text: `Skipped 3 residues of ${id}: no sequence`,
      kind: 'warning',
      source: 'data',
      detail: 'struct.data.missing-sequence',
    });
    this.log.flush();
    this.#failed(id, true, 250);
  }

  /**
   * A failed load (visual-language.md B9): an error in the status line, its hint as the muted detail and Retry (the
   * same load again), staying until dismissed; the Log keeps it.
   */
  #failed(id: string, fail: boolean, stepMs: number) {
    this.status.post(`Could not load ${id}: the PDB has no such entry.`, 'error', {
      detail: 'Check the id.',
      actions: [{ label: 'Retry', run: () => void this.plugin.commands.run('data.load-entry', { id, fail, stepMs }) }],
    });
  }

  /** A commit command: one engine transaction, one step; asking for what is already so makes no step (ux §4). */
  #commit(label: string, origin: HistoryOrigin, patch: Partial<Doc>, said: string): CommandResult {
    const now = this.doc.value;
    if ((Object.keys(patch) as (keyof Doc)[]).every((k) => now[k] === patch[k])) return ok(false);
    void this.history
      .run(label, origin, async () => void this.doc.set({ ...this.doc.value, ...patch }))
      .then((r) => {
        if (!this.#disposed && r.step) this.status.post(said);
      });
    return ok();
  }

  #register() {
    const p = this.plugin;
    p.register('representation.set', (a: { type: Doc['type'] }) =>
      this.#commit(
        `Show as ${typeWords[a.type]}`,
        person,
        { type: a.type },
        `Shown as ${typeWords[a.type]}: 2 components`,
      ),
    );
    p.register('representation.color-by', (a: { theme: Doc['theme'] }) =>
      this.#commit(
        `Color by ${themeWords[a.theme]}`,
        person,
        { theme: a.theme },
        `Colored by ${themeWords[a.theme]}: 2 components`,
      ),
    );
    p.register('scene.set-visibility', (a: { node: 'water'; visible: boolean }) =>
      this.#commit(
        a.visible ? 'Show the water' : 'Hide the water',
        person,
        { water: a.visible },
        a.visible ? 'Showed the water: 1 component' : 'Hid the water: 1 component',
      ),
    );
    p.register('canvas.set', (a: { background: Doc['background'] }) =>
      this.#commit(
        `Change the background to ${a.background}`,
        person,
        { background: a.background },
        `Background set to ${a.background}`,
      ),
    );
    p.register('history.undo', () => {
      const why = this.history.undoBlocked.value;
      if (why) return { ok: false, class: 'blocked', message: why.reason };
      void this.history.undo();
      return ok();
    });
    p.register('history.redo', () => {
      if (this.history.running.value) return { ok: false, class: 'blocked', message: this.history.labels.running };
      if (!this.history.canRedo.value)
        return { ok: false, class: 'unavailable', message: this.history.labels.nothingToRedo };
      void this.history.redo();
      return ok();
    });
    p.register('view.open', (a: { id: Tab }) => {
      this.view.set(a.id);
      return ok();
    });
    // The snapshot list's edits are not undone: the list keeps its own last removal (plugin-context.md's undo table).
    p.register('snapshot.remove', (a: { name: string }) => {
      this.removed.set(a.name);
      return ok();
    });
    p.register('snapshot.restore-removed', () => {
      const name = this.removed.value;
      if (!name) return { ok: false, class: 'unavailable', message: 'No snapshot was removed.' };
      this.removed.set(undefined);
      this.status.post(`Restored the snapshot ${name}`);
      return ok();
    });
    p.register('data.load-entry', (a: { id: string; fail?: boolean; stepMs?: number }) => {
      void this.#load(a.id, !!a.fail, a.stepMs ?? 250);
      return ok();
    });
  }

  /** A load: a task shown after `ShowAfterMs` with progress and Cancel, then a step; cancelled or failed, nothing changes. */
  async #load(id: string, fail: boolean, stepMs: number) {
    const ac = new AbortController();
    const taskId = `load-${id}`;
    const label = `Loading ${id}`;
    const steps = 24;
    this.loading.set(id);
    let shown = false;
    let progress = 0;
    const put = () => this.status.putTask({ id: taskId, label, progress, abort: () => ac.abort() });
    const reveal = setTimeout(() => {
      shown = true;
      put();
    }, ShowAfterMs);
    this.#timers.add(reveal);
    this.#abort = ac;
    try {
      await this.history.run(`Load ${id}`, person, async () => {
        for (let i = 1; i <= steps; i++) {
          await sleep(stepMs, ac.signal);
          if (ac.signal.aborted) throw new DOMException('aborted', 'AbortError');
          progress = i / steps;
          if (shown) put();
          if (fail && i === Math.round(steps * 0.7)) throw new Error('struct.data.not-found');
        }
        this.doc.set({ ...this.doc.value, structure: id });
      });
      if (!this.#disposed) this.status.post(`Loaded ${id} from the PDB`, 'success');
    } catch (e) {
      if (this.#disposed) return;
      if (ac.signal.aborted) {
        // The `aborted` class: nothing changed, nothing logged (reporting.md), only said.
        this.status.announce(`Cancelled loading ${id}. Nothing changed.`);
      } else {
        this.log.write({ text: `Downloading ${id}`, source: 'data' });
        this.log.flush();
        this.#failed(id, fail, stepMs);
      }
    } finally {
      clearTimeout(reveal);
      this.#timers.delete(reveal);
      this.status.removeTask(taskId);
      this.loading.set(undefined);
      if (this.#abort === ac) this.#abort = undefined;
    }
  }

  /** A change outside the commands (the engine written to directly): every earlier step becomes unsafe. */
  changeOutside() {
    this.doc.set({ ...this.doc.value, ligand: this.doc.value.ligand === 'spacefill' ? 'ball-and-stick' : 'spacefill' });
    this.history.invalidate('The scene changed outside the commands (a script wrote to the engine directly)');
    this.status.post('The scene changed outside the commands: earlier steps cannot be undone', 'warning', {
      detail: 'struct.history.changed-outside',
    });
  }

  dispose() {
    this.#disposed = true;
    this.#abort?.abort();
    for (const t of this.#timers) clearTimeout(t);
    this.status.retire();
    this.history.dispose();
  }
}
