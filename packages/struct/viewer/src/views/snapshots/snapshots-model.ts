/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Snapshots tab's model, with no DOM (viewer › Snapshots): the rows over `plugin.models.snapshots`, the list's view
// and what Add includes (both kept per viewer in the `layout` store, never in a session or a snapshot), the current
// step's editor (a key checked as it is typed, EC-181), the last removal's Restore for `viewerSpec.restoreMs`, the
// rows' menu, and the session's Save, Open and share link. Every action runs its command as the person's.

import { leadsTo } from '../leads.js';
import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { Transaction, TxSpec } from '@molstar/ui/commands/transactions';
import type { OwnAction } from '@molstar/ui/components/action/action';
import { Pending } from '@molstar/ui/components/button/pending';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { SessionLevel, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { SnapshotStep } from '@molstar/struct-plugin/default';
import { refToId } from '@molstar/struct-plugin/session/ref-id';
import { viewThumbnail } from '../export/thumbnail.js';
import type { EditRunOptions } from '../run-options.js';

/** Seconds as whole milliseconds. */
const ms = (seconds: number) => Math.round(seconds * 1000);

const sameJson = (a: unknown, b: unknown) => a === b || JSON.stringify(a) === JSON.stringify(b);

/** The list's two views (viewer › Snapshots): one line a snapshot, or the pictures. */
export type ListView = 'compact' | 'expanded';

/** What Add may include: the session's levels, in their order, with their names. */
export const IncludeLevels: readonly (readonly [SessionLevel, string])[] = [
  ['data', 'Data'],
  ['scene', 'Scene'],
  ['behaviors', 'Behaviors'],
  ['sequences', 'Sequences'],
  ['selections', 'Selections'],
  ['camera', 'Camera'],
];

/** A row of the list: a step with its number and the first line of its description. */
export interface SnapshotRow {
  readonly key: string;
  readonly number: number;
  readonly title: string;
  /** The first line of the description as text (marks and links read as their words). */
  readonly line: string;
  readonly image: boolean;
}

/** The step the editor shows, as its fields hold it. */
export interface EditorValues {
  readonly name: string;
  readonly key: string;
  readonly description: string;
  /** Seconds it shows while the story plays: its own, or the list's. */
  readonly showFor: number;
  /** Seconds the camera eases into it (v5's camera transition); none: the step keeps no camera. */
  readonly camera?: number;
  /** How the camera eases into it (v5's camera transition's easing), with `camera`. */
  readonly cameraEasing?: string;
}

/** The picked step's transition (v5's frames), as the editor shows it: each frame's length in seconds. */
export interface TransitionValues {
  readonly frames: readonly number[];
  readonly autoplay: boolean;
  readonly loop: boolean;
}

/** The last removal while it can be restored. */
export interface Removed {
  readonly key: string;
  readonly title: string;
}

/** What the page gives the model: its runs, its files, the timers. */
export interface SnapshotsHost {
  readonly plugin: StructPlugin;
  /** The view as a PNG data URL, for a step's picture (default the view through `export.image`; none without a view). */
  thumbnail?(): Promise<string | undefined>;
  run(id: string, args?: object, options?: EditRunOptions): Promise<StructResult>;
  /** How long Restore stays after a removal (ms; `viewerSpec.restoreMs`, 8,000). */
  readonly restoreMs?: number;
  /** A file the plugin made, to the person (the page's download). */
  save?(file: { readonly name: string; readonly bytes: Uint8Array }): void | Promise<void>;
  readonly timers?: { setTimeout(fn: () => void, ms: number): unknown; clearTimeout(id: unknown): void };
}

/** A description's first line as text: the first line that is not a heading, a table or a list; links as their words. */
export function firstLine(markdown: string): string {
  const line = markdown
    .split('\n')
    .map((l) => l.trim())
    .find((l) => l && !/^(#|\||[-*+]\s|```|>)/.test(l));
  return (line ?? '')
    .replace(/!\[([^\]]*)\]\([^)]*\)/g, '')
    .replace(/\[\[([^\]]+)\]\]\([^)]*\)/g, '$1')
    .replace(/\[([^\]]+)\]\([^)]*\)/g, '$1')
    .replace(/[*_`]/g, '')
    .replace(/\s+/g, ' ')
    .trim();
}

/** The `layout` store's part of the tab: the list's view and what Add includes. */
interface Kept {
  readonly view?: ListView;
  readonly include?: readonly SessionLevel[];
}

/** The session files Open takes (v5's and v6's, archive and tree). */
const Accept = '.molx,.molj,.molsx,.molsj';

/** One save or open at a time, whatever asks: two would write or replace the session under each other. */
const SessionBusy: StructResult = {
  ok: false,
  code: 'blocked',
  message: 'The session is being saved or opened.',
};

export class SnapshotsPanelModel {
  readonly #host: SnapshotsHost;
  readonly #removed = new State<Removed | undefined>(undefined);
  /** What a press started, by what it is (`add`, `session`, `retake:<key>`, `apply:<key>`): its control shows it. */
  readonly #pending = new Pending();
  #timer: unknown;
  readonly #stopPicked: () => void;
  readonly #timers: NonNullable<SnapshotsHost['timers']>;

  readonly steps: ReadonlyState<readonly SnapshotStep[]>;
  readonly current: ReadonlyState<string | undefined>;
  readonly rows: ReadonlyState<readonly SnapshotRow[]>;
  readonly count: ReadonlyState<number>;
  /** Play from two steps on. */
  readonly playable: ReadonlyState<boolean>;
  readonly playing: ReadonlyState<boolean>;
  readonly listView: ReadonlyState<ListView>;
  readonly include: ReadonlyState<readonly SessionLevel[]>;
  /**
   * The picked step (viewer › Snapshots, as Scene's rows): a click picks it and shows it, a second click unpicks; the
   * editor is its. Gone with its step; follows its key's rename.
   */
  readonly picked = new State<string | undefined>(undefined);
  /** The picked step, as the editor shows it; none: no editor. */
  readonly editor: ReadonlyState<EditorValues | undefined>;
  /** The picked step's transition; none: it has none (a frame from the scene makes one). */
  readonly transition: ReadonlyState<TransitionValues | undefined>;
  /** "Removed … · Restore" while it can be restored (`viewerSpec.restoreMs`). */
  readonly removed: ReadonlyState<Removed | undefined> = this.#removed.asReadonly;
  /** Add, at work until the new step is shown. */
  readonly adding: OwnAction = this.#pending.action('add', { label: 'Add', icon: 'plus', run: () => this.add() });
  /** A frame of the picked step's transition from the scene. */
  readonly addingFrame: OwnAction = this.#pending.action('frame', {
    label: 'Add a frame',
    icon: 'plus',
    run: () => this.addFrame(),
  });
  /** The session is saved or opened now: one of them at a time. */
  readonly busy: ReadonlyState<boolean> = this.#pending.busy('session');
  /** The files Open takes. */
  readonly accept = Accept;

  constructor(host: SnapshotsHost) {
    this.#host = host;
    this.#timers = host.timers ?? {
      setTimeout: (f, ms) => setTimeout(f, ms),
      clearTimeout: (id) => clearTimeout(id as ReturnType<typeof setTimeout>),
    };
    const snaps = host.plugin.models.snapshots;
    this.steps = snaps.steps;
    this.current = snaps.current;
    this.playing = snaps.playing;
    // a row the same as before is the same value: the list keeps its node (and the focus) when the steps are written
    // again unchanged (an apply writes them), as `For` keeps an entry only for the same item (dom §5, `For`)
    let previous = new Map<string, SnapshotRow>();
    this.rows = derive(snaps.steps, (steps) => {
      const next = new Map<string, SnapshotRow>();
      const rows = steps.map((s, i) => {
        const row: SnapshotRow = {
          key: s.key,
          number: i + 1,
          title: s.title,
          line: firstLine(s.description),
          image: s.image,
        };
        const old = previous.get(s.key);
        const kept =
          old &&
          old.number === row.number &&
          old.title === row.title &&
          old.line === row.line &&
          old.image === row.image
            ? old
            : row;
        next.set(s.key, kept);
        return kept;
      });
      previous = next;
      return rows;
    });
    this.count = derive(snaps.steps, (s) => s.length);
    this.playable = derive(this.count, (n) => n > 1);
    const layout = host.plugin.models.settings.group('layout');
    const kept = derive(layout, (v) => (v.snapshots ?? {}) as Kept);
    const fallback = host.plugin.config.snapshot.include;
    this.#viewEdit = this.#keptEdit(
      'view',
      derive(kept, (k): ListView => (k.view === 'expanded' ? 'expanded' : 'compact')),
    );
    const include = this.#keptEdit(
      'include',
      derive(kept, (k) => k.include ?? fallback),
    );
    this.includeEdit = {
      ...include,
      live: false,
      validate: (l) => (l.length ? undefined : 'A snapshot includes something of the scene'),
      send: (l, o) =>
        include.send(
          IncludeLevels.map(([x]) => x).filter((x) => l.includes(x)),
          o,
        ),
    };
    const { transactions } = host.plugin.commands;
    this.listView = transactions.field(this.#viewEdit).value;
    this.include = transactions.field(this.includeEdit).value;
    // the picked step renamed (`snapshot.set-key`, here or elsewhere: the same place, the only key new to the list)
    // keeps its pick under its new key; gone (removed, the list replaced), nothing is picked
    let keys = snaps.steps.value.map((x) => x.key);
    const sub = snaps.steps.subscribe((steps) => {
      const before = keys;
      keys = steps.map((x) => x.key);
      const p = this.picked.value;
      if (p === undefined || keys.includes(p)) return;
      const at = before.indexOf(p);
      const renamed = at >= 0 && keys.length === before.length && !before.includes(keys[at]) ? keys[at] : undefined;
      this.picked.set(renamed);
    });
    this.#stopPicked = () => sub.unsubscribe();
    const delay = host.plugin.config.snapshot.playDelayMs;
    this.transition = derive(
      [snaps.steps, this.picked],
      (steps, key): TransitionValues | undefined => {
        const s = steps.find((x) => x.key === key);
        return s?.frames
          ? { frames: s.frames.map((ms) => ms / 1000), autoplay: !!s.autoplay, loop: !!s.loop }
          : undefined;
      },
      (a, b) => JSON.stringify(a) === JSON.stringify(b),
    );
    this.editor = derive([snaps.steps, this.picked], (steps, key) => {
      const s = steps.find((x) => x.key === key);
      return s
        ? {
            name: s.title,
            key: s.key,
            description: s.description,
            showFor: (s.durationMs ?? delay) / 1000,
            ...(s.cameraMs !== undefined
              ? { camera: s.cameraMs / 1000, cameraEasing: s.cameraEasing ?? 'linear' }
              : {}),
          }
        : undefined;
    });
  }

  #run(id: string, args: object = {}) {
    return this.#host.run(id, args);
  }

  readonly #viewEdit: TxSpec<ListView>;
  /** What Add includes, as its form edits it: in the levels' order, never none. */
  readonly includeEdit: TxSpec<readonly SessionLevel[]>;

  /** An edit begun for a form's row (its `transactions`); each row of the forms here names one. */
  begin<T>(spec: TxSpec<T> | undefined): Transaction<T> {
    if (!spec) throw new Error('No step is picked');
    return this.#host.plugin.commands.transactions.begin(spec);
  }

  /** A part of what the `layout` store keeps of the tab, as the key it edits (ui commands §4.8). */
  #keptEdit<K extends keyof Kept>(name: K, read: ReadonlyState<NonNullable<Kept[K]>>): TxSpec<NonNullable<Kept[K]>> {
    return {
      key: `setting:layout/snapshots.${name}`,
      read,
      equals: sameJson,
      label: 'Settings',
      send: (value, o) => {
        // the rest as it is kept now: the other part may have been set meanwhile
        const kept = (this.#host.plugin.models.settings.group('layout').value.snapshots ?? {}) as Kept;
        return this.#host.run('settings.set', { area: 'layout', values: { snapshots: { ...kept, [name]: value } } }, o);
      },
    };
  }

  setListView(view: ListView) {
    return this.#host.plugin.commands.transactions.edit(this.#viewEdit, view);
  }

  /** What Add includes from now on (a standing choice, kept per viewer); at least one level. */
  setInclude(levels: readonly SessionLevel[]) {
    const ordered = IncludeLevels.map(([l]) => l).filter((l) => levels.includes(l));
    if (!ordered.length) return Promise.resolve(undefined);
    return this.#host.plugin.commands.transactions.edit(this.includeEdit, ordered);
  }

  toggleInclude(level: SessionLevel) {
    const now = this.include.value;
    return this.setInclude(now.includes(level) ? now.filter((l) => l !== level) : [...now, level]);
  }

  /**
   * The current scene as a new step ("Snapshot n": from the count on, the next number no step's name uses, nor the
   * removed one's while it can be restored, so neither a remove nor a Restore makes one repeat), with what Add
   * includes; it becomes the current one (the editor below).
   */
  async add() {
    const steps = this.steps.value;
    const used = new Set(steps.map((s) => s.title));
    const removed = this.#host.plugin.models.snapshots.lastRemoved.value;
    if (removed) used.add(removed.title);
    let n = steps.length + 1;
    while (used.has(`Snapshot ${n}`)) n++;
    const r = await this.#run('snapshot.add', { title: `Snapshot ${n}`, include: this.include.value });
    if (r.ok) {
      const key = (r.value as { key: string }).key;
      this.picked.set(key);
      await this.#run('snapshot.apply', { key });
      this.#capture(key);
    }
    return r;
  }

  /** The last picture being taken (a step shows its number's tile until it arrives): tests and `idle` wait for it. */
  #capturing: Promise<void> = Promise.resolve();

  /**
   * Takes a step's picture from the view a moment after Add or Retake: the tile is there meanwhile (none without a
   * view). Asked for by the step's id (a retake or a re-added title is another step: its picture is its own), taken once
   * the camera has eased into it, and dropped when the view is no longer the step's (the person moved on).
   */
  #capture(key: string) {
    const snaps = this.#host.plugin.models.snapshots;
    const step = snaps.steps.value.find((s) => s.key === key);
    if (!step) return;
    const { id, cameraMs } = step;
    this.#capturing = this.#capturing.then(async () => {
      if (cameraMs) await new Promise<void>((done) => this.#timers.setTimeout(done, cameraMs + 50));
      const now = snaps.steps.value.find((s) => s.id === id);
      if (!now) return;
      const want = snaps.cameraOf(now.key);
      if (want && !(await this.#viewIs(want))) return;
      const image = await (this.#host.thumbnail?.() ?? viewThumbnail(this.#host.plugin)).catch(() => undefined);
      // the step may have gone, or been retaken, meanwhile
      const there = image ? snaps.steps.value.find((s) => s.id === id) : undefined;
      if (there) await this.#run('snapshot.set-image', { key: there.key, image: image! });
    });
  }

  /** Whether the view's camera is where a step's is (the person has not moved it since). */
  async #viewIs(want: { readonly position: readonly number[]; readonly target: readonly number[] }) {
    const r = await this.#run('camera.snapshot');
    if (!r.ok) return true;
    const c = r.value as { position: readonly number[]; target: readonly number[] };
    const near = (a: readonly number[], b: readonly number[]) => a.every((x, i) => Math.abs(x - b[i]) < 1e-2);
    return near(c.position, want.position) && near(c.target, want.target);
  }

  /** The pictures asked for are taken. */
  idle(): Promise<void> {
    return this.#capturing;
  }

  /** A step's picture (the expanded view's), none without one. */
  picture(key: string): Blob | undefined {
    return this.#host.plugin.models.snapshots.image(key);
  }

  apply = (key: string) => this.#pending.run(`apply:${key}`, () => this.#run('snapshot.apply', { key }));

  /** A click on a row: picks it and shows it (`snapshot.apply`); on the picked one, unpicks it (the scene stays). */
  pick(key: string) {
    if (this.picked.value === key) {
      this.picked.set(undefined);
      return Promise.resolve(undefined);
    }
    this.picked.set(key);
    return this.apply(key);
  }
  async retake(key: string) {
    const r = await this.#run('snapshot.retake', { key });
    if (r.ok) this.#capture(key);
    return r;
  }

  /** A row's Retake (its button, its menu's), at work until the step is taken again. */
  retaking(key: string): OwnAction {
    return this.#pending.action(`retake:${key}`, {
      label: 'Retake snapshot',
      icon: 'camera',
      run: () => this.retake(key),
    });
  }

  /** Whether a row's step is on its way to the canvas (its data may load again). */
  applying(key: string): ReadonlyState<boolean> {
    return this.#pending.busy(`apply:${key}`);
  }

  move = (key: string, to: number) => this.#run('snapshot.move', { key, to });

  /** A step up (-1) or down (1); at an end, nothing. */
  moveBy(key: string, dir: -1 | 1) {
    const i = this.steps.value.findIndex((s) => s.key === key);
    const to = i + dir;
    if (i < 0 || to < 0 || to >= this.steps.value.length) return Promise.resolve(undefined);
    return this.move(key, to);
  }

  /** Removes a step: no question and no undo step; Restore stays for `restoreMs`. */
  async remove(key: string) {
    const title = this.steps.value.find((s) => s.key === key)?.title ?? key;
    const r = await this.#run('snapshot.remove', { key });
    if (!r.ok) return r;
    this.#removed.set({ key, title: title || key });
    if (this.#timer !== undefined) this.#timers.clearTimeout(this.#timer);
    this.#timer = this.#timers.setTimeout(() => {
      this.#timer = undefined;
      this.#removed.set(undefined);
    }, this.#host.restoreMs ?? 8000);
    return r;
  }

  async restore() {
    const r = await this.#run('snapshot.restore-removed');
    this.#dropRestore();
    return r;
  }

  /** Restore's ✕ (status §1: a notice with an action has one): the row goes now, its time with it. */
  dismissRestore() {
    this.#dropRestore();
  }

  #dropRestore() {
    if (this.#timer !== undefined) this.#timers.clearTimeout(this.#timer);
    this.#timer = undefined;
    this.#removed.set(undefined);
  }

  /** Whether the page has the Story card. */
  get hasStory() {
    return leadsTo(this.#host.plugin, 'core.card.story');
  }

  /** The Story card (viewer › Story). */
  openStory() {
    return this.#run('view.open', { view: 'core.card.story' });
  }

  togglePlay() {
    return this.#run(this.playing.value ? 'snapshot.stop' : 'snapshot.play');
  }

  /** A row's "…": Retake, Move up, Move down (greyed at the ends with why), Remove (`remove`: the list's, its focus kept). */
  rowMenu(key: string, remove: () => void = () => void this.remove(key)): MenuItem[] {
    const i = this.steps.value.findIndex((s) => s.key === key);
    const last = this.steps.value.length - 1;
    return [
      { id: 'retake', ...this.retaking(key) },
      {
        id: 'up',
        label: 'Move up',
        icon: 'arrow-up',
        keys: 'Alt+↑',
        ...(i <= 0 ? { reason: 'It is the first' } : {}),
        run: () => void this.moveBy(key, -1),
      },
      {
        id: 'down',
        label: 'Move down',
        icon: 'arrow-down',
        keys: 'Alt+↓',
        ...(i >= last ? { reason: 'It is the last' } : {}),
        run: () => void this.moveBy(key, 1),
      },
      { id: 'remove', label: 'Remove', icon: 'trash-2', separated: true, run: remove },
    ];
  }

  // --- The editor ---

  /**
   * What is wrong with a key being typed for the picked step (EC-181): empty, not a key, or another step's; none
   * when it may be set. The plugin's own check, read before anything runs.
   */
  keyProblem(text: string): string | undefined {
    const key = this.picked.value;
    const to = text.trim();
    if (!to) return 'A key cannot be empty: links name it';
    if (refToId(to) !== to || to.startsWith('r_')) return `"${to}" is not a key: letters, digits, _, ., + or -`;
    const taken = this.steps.value.find((s) => s.key === to && s.key !== key);
    if (taken) return `The key "${to}" is taken by "${taken.title || taken.key}": keys are unique`;
    return undefined;
  }

  /**
   * A value of the picked step as the key it edits (ui commands §4.8), by the step's id: a rename of its key meanwhile
   * is no other step. `write`: its command's args for a value, the step as it is then.
   */
  #stepEdit<T>(
    name: string,
    command: string,
    read: (step: SnapshotStep) => T,
    write: (value: T, step: SnapshotStep) => object,
    validate?: (value: T) => string | undefined,
  ): TxSpec<T> | undefined {
    const { steps } = this;
    const step = steps.value.find((s) => s.key === this.picked.value);
    if (!step) return undefined;
    const { id } = step;
    let last = step;
    // (gone meanwhile: its last value; the command says it is gone)
    const now = () => (last = steps.value.find((s) => s.id === id) ?? last);
    return {
      key: `snapshot:${id}/${name}`,
      read: derive(steps, () => read(now()), sameJson),
      equals: sameJson,
      label: 'Snapshot',
      // one that may be refused is judged first, at its commit
      ...(validate ? { validate, live: false } : {}),
      send: (value, o) => {
        const s = now();
        return this.#host.run(command, { key: s.key, ...write(value, s) }, o);
      },
    };
  }

  /**
   * The edit of a row of the picked step's editor, by its param's name: the form's `transactions`, so what is set shows
   * at once and goes back when refused; none for a name that is no row or with no step picked.
   */
  editorEdit(name: string): TxSpec<any> | undefined {
    const delay = this.#host.plugin.config.snapshot.playDelayMs;
    switch (name) {
      case 'name':
        return this.#stepEdit(
          name,
          'snapshot.rename',
          (s) => s.title,
          (title) => ({ title }),
        );
      case 'key':
        // its `#key` links in every description renamed in the same edit; the pick follows (the list's subscription)
        return this.#stepEdit(
          name,
          'snapshot.set-key',
          (s) => s.key,
          (to) => ({ to: to.trim() }),
          (to) => this.keyProblem(to),
        );
      case 'description':
        return this.#stepEdit(
          name,
          'snapshot.set-description',
          (s) => s.description,
          (description) => ({ description }),
        );
      case 'showFor':
        // the list's own time is none of the step's (`null`)
        return this.#stepEdit(
          name,
          'snapshot.set-duration',
          (s) => (s.durationMs ?? delay) / 1000,
          (seconds) => ({ ms: ms(seconds) === delay ? null : ms(seconds) }),
        );
      case 'camera':
        return this.#stepEdit(
          name,
          'snapshot.set-camera-transition',
          (s) => (s.cameraMs ?? 0) / 1000,
          (seconds) => ({ ms: ms(seconds) }),
        );
      case 'cameraEasing':
        return this.#stepEdit<string>(
          name,
          'snapshot.set-camera-transition',
          (s) => s.cameraEasing ?? 'linear',
          (easing, s) => ({ ms: s.cameraMs ?? 0, easing }),
        );
      default:
        return undefined;
    }
  }

  /** The edit of a row of the transition's form (`autoplay`, `loop`, `frame<i>`: its seconds), as `editorEdit`. */
  transitionEdit(name: string): TxSpec<any> | undefined {
    if (name === 'autoplay' || name === 'loop')
      return this.#stepEdit(
        name,
        'snapshot.edit-transition',
        (s) => !!s[name],
        (on) => ({ [name]: on }),
      );
    const i = /^frame(\d+)$/.exec(name)?.[1];
    if (i === undefined) return undefined;
    return this.#stepEdit(
      name,
      'snapshot.edit-transition',
      (s) => (s.frames?.[+i] ?? 1000) / 1000,
      (seconds, s) => ({ durations: (s.frames ?? []).map((f, j) => (j === +i ? Math.max(1, ms(seconds)) : f)) }),
    );
  }

  /** The scene as a frame of the picked step's transition (`snapshot.add-frame`; the first makes the transition). */
  addFrame(seconds = 1) {
    const key = this.picked.value;
    return key === undefined
      ? undefined
      : this.#run('snapshot.add-frame', { key, durationMs: Math.round(seconds * 1000) });
  }

  /** The last frame of the picked step's transition removed. */
  removeFrame() {
    const key = this.picked.value;
    const n = this.transition.value?.frames.length ?? 0;
    return key === undefined || !n ? undefined : this.#run('snapshot.edit-transition', { key, remove: n - 1 });
  }

  /** The picked step's transition taken away. */
  removeTransition() {
    const key = this.picked.value;
    return key === undefined ? undefined : this.#run('snapshot.set-transition', { key, transition: null });
  }

  // --- The session: Save, Open, share ---

  /**
   * The session with its snapshots: an archive with its data (`archive`, v5's Session) or the tree (`tree`, v5's
   * State), to the page's download.
   */
  async save(form: 'archive' | 'tree'): Promise<StructResult> {
    if (this.busy.value) return SessionBusy;
    return this.#pending.run('session', async () => {
      const r = await this.#run('session.save', { form });
      if (r.ok) await this.#host.save?.(r.value as { name: string; bytes: Uint8Array });
      return r;
    });
  }

  /** A session file, its snapshots with it (`session.open`: one undo step); `read` gives its bytes. */
  async open(
    read: () => Promise<{ readonly name: string; readonly bytes: Uint8Array } | undefined>,
  ): Promise<StructResult | undefined> {
    if (this.busy.value) return SessionBusy;
    return this.#pending.run('session', async () => {
      const file = await read();
      return file ? this.#run('session.open', { file }) : undefined;
    });
  }

  dispose() {
    this.#dropRestore();
    this.#stopPicked();
  }
}
