/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Snapshots tab's model, with no DOM (viewer › Snapshots): the rows over `plugin.models.snapshots`, the list's view
// and what Add includes (both kept per viewer in the `layout` store, never in a session or a snapshot), the current
// step's editor (a key checked as it is typed, EC-181), the last removal's Restore for `viewerSpec.restoreMs`, the
// rows' menu, and the session's Save, Open and share link. Every action runs its command as the person's.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { SessionLevel, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { SnapshotStep } from '@molstar/struct-plugin/default';
import { refToId } from '@molstar/struct-plugin/session/ref-id';
import { viewThumbnail } from '../export/thumbnail.js';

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
  run(id: string, args?: object): Promise<StructResult>;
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

export class SnapshotsPanelModel {
  readonly #host: SnapshotsHost;
  readonly #removed = new State<Removed | undefined>(undefined);
  readonly #busy = new State<string | undefined>(undefined);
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
  /** What runs now (a save, an open): its words. */
  readonly busy: ReadonlyState<string | undefined> = this.#busy.asReadonly;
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
    this.listView = derive(kept, (k) => (k.view === 'expanded' ? 'expanded' : 'compact'));
    const fallback = host.plugin.config.snapshot.include;
    this.include = derive(kept, (k) => k.include ?? fallback);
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

  #keep(patch: Kept) {
    const layout = this.#host.plugin.models.settings.group('layout').value;
    const kept = (layout.snapshots ?? {}) as Kept;
    return this.#run('settings.set', { area: 'layout', values: { snapshots: { ...kept, ...patch } } });
  }

  setListView(view: ListView) {
    return this.#keep({ view });
  }

  /** What Add includes from now on (a standing choice, kept per viewer); at least one level. */
  setInclude(levels: readonly SessionLevel[]) {
    const ordered = IncludeLevels.map(([l]) => l).filter((l) => levels.includes(l));
    if (!ordered.length) return Promise.resolve(undefined);
    return this.#keep({ include: ordered });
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

  apply = (key: string) => this.#run('snapshot.apply', { key });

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
      { id: 'retake', label: 'Retake snapshot', icon: 'camera', run: () => void this.retake(key) },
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

  rename(title: string) {
    const key = this.picked.value;
    return key === undefined ? undefined : this.#run('snapshot.rename', { key, title });
  }

  /** A new key, its `#key` links in every description renamed in the same edit; refused when `keyProblem` says so. */
  async setKey(to: string) {
    const key = this.picked.value;
    if (key === undefined || this.keyProblem(to) || to.trim() === key) return undefined;
    // the pick follows the rename (the list's subscription above)
    return this.#run('snapshot.set-key', { key, to: to.trim() });
  }

  setDescription(description: string) {
    const key = this.picked.value;
    return key === undefined ? undefined : this.#run('snapshot.set-description', { key, description });
  }

  /** Seconds it shows while the story plays; the list's (`null`) when it equals it. */
  setShowFor(seconds: number) {
    const key = this.picked.value;
    if (key === undefined || !Number.isFinite(seconds) || seconds < 0) return undefined;
    const ms = Math.round(seconds * 1000);
    return this.#run('snapshot.set-duration', {
      key,
      ms: ms === this.#host.plugin.config.snapshot.playDelayMs ? null : ms,
    });
  }

  /** Seconds the camera eases into the picked step and how (`snapshot.set-camera-transition`; 0: it jumps). */
  setCamera(seconds: number, easing?: string) {
    const key = this.picked.value;
    if (key === undefined || !Number.isFinite(seconds) || seconds < 0) return undefined;
    return this.#run('snapshot.set-camera-transition', {
      key,
      ms: Math.round(seconds * 1000),
      ...(easing ? { easing } : {}),
    });
  }

  /** The scene as a frame of the picked step's transition (`snapshot.add-frame`; the first makes the transition). */
  addFrame(seconds = 1) {
    const key = this.picked.value;
    return key === undefined
      ? undefined
      : this.#run('snapshot.add-frame', { key, durationMs: Math.round(seconds * 1000) });
  }

  /** The picked step's transition edited: its autoplay, its loop, each frame's seconds, a frame removed. */
  editTransition(patch: { autoplay?: boolean; loop?: boolean; seconds?: readonly number[]; remove?: number }) {
    const key = this.picked.value;
    if (key === undefined) return undefined;
    const { seconds, ...rest } = patch;
    return this.#run('snapshot.edit-transition', {
      key,
      ...rest,
      ...(seconds ? { durations: seconds.map((s) => Math.max(1, Math.round(s * 1000))) } : {}),
    });
  }

  /** The picked step's transition taken away. */
  removeTransition() {
    const key = this.picked.value;
    return key === undefined ? undefined : this.#run('snapshot.set-transition', { key, transition: null });
  }

  // --- The session: Save, Open, share ---

  async #busyWith<T>(what: string, fn: () => Promise<T>): Promise<T> {
    this.#busy.set(what);
    try {
      return await fn();
    } finally {
      this.#busy.set(undefined);
    }
  }

  /**
   * The session with its snapshots: an archive with its data (`archive`, v5's Session) or the tree (`tree`, v5's
   * State), to the page's download.
   */
  save(form: 'archive' | 'tree') {
    return this.#busyWith('Saving…', async () => {
      const r = await this.#run('session.save', { form });
      if (r.ok) await this.#host.save?.(r.value as { name: string; bytes: Uint8Array });
      return r;
    });
  }

  /** A session file, its snapshots with it (`session.open`: one undo step). */
  open(file: { readonly name: string; readonly bytes: Uint8Array }) {
    return this.#busyWith('Opening…', () => this.#run('session.open', { file }));
  }

  dispose() {
    this.#dropRestore();
    this.#stopPicked();
  }
}
