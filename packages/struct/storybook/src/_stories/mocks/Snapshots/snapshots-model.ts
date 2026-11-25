/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Snapshots mock's model: the fake plugin with the `snapshot.*`, `audio.*`, `highlight.*`, `focus.set` and
// `camera.reset` stand-ins named as commands.md and markdown.md name them, the snapshot list (what
// `plugin.models.snapshots` will be), the `link` highlight channel, the audio player (`models.audio`) and the stepper
// the Story card reads. Fake: no engine; a step is a look and a camera view. Deleted with the mock.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { type StepperModel } from '@molstar/ui/components/playback/stepper-model';
import { Timeline } from '@molstar/ui/components/playback/timeline-model';
import { StatusModel } from '@molstar/ui/status/status-model';
import { type CommandResult, FakeStructPlugin, type SceneNode } from '../../support/fake-plugin.js';
import { pictureUri } from './snapshots-canvas.js';
import {
  defaultShowFor,
  type Look,
  look,
  type Part,
  partBox,
  refs,
  type Snapshot,
  storyScene,
  type View,
  views,
} from './snapshots-data.js';
import { createMarkdownHost, type LinkMarks, textifyLinks } from './snapshots-links.js';

export type Panel = 'snapshots' | 'story';
/** The list's two views (styles §8.5): compact (one line a snapshot, no picture) and expanded (lg rows, the pictures). */
export type ListView = 'compact' | 'expanded';

/** `models.audio` (markdown.md, Images and audio): one player per plugin. */
export interface AudioState {
  src: string | undefined;
  state: 'idle' | 'loading' | 'playing' | 'paused' | 'failed';
  time: number;
  duration: number;
  /** Why it failed. */
  reason?: string;
}

/** What the person may keep from a removal: the step and where it was (the last removal only, F-SNAP-2). */
export interface Removed {
  snapshot: Snapshot;
  index: number;
}

export const includeOptions: [string, string][] = [
  ['data', 'Data'],
  ['scene', 'Scene'],
  ['behaviors', 'Behaviors'],
  ['sequences', 'Sequences'],
  ['selections', 'Selections'],
  ['camera', 'Camera'],
];

/** How long Restore stays after a removal (the mock's: the drafts name none). */
export const restoreMs = 8000;
const audioSeconds = 24;
/** The audio sources the policy reads (an archive's); anything else is refused (EC-366). */
const allowedAudio = new Set(['narration.mp3']);

const ok = (changed = true): CommandResult => ({ ok: true, changed });
const fail = (
  c: 'invalid' | 'not-found' | 'unavailable' | 'blocked',
  message: string,
  hint?: string,
): CommandResult => ({
  ok: false,
  class: c,
  message,
  hint,
});

const lerp = (a: number, b: number, t: number) => a + (b - a) * t;
const ease = (t: number) => (t < 0.5 ? 2 * t * t : 1 - (-2 * t + 2) ** 2 / 2);

export interface SnapshotsMockOptions {
  steps: readonly Snapshot[];
  /** The step applied at the start (none: nothing current). */
  current?: string;
  panel?: Panel;
  /** The list's view at the start (default compact). */
  listView?: ListView;
  /** The first line to show in the list's rows. */
  playing?: boolean;
}

/** The mock's whole state; every action is a command run through `plugin.commands.run`. */
export class SnapshotsMock {
  readonly plugin = new FakeStructPlugin({ scene: storyScene() });
  /** The stage's status line: a finished action is a toast (visual-language.md, B9). */
  readonly status = new StatusModel();
  readonly steps: State<readonly Snapshot[]>;
  readonly currentId = new State<string | undefined>(undefined);
  readonly current: ReadonlyState<Snapshot | undefined>;
  readonly panel: State<Panel>;
  /**
   * The list's view: a view state, not the session's (a per-viewer preference in persistence terms: remembered for the
   * person, never in a session or a snapshot).
   */
  readonly listView: State<ListView>;
  /** What the mock's scene shows now: what Add and Retake capture, what a step applies. */
  readonly live = new State<Look>(look('all'));
  readonly camera = new State<View>(views.all);
  /** The parts the `link` highlight channel lights (interaction.md, Highlight channels). */
  readonly lit = new State<ReadonlySet<Part>>(new Set());
  readonly playing = new State(false);
  readonly removed = new State<Removed | undefined>(undefined);
  readonly include = new State<readonly string[]>(['scene', 'camera']);
  readonly audio = new State<AudioState>({ src: undefined, state: 'idle', time: 0, duration: audioSeconds });
  /** The current step's transition: timed, seeks the camera between where it was and where the step puts it. */
  readonly transition: Timeline;
  readonly stepper: StoryStepper;
  /** The Markdown host's marks (one per root that shows a description). */
  readonly hosts: LinkMarks[] = [];
  #from: View = views.all;
  #to: View = views.all;
  #playTimer: ReturnType<typeof setTimeout> | undefined;
  #audioTimer: ReturnType<typeof setInterval> | undefined;
  #removeTimer: ReturnType<typeof setTimeout> | undefined;
  #counter: number;

  constructor(options: SnapshotsMockOptions) {
    this.steps = new State(options.steps);
    this.#counter = options.steps.length;
    this.panel = new State(options.panel ?? 'snapshots');
    this.listView = new State<ListView>(options.listView ?? 'compact');
    this.current = derive([this.steps, this.currentId], (s, id) => s.find((x) => x.id === id));
    this.transition = new Timeline({
      duration: 1,
      periodic: false,
      fps: 30,
      onSeek: (t) => this.#seekCamera(t),
    });
    this.transition.setLength(0);
    this.stepper = new StoryStepper(this);
    this.#register();
    if (options.current) this.plugin.commands.run('snapshot.apply', { id: options.current });
    if (options.playing) this.plugin.commands.run('snapshot.play', {});
  }

  /** A fresh Markdown host for one root (the card, the editor's preview). */
  host(options: { preview?: boolean } = {}): LinkMarks {
    const marks = createMarkdownHost(
      {
        hasCommand: (id) => this.plugin.commands.has(id),
        run: (id, args) => this.plugin.commands.run(id, args),
        say: (text, kind, options) => this.status.post(text, kind, options),
        archiveImage: (path) =>
          new Promise((resolve) =>
            // A read through the policy takes a moment (origin `file`); only the archive's fold picture exists here.
            setTimeout(
              () =>
                resolve(
                  path === 'archive/fold.png'
                    ? pictureUri(look('all', { color: 'secondary-structure' }), views.all)
                    : undefined,
                ),
              250,
            ),
          ),
      },
      options,
    );
    this.hosts.push(marks);
    return marks;
  }

  node(part: Part): SceneNode | undefined {
    return this.plugin.node(refs[part]?.node ?? '');
  }

  dispose() {
    clearTimeout(this.#playTimer);
    clearTimeout(this.#removeTimer);
    clearInterval(this.#audioTimer);
    this.transition.pause();
    this.status.dismiss();
  }

  index(id: string | undefined): number {
    return this.steps.value.findIndex((s) => s.id === id);
  }

  /** The step's effective time on screen while the list plays (`config.snapshots.playDelayMs`, or its own). */
  showFor(s: Snapshot): number {
    return s.showFor ?? defaultShowFor;
  }

  // --- The camera and the transition ---

  #seekCamera(t: number) {
    const d = this.transition.duration?.value ?? 0;
    const k = d > 0 ? ease(Math.min(1, t / d)) : 1;
    this.camera.set({
      cx: lerp(this.#from.cx, this.#to.cx, k),
      cy: lerp(this.#from.cy, this.#to.cy, k),
      scale: lerp(this.#from.scale, this.#to.scale, k),
    });
  }

  #goTo(view: View, animate: number) {
    this.#from = this.camera.value;
    this.#to = view;
    if (animate > 0) {
      this.transition.setLength(animate);
      this.transition.seek(0);
      this.camera.set(this.#from);
      this.transition.play();
    } else {
      this.transition.setLength(0);
      this.camera.set(view);
    }
  }

  // --- The commands (commands.md: snapshot, camera, focus, highlight; markdown.md: audio) ---

  #find(a: { id?: string; key?: string }): Snapshot | undefined {
    return this.steps.value.find((s) => (a.id !== undefined ? s.id === a.id : s.key === a.key));
  }

  #apply(s: Snapshot) {
    // Applying is viewing (F-SNAP-2): no undo step. The `link` channel clears when the description is replaced.
    this.lit.set(new Set());
    this.currentId.set(s.id);
    this.live.set(s.look);
    this.#goTo(views[s.look.zoom], s.transition ?? 0);
  }

  #schedule() {
    clearTimeout(this.#playTimer);
    if (!this.playing.value) return;
    const s = this.current.value;
    this.#playTimer = setTimeout(
      () => {
        const steps = this.steps.value;
        if (steps.length < 2 || !this.playing.value) return this.playing.set(false);
        this.plugin.commands.run('snapshot.next', {});
      },
      (s ? this.showFor(s) : defaultShowFor) * 1000,
    );
  }

  #parts(target: any): Part[] | undefined {
    const select = target?.select;
    if (!select) return undefined;
    if (select.query) {
      const q = String(select.query).toLowerCase();
      if (q.includes('rea')) return ['lig'];
      if (q.includes('resi') || q.includes('around')) return ['pocket'];
      return [];
    }
    if (select.address !== undefined) {
      const addr = String(select.address);
      if (addr === 'A') return ['chainA'];
      if (addr === 'B') return ['chainB'];
      return /^A:\d/.test(addr) ? ['pocket'] : [];
    }
    const of: any[] = select.of ?? [];
    const parts = of
      .map((a) => Object.entries(refs).find(([, r]) => r.node === a.node)?.[0] as Part | undefined)
      .filter((p): p is Part => !!p);
    return parts;
  }

  #register() {
    const { plugin } = this;
    const reg = (id: string, h: (a: any) => CommandResult) => plugin.register(id, h);
    reg('snapshot.apply', (a: { id?: string; key?: string }) => {
      const s = this.#find(a);
      if (!s) return fail('not-found', `No snapshot with the key '${a.key ?? a.id}'.`, 'Keys are in the list.');
      const changed = this.currentId.value !== s.id;
      this.#apply(s);
      this.#schedule();
      return ok(changed);
    });
    const step = (by: number) => (): CommandResult => {
      const steps = this.steps.value;
      if (!steps.length) return fail('unavailable', 'No snapshots.');
      const i = this.index(this.currentId.value);
      // From none, next is the first and previous the last; both wrap.
      const to = i < 0 ? (by > 0 ? 0 : steps.length - 1) : (i + by + steps.length) % steps.length;
      this.#apply(steps[to]);
      this.#schedule();
      return ok();
    };
    reg('snapshot.next', step(1));
    reg('snapshot.previous', step(-1));
    reg('snapshot.play', (a: { restart?: boolean }) => {
      const steps = this.steps.value;
      if (steps.length < 2) return fail('unavailable', 'Two or more snapshots to play.');
      if (a.restart || !this.current.value) this.#apply(steps[0]);
      this.playing.set(true);
      this.#schedule();
      return ok();
    });
    reg('snapshot.stop', () => {
      const was = this.playing.value;
      this.playing.set(false);
      clearTimeout(this.#playTimer);
      this.transition.pause();
      return ok(was);
    });
    reg('snapshot.seek', (a: { time: number }) => {
      this.transition.pause();
      this.transition.seek(a.time);
      return ok();
    });
    reg('snapshot.play-transition', () => {
      const s = this.current.value;
      if (!s?.transition) return fail('unavailable', 'This snapshot has no transition.');
      this.transition.pause();
      this.#from = this.camera.value.scale > 1.01 ? views.all : this.#from;
      this.transition.seek(0);
      this.camera.set(this.#from);
      this.transition.play();
      return ok();
    });
    reg('snapshot.add', (a: { include?: readonly string[] }) => {
      const n = ++this.#counter;
      let key = `snapshot-${n}`;
      while (this.steps.value.some((s) => s.key === key)) key = `${key}-2`;
      const next: Snapshot = {
        id: `sn${n}`,
        key,
        title: `Snapshot ${n}`,
        description: '',
        look: { ...this.live.value },
      };
      this.steps.set([...this.steps.value, next]);
      this.currentId.set(next.id);
      this.status.post(
        `Added "${next.title}" (${(a.include ?? this.include.value).join(', ') || 'nothing'})`,
        'success',
      );
      return ok();
    });
    reg('snapshot.retake', (a: { id: string }) => {
      const s = this.#find(a);
      if (!s) return fail('not-found', 'No such snapshot.');
      this.#patch(s.id, { look: { ...this.live.value }, picture: true });
      this.status.post(`Retook "${s.title}" from the scene`, 'success');
      return ok();
    });
    reg('snapshot.remove', (a: { id: string }) => {
      const i = this.index(a.id);
      if (i < 0) return fail('not-found', 'No such snapshot.');
      const snapshot = this.steps.value[i];
      const rest = this.steps.value.filter((s) => s.id !== a.id);
      this.steps.set(rest);
      if (this.currentId.value === a.id) {
        const next = rest[Math.min(i, rest.length - 1)];
        if (next) this.#apply(next);
        else this.currentId.set(undefined);
      }
      if (rest.length < 2) this.playing.set(false);
      // The last removal only is kept (F-SNAP-2); Restore is offered for a while.
      this.removed.set({ snapshot, index: i });
      clearTimeout(this.#removeTimer);
      this.#removeTimer = setTimeout(() => this.removed.set(undefined), restoreMs);
      return ok();
    });
    reg('snapshot.restore-removed', () => {
      const r = this.removed.value;
      if (!r) return fail('unavailable', 'Nothing was removed.');
      const steps = [...this.steps.value];
      steps.splice(Math.min(r.index, steps.length), 0, r.snapshot);
      this.steps.set(steps);
      this.removed.set(undefined);
      clearTimeout(this.#removeTimer);
      this.status.post(`Restored "${r.snapshot.title}"`, 'success');
      return ok();
    });
    reg('snapshot.move', (a: { id: string; index: number }) => {
      const from = this.index(a.id);
      if (from < 0) return fail('not-found', 'No such snapshot.');
      const steps = [...this.steps.value];
      const [s] = steps.splice(from, 1);
      steps.splice(Math.min(Math.max(a.index, 0), steps.length), 0, s);
      this.steps.set(steps);
      return ok(from !== a.index);
    });
    reg('snapshot.rename', (a: { id: string; title: string }) => {
      if (!this.#find(a)) return fail('not-found', 'No such snapshot.');
      this.#patch(a.id, { title: a.title });
      return ok();
    });
    reg('snapshot.set-description', (a: { id: string; description: string }) => {
      if (!this.#find(a)) return fail('not-found', 'No such snapshot.');
      this.#patch(a.id, { description: a.description });
      return ok();
    });
    // Not in commands.md: the key and "show for" are edited in the editor, so they need a command each (a gap).
    reg('snapshot.set-key', (a: { id: string; key: string }) => {
      const taken = this.steps.value.find((s) => s.key === a.key && s.id !== a.id);
      if (taken)
        return fail('invalid', `The key '${a.key}' is taken by "${taken.title}".`, 'Keys are unique: links name them.');
      // The links to the old key follow in every description, in the same edit (views.md, Snapshots).
      const old = this.#find(a)?.key;
      let followed = 0;
      const rename = (text: string) =>
        old && old !== a.key
          ? text.replace(
              new RegExp(
                `\\]\\(#${old.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')}\\)|apply-snapshot=${old.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')}(?![\\w-])`,
                'g',
              ),
              (m) => {
                followed++;
                return m.startsWith(']') ? `](#${a.key})` : `apply-snapshot=${a.key}`;
              },
            )
          : text;
      this.steps.set(
        this.steps.value.map((s) => ({ ...s, description: rename(s.description), key: s.id === a.id ? a.key : s.key })),
      );
      if (followed)
        this.status.post(
          `${followed} link${followed === 1 ? '' : 's'} to #${old} now ${followed === 1 ? 'points' : 'point'} to #${a.key}`,
          'info',
        );
      return ok();
    });
    reg('snapshot.set-duration', (a: { id: string; showFor: number }) => {
      this.#patch(a.id, { showFor: a.showFor });
      this.#schedule();
      return ok();
    });
    // The mock's own: the person changes the scene (what Add and Retake capture).
    reg('scene.set-look', (a: { look: Partial<Look> }) => {
      const next = { ...this.live.value, ...a.look };
      this.live.set(next);
      if (a.look.zoom) this.#goTo(views[next.zoom], 0);
      return ok();
    });
    reg('camera.reset', () => {
      this.#goTo(views.all, 0);
      return ok();
    });
    reg('focus.set', (a: { target?: unknown; radius?: number }) => {
      const parts = this.#parts(a.target);
      if (!parts?.length) return fail('not-found', 'Nothing there to focus.');
      const boxes = parts.map((p) => partBox[p]);
      const minX = Math.min(...boxes.map((b) => b.cx - b.r));
      const maxX = Math.max(...boxes.map((b) => b.cx + b.r));
      const minY = Math.min(...boxes.map((b) => b.cy - b.r));
      const maxY = Math.max(...boxes.map((b) => b.cy + b.r));
      const pad = 1 + (a.radius ?? 0) / 20;
      const scale = Math.min(6, Math.min(200 / ((maxX - minX) * pad), 140 / ((maxY - minY) * pad)));
      this.#goTo({ cx: (minX + maxX) / 2, cy: (minY + maxY) / 2, scale }, 0);
      return ok();
    });
    reg('highlight.set', (a: { channel?: string; target?: unknown }) => {
      const parts = this.#parts(a.target) ?? [];
      this.lit.set(new Set(parts));
      return ok();
    });
    reg('highlight.clear', () => {
      if (!this.lit.value.size) return ok(false);
      this.lit.set(new Set());
      return ok();
    });
    reg('view.open', (a: { view: Panel }) => {
      if (a.view === 'snapshots') this.plugin.commands.run('audio.close', {});
      this.panel.set(a.view);
      return ok();
    });
    // The audio player (models.audio): one per plugin, started by a gesture, kept across steps, closed with the card.
    reg('audio.play', (a: { src: string }) => this.#audioPlay(a.src));
    reg('audio.toggle', (a: { src?: string }) => {
      const au = this.audio.value;
      if (a.src && a.src !== au.src) return this.#audioPlay(a.src);
      if (au.state === 'playing') return this.#audioPause();
      return au.src ? this.#audioPlay(au.src) : fail('unavailable', 'No audio to play.');
    });
    reg('audio.pause', () => this.#audioPause());
    reg('audio.stop', () => {
      this.#audioHalt();
      this.#audioSet({ time: 0, state: this.audio.value.src ? 'paused' : 'idle' });
      return ok();
    });
    reg('audio.close', () => {
      this.#audioHalt();
      this.#audioSet({ src: undefined, state: 'idle', time: 0, reason: undefined });
      return ok();
    });
  }

  #patch(id: string, patch: Partial<Snapshot>) {
    this.steps.set(this.steps.value.map((s) => (s.id === id ? { ...s, ...patch } : s)));
  }

  #audioSet(p: Partial<AudioState>) {
    this.audio.set({ ...this.audio.value, ...p });
  }

  #audioHalt() {
    clearInterval(this.#audioTimer);
    this.#audioTimer = undefined;
  }

  #audioPlay(src: string): CommandResult {
    this.#audioHalt();
    const name = src.split('/').pop() ?? src;
    if (!allowedAudio.has(src)) {
      // Refused by the policy with an issue; the bar says it failed (EC-366): the player's lasting state, a mark in
      // place. The link's host posts the refused run once to the status line (visual-language.md B9).
      const reason = `${name} is from a host the policy does not list.`;
      this.audio.set({ src, state: 'failed', time: 0, duration: audioSeconds, reason });
      return fail('blocked', reason);
    }
    const same = this.audio.value.src === src;
    this.audio.set({ src, state: 'loading', time: same ? this.audio.value.time : 0, duration: audioSeconds });
    setTimeout(() => {
      if (this.audio.value.src !== src || this.audio.value.state !== 'loading') return;
      this.#audioSet({ state: 'playing' });
      this.#audioTimer = setInterval(() => {
        const t = this.audio.value.time + 0.25;
        if (t >= audioSeconds) {
          this.#audioHalt();
          this.#audioSet({ time: 0, state: 'paused' });
        } else this.#audioSet({ time: t });
      }, 250);
    }, 400);
    return ok();
  }

  #audioPause(): CommandResult {
    if (this.audio.value.state !== 'playing') return ok(false);
    this.#audioHalt();
    this.#audioSet({ state: 'paused' });
    return ok();
  }
}

/** The Story card's stepper over the snapshot list (`@molstar/ui`'s `StepperModel`), every move a command. */
class StoryStepper implements StepperModel {
  readonly count: ReadonlyState<number>;
  readonly index: ReadonlyState<number>;
  readonly titles: ReadonlyState<readonly string[]>;
  readonly title: ReadonlyState<string | undefined>;
  readonly description: ReadonlyState<string | undefined>;
  readonly playing: ReadonlyState<boolean>;
  markdown: StepperModel['markdown'];

  constructor(private readonly m: SnapshotsMock) {
    this.count = derive(m.steps, (s) => s.length);
    this.index = derive([m.steps, m.currentId], (s, id) => s.findIndex((x) => x.id === id));
    this.titles = derive(m.steps, (s) => s.map((x) => x.title));
    this.title = derive(m.current, (c) => c?.title);
    // Links that cannot run are text naming what they would do (markdown.md); the host cannot do it from a link.
    this.description = derive(m.current, (c) =>
      c ? textifyLinks(c.description, { hasCommand: (id) => m.plugin.commands.has(id) }) : undefined,
    );
    this.playing = m.playing;
  }

  previous() {
    this.m.plugin.commands.run('snapshot.previous', {});
  }
  next() {
    this.m.plugin.commands.run('snapshot.next', {});
  }
  goTo(index: number) {
    const s = this.m.steps.value[index];
    if (s) this.m.plugin.commands.run('snapshot.apply', { id: s.id });
  }
  togglePlay() {
    this.m.plugin.commands.run(this.m.playing.value ? 'snapshot.stop' : 'snapshot.play', {});
  }
  /** `#key`: the engine's snapshot link. */
  openLink(href: string) {
    if (href.startsWith('#')) this.m.plugin.commands.run('snapshot.apply', { key: decodeURIComponent(href.slice(1)) });
  }
}
