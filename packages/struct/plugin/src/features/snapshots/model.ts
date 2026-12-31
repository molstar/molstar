/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.models.snapshots` (plugin › Session › Snapshots): the story's steps, a list over the engine's snapshot list
// (its owner for now: the MolViewSpec runtime writes it; plugin › Session › Runtime), each step keyed. Its edits are
// saved, not undone; applying, playing and seeking are viewing. Playback and transitions step on the clock port, never
// the host's timers. Each reaction is one named function (a trigger and its effect): `followEngineList`,
// `adoptEngineTransitions`, `playbackTick`, `transitionTick`. Every transition is the model's, whoever started it; the
// current step's is read for a playback bar: its time, length, loop and shortest frame (plugin › Session › Snapshots).

import { transientCells } from '../../engine/transient-cells.js';
import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { PluginContext } from '@molstar/engine/context';
import { PluginState } from '@molstar/engine/state';
import type { Asset } from '@molstar/core/util/assets';
import { locationName } from '@molstar/core/util/location-name';
import { UUID } from '@molstar/core/util/uuid';
import type { EasingKind } from '@molstar/core/math/easing';
import type { PluginStateSnapshotManager } from '@molstar/engine/state/manager/snapshots';
import type { StructClock } from '../../engine/ports.js';
import { codeMessage } from '../../reporting/codes.js';
import { codedError } from '../../reporting/errors.js';
import { plainText, redactText } from '../../security/text.js';
import type { PutBack } from '../../commands/checkpoint.js';
import { withoutClass } from '../../engine/errors.js';
import { stepKeys, type StepMeta, stepMeta } from '../../session/meta.js';
import { refToId } from '../../session/ref-id.js';
import type { SessionConfig, SessionLevel } from '../../session/types.js';
import type { SettleSource } from '../../engine/settle.js';
import type { StructIssue } from '../../reporting/log.js';
import { type LinkCommand, type LinkContext, placeRefs, readOnLoad } from './links.js';

/** What the story reaches of the plugin: the link context, a link's run (origin `link`), the log, its occurrences. */
export interface SnapshotsHost {
  links(): LinkContext;
  runLink(command: LinkCommand): Promise<{ readonly ok: boolean; readonly message?: string }>;
  report(issue: StructIssue): void;
  /** The numbers of the structures that are open. */
  numbers?(): StepMeta['numbers'];
  /** What comes until the function it gives is called is a step's, and has these numbers. */
  bringBack?(numbers: NonNullable<StepMeta['numbers']>): () => void;
  /** Whether a cell is a node a target names: a structure or a component. */
  isPlace?(ref: string): boolean;
  /** A step came into the list: what it names is read as it was before, else as a file's (plugin › Security › Steps). */
  listed?(snapshot: PluginState.Snapshot): void;
  /** Resolves once no run that writes the document is open. */
  idle?(): Promise<void>;
  /** The story plays on to another step; what it gives is called once that is shown. */
  replaces?(): () => void;
  /** Whether a picture is held: nothing read (`SnapshotsModel.hasPicture`). */
  hasPicture?(src: string): boolean;
  /** A picture a description names, read (`SnapshotsModel.picture`). */
  picture?(src: string, options: PictureOptions): Promise<DescribedPicture> | undefined;
  /** No step is left. */
  unlisted?(): void;
  /** A step shown, once whichever path showed it (`apply`, or the engine's own): the `snapshot` occurrence. */
  applied?(key: string): void;
  /** Shows a step by `work`, its reads ended by `signal`: the document is then as it was before (`runs.showing`). */
  showing?(signal: AbortSignal, work: () => Promise<void>): Promise<void>;
  /** A step is about to show; `camera`: it says where the camera goes. */
  applying?(camera: boolean): void | Promise<void>;
}

/** A description's picture. */
export interface DescribedPicture {
  /**
   * Its bytes, typed by what they are. A drawing (`image/svg+xml`) may hold a script, which runs with the page's origin
   * once the drawing's `blob:` is opened in a tab: show it by a `data:` address, which has none.
   */
  readonly blob: Blob;
  /** Its width by its height: what it takes decoded; 0 for a drawing. */
  readonly pixels: number;
}

/** How a description's picture is read. */
export interface PictureOptions {
  /** Only what an opened archive has: no address is read. */
  readonly held?: boolean;
  readonly signal?: AbortSignal;
}

/** The most frames a step's transition holds (`snapshot.add-frame` refuses past it). */
export const MaxTransitionFrames = 100;

/** The engine's camera reset duration (ms; Canvas3D's `cameraResetDurationMs`): a step's camera ease without its own. */
export const DefaultCameraMs = 250;

/** What a kept step retains of memory per cell of its scene, in bytes: its transforms are plain objects of its own. */
const StepBytesPerCell = 700;

/** What a run that shows a step says when another scene, an undo or a load came first. */
export const GivenUp = 'The step was not shown: something else came first';

/** A step of the story. */
export interface SnapshotStep {
  /** Its key: `#key` links between steps. */
  readonly key: string;
  /** The engine's id of this take of it: a retake or a step added under a freed key has another. */
  readonly id: string;
  readonly title: string;
  /** Markdown, with command links. */
  readonly description: string;
  readonly durationMs?: number;
  /** Whether it has a picture (an asset). */
  readonly image: boolean;
  readonly include: readonly SessionLevel[];
  readonly form: 'patch' | 'full';
  /** Whether it has a transition. */
  readonly transition: boolean;
  /** Its transition's frames' lengths (ms), in order, with its autoplay and loop; none without a transition. */
  readonly frames?: readonly number[];
  readonly autoplay?: boolean;
  readonly loop?: boolean;
  /** The camera's ease into it (ms; 0: it jumps); none: the step keeps no camera (v5's camera transition). */
  readonly cameraMs?: number;
  /** How the camera eases into it (v5's camera transition's easing, `linear` by default); with `cameraMs`. */
  readonly cameraEasing?: EasingKind;
}

/** A story read and not shown yet: its first scene's files are still being read. */
export interface ComingStory {
  readonly title?: string;
  readonly steps: readonly { readonly key: string; readonly title: string; readonly description: string }[];
  /** The one that shows first. */
  readonly first: number;
  /** Where the document is from (`PluginStateSnapshotManager.Entry.sourceUrl`). */
  readonly sourceUrl?: string;
}

/** What of the step shown is not there: the file, or the part, that could not be read or made, and why. */
export interface MissingOfStep {
  readonly what: string;
  readonly why: string;
}

type Entry = PluginStateSnapshotManager.Entry;

/** A removed step, kept for `snapshot.restore-removed` until `config.snapshot.restoreMs` passes. */
interface Removed {
  readonly entry: Entry;
  readonly index: number;
  readonly at: number;
}

const NoneMissing: readonly MissingOfStep[] = [];

export class SnapshotsModel {
  readonly #steps = new State<readonly SnapshotStep[]>([]);
  readonly #title = new State<string | undefined>(undefined);
  readonly #missing = new State<readonly MissingOfStep[]>(NoneMissing);
  readonly #coming = new State<ComingStory | undefined>(undefined);
  readonly #current = new State<string | undefined>(undefined);
  readonly #asked = new State<string | undefined>(undefined);
  readonly #playing = new State(false);
  readonly #transition = new State(false);
  readonly #time = new State(0);
  readonly #duration = new State(0);
  readonly #loop = new State(false);
  readonly #frameMs = new State(0);
  readonly #autoplay = new State(true);
  /** The frame callbacks, made once (not a closure a frame). */
  readonly #onPlaybackFrame = (t: number) => this.playbackTick(t);
  readonly #onTransitionFrame = (t: number) => this.transitionTick(t);
  readonly #lastRemoved = new State<SnapshotStep | undefined>(undefined);
  #removed: Removed | undefined;
  #cancelFrame: (() => void) | undefined;
  #cancelTransition: (() => void) | undefined;
  #shownAt: number | undefined;
  #transitionStart: number | undefined;
  #transitionFrom = 0;

  readonly steps: ReadonlyState<readonly SnapshotStep[]> = this.#steps.asReadonly;
  /** The story's own name, as the document that brought it says it; none when it does not, or no step is left. */
  readonly title: ReadonlyState<string | undefined> = this.#title.asReadonly;
  /** The story that takes this one's place once its first scene is read: what a page tells meanwhile; none, or it failed. */
  readonly coming: ReadonlyState<ComingStory | undefined> = this.#coming.asReadonly;
  /** What of the step shown could not be read or made, the rest of it there; empty when all is. */
  readonly missing: ReadonlyState<readonly MissingOfStep[]> = this.#missing.asReadonly;
  readonly current: ReadonlyState<string | undefined> = this.#current.asReadonly;
  /**
   * The step asked for, from its asking until its scene is there or it is given up: what a page tells at once, the old
   * scene still standing. None: `current` is what shows.
   */
  readonly asked: ReadonlyState<string | undefined> = this.#asked.asReadonly;
  readonly playing: ReadonlyState<boolean> = this.#playing.asReadonly;
  /** A step's transition is playing. */
  readonly transitionPlaying: ReadonlyState<boolean> = this.#transition.asReadonly;
  /** The current step's transition: where it is (ms; 0 without one). */
  readonly transitionTime: ReadonlyState<number> = this.#time.asReadonly;
  /** The current step's transition: how long (ms; 0: the step has none). */
  readonly transitionDuration: ReadonlyState<number> = this.#duration.asReadonly;
  /** The current step's transition loops (the story's: read only). */
  readonly transitionLoop: ReadonlyState<boolean> = this.#loop.asReadonly;
  /** The current step's transition: its shortest frame (ms; a scrubber's step; 0 without one). */
  readonly transitionFrameMs: ReadonlyState<number> = this.#frameMs.asReadonly;
  /** A step's transition that autoplays plays when the step shows (a viewer turns it off under reduced motion). */
  readonly autoplay: ReadonlyState<boolean> = this.#autoplay.asReadonly;
  readonly lastRemoved: ReadonlyState<SnapshotStep | undefined> = this.#lastRemoved.asReadonly;

  constructor(
    private readonly engine: PluginContext,
    private readonly config: SessionConfig,
    private readonly clock: StructClock,
    private readonly host: SnapshotsHost,
  ) {
    this.#changed = this.#manager.events.changed.subscribe(() => this.#list());
    this.#tooHeavy = this.#manager.events.animationTooHeavy.subscribe(() => this.#standStill());
    this.sync();
  }

  readonly #changed: { unsubscribe(): void };
  readonly #tooHeavy: { unsubscribe(): void };
  #listed = new WeakSet<object>();
  /** What is new in the engine's list, at its end or in a step taken again, told (`SnapshotsHost.listed`). */
  #list() {
    const { entries, current } = this.#manager.state;
    if (!entries.size) {
      this.#listed = new WeakSet();
      this.#title.set(undefined);
      this.#isPartial = false;
      this.host.unlisted?.();
    }
    for (let i = entries.size - 1; i >= 0 && this.#tell(entries.get(i)!.snapshot); i--);
    const now = current && this.#manager.getEntry(current);
    if (now) this.#tell(now.snapshot);
  }
  #tell(snapshot: PluginState.Snapshot): boolean {
    if (this.#listed.has(snapshot)) return false;
    this.#listed.add(snapshot);
    this.host.listed?.(snapshot);
    return true;
  }

  /** What a session that was opened calls its story; none without steps. */
  named(title: string | undefined) {
    if (title?.trim() && this.#manager.state.entries.size) this.#title.set(plainText(title.trim()).text);
  }

  /**
   * A document brought steps, the first of them shown: its name is the story's, unless they were added to a story that has
   * one; then the shown step's on-load commands, as `apply` runs them, once the load is over and not waited for (one that
   * waits for the lane would wait for the load), its sound opened and not played: nobody has pressed anything of the
   * story yet. `isPartial`: a step of it shows without what cannot be read (`missing`).
   */
  brought(title: string | undefined, isAdded: boolean, isPartial = false) {
    this.#isPartial = isPartial;
    if (!isAdded || this.#title.value === undefined)
      this.#title.set(title?.trim() ? plainText(title.trim()).text : undefined);
    const e = this.#manager.current;
    if (e?.key === undefined) return;
    const { key } = e;
    const links = this.#onLoadOf(e.snapshot.onLoadMarkdownCommands, key);
    if (!links.length) return;
    const run = async () => {
      await this.host.idle?.();
      for (const c of links) {
        // (another step, or another story, is there by now)
        if (this.#manager.current?.snapshot !== e.snapshot) return;
        const { src } = c.args;
        if (c.id !== 'audio.play' && c.id !== 'audio.toggle')
          await this.#runLink(c, 'struct.snapshot.on-load-failed', key);
        // (a sound is read beside the others: a server that never answers holds none of them)
        else if (src) void this.#runLink({ id: 'audio.open', args: { src } }, 'struct.snapshot.on-load-failed', key);
      }
    };
    const running = run().finally(() => {
      if (this.#afterLoad === running) this.#afterLoad = undefined;
    });
    this.#afterLoad = running;
  }

  /** The brought step's commands, from the load's end to theirs (settle's). */
  #afterLoad: Promise<void> | undefined;

  /**
   * A step's on-load commands that run: none that shows, plays or stops a step (`snapshot.*`), said in the log. Why: a
   * step that moves on by itself aborts the load that shows it, and two that name each other never end.
   */
  #onLoadOf(commands: Readonly<Record<string, unknown>> | undefined, key: string): LinkCommand[] {
    return readOnLoad(commands, this.host.links()).filter((c) => {
      if (!c.id.startsWith('snapshot.')) return true;
      this.#reportLink('struct.snapshot.on-load-failed', key, c.id, 'a step does not move the story on by itself');
      return false;
    });
  }

  #isPartial = false;

  /** A document's story, read ahead of its scene (`coming`); what it returns says that it comes no more. */
  comes(story: ComingStory): () => void {
    const title = story.title?.trim() ? plainText(story.title.trim()).text : undefined;
    const { steps, first, sourceUrl } = story;
    const told: ComingStory = { ...(title ? { title } : {}), steps, first, ...(sourceUrl ? { sourceUrl } : {}) };
    this.#coming.set(told);
    return () => {
      if (this.#coming.value === told) this.#coming.set(undefined);
    };
  }

  /** Where the text told now is from: what a relative address in it, and in its commands, is against; none known: none. */
  get sourceUrl(): string | undefined {
    if (this.#coming.value) return this.#coming.value.sourceUrl;
    const asked = this.#asked.value;
    const m = this.#manager;
    return (asked === undefined ? m.current : m.state.entries.find((e) => e.key === asked))?.sourceUrl;
  }

  /** Whether `picture` needs no address for it: a data URI, an opened archive's own file. */
  hasPicture(src: string): boolean {
    return !!this.host.hasPicture?.(src);
  }

  /**
   * A picture a description names: its own data URI or an opened archive's own file, else read through the read policy as
   * a file's (`config.markdown.maxImageBytes`, `maxImagePixels`); rejects with why it was not, in words for a reader.
   * With `held`, none (undefined) that is to be read from an address.
   */
  picture(src: string, options: PictureOptions = {}): Promise<DescribedPicture> | undefined {
    return this.host.picture?.(src, options);
  }

  /** The list, its title and the current step as they are now, a removed step let go: puts them back, shows nothing. */
  keep(): PutBack {
    this.#releaseRemoved();
    const list = this.#manager.keep();
    const title = this.#title.value;
    const putBack = () => {
      this.#releaseRemoved();
      list();
      this.#title.set(title);
      this.sync();
    };
    return Object.assign(putBack, { holds: this.#holds() });
  }

  /** The list's steps and their pictures, in bytes, each by its own object. */
  #holds(): ReadonlyMap<object, number> {
    const out = new Map<object, number>();
    for (const e of this.#manager.state.entries.toArray()) {
      const { data, transition } = e.snapshot;
      for (const d of [data, ...(transition?.frames.map((f) => f.data) ?? [])])
        if (d) out.set(d, d.tree.transforms.length * StepBytesPerCell);
      const file = e.image && this.engine.managers.asset.get(e.image)?.file;
      if (file) out.set(file, file.size);
    }
    return out;
  }

  /**
   * What plays stops, and a step or a frame being shown shows nothing more: a step's reads end, and the document is as it
   * was before it (another scene comes). `reads`: only where a step is being shown.
   */
  async still(only?: 'reads') {
    if (only && !this.#showing) return;
    this.stop();
    this.#stilled++;
    this.#giveUp?.abort();
    await this.#showing;
    await this.#manager.dropFrames();
  }
  #stilled = 0;
  #showing: Promise<unknown> | undefined;
  #giveUp: AbortController | undefined;

  /** The step being shown by playback, as settle's source: a test waits for it. */
  readonly settleSource: SettleSource = {
    collect: (out) => {
      if (this.#inFlight) out.push({ kind: 'command', label: 'snapshot step' });
      if (this.#afterLoad) out.push({ kind: 'command', label: "a step's on-load commands" });
    },
  };
  #inFlight: Promise<unknown> | undefined;

  get #manager() {
    return this.engine.managers.snapshot;
  }

  /** The engine's list read again: every entry keyed (`step-<n>` where it has none), the steps and the current one. */
  sync() {
    this.#expireRemoved();
    const m = this.#manager;
    const entries = m.state.entries.toArray();
    const keys = stepKeys(entries);
    entries.forEach((e, i) => {
      if (e.key !== keys[i])
        m.update(e, { key: keys[i], name: e.name, description: e.description, descriptionFormat: e.descriptionFormat });
    });
    const steps = m.state.entries.toArray().map((e) => this.#stepOf(e));
    this.#steps.set(steps);
    this.#current.set(m.current?.key);
    this.#readMissing();
    this.#readTransition();
  }

  /** The cells that failed of themselves while a step shows: what hangs on one only waits. */
  #readMissing() {
    const { cells } = this.engine.state.data;
    let out: MissingOfStep[] | undefined;
    if (this.#manager.current) {
      for (const cell of cells.values()) {
        if (cell.status !== 'error' || cells.get(cell.transform.parent)?.status === 'error') continue;
        const { url } = (cell.transform.params ?? {}) as { url?: string | Asset.Url };
        const at = typeof url === 'string' ? url : url?.url;
        const why = redactText(withoutClass(cell.errorText ?? ''));
        const what =
          (at && locationName(at)) ||
          (cell.obj && redactText(cell.obj.label)) ||
          cell.transform.transformer.definition.display.name;
        (out ??= []).push({ what, why });
      }
    }
    const old = this.#missing.value;
    const isSame =
      old.length === (out?.length ?? 0) && !out?.some((m, i) => m.what !== old[i].what || m.why !== old[i].why);
    if (!isSame) this.#missing.set(out ?? NoneMissing);
  }

  /**
   * A snapshot the engine applied: a step shown on its own path (its keys, a loaded story's first) when it is the current
   * entry's own snapshot; `apply` applies a copy and says it itself; an edit of the list (an add, a move) applies
   * nothing. The reaction to `followEngineApplied`.
   */
  engineApplied(snapshot: PluginState.Snapshot) {
    // (a step that shows nothing changes no data: no other event says that the list has it)
    if (this.#manager.current?.snapshot === snapshot) this.sync();
    const e = this.#manager.current;
    if (e?.key !== undefined && e.snapshot === snapshot) this.host.applied?.(e.key);
  }

  /** The current step's transition as the engine's list holds it: its length, loop and time. */
  #readTransition() {
    const e = this.#manager.current;
    this.#duration.set(e ? (PluginState.getStateTransitionDuration(e.snapshot) ?? 0) : 0);
    this.#loop.set(!!e?.snapshot.transition?.loop);
    this.#frameMs.set(e?.snapshot.transition ? PluginState.getMinFrameDuration(e.snapshot) : 0);
    this.#time.set(this.#duration.value > 0 ? (this.#manager.state.currentAnimationTimeMs ?? 0) : 0);
  }

  #stepOf(e: Entry): SnapshotStep {
    const meta = stepMeta(e);
    return {
      key: e.key!,
      id: e.snapshot.id,
      title: e.name ?? '',
      description: e.description ?? '',
      ...(e.snapshot.durationInMs !== undefined ? { durationMs: e.snapshot.durationInMs } : {}),
      image: !!e.image,
      include: meta.include,
      form: meta.form ?? this.config.session.stepForm,
      transition: !!e.snapshot.transition,
      ...(e.snapshot.transition
        ? {
            frames: e.snapshot.transition.frames.map((f) => f.durationInMs),
            autoplay: !!e.snapshot.transition.autoplay,
            loop: !!e.snapshot.transition.loop,
          }
        : {}),
      // a duration missing (`instant`, an older session's `animate` without one) is the engine's camera reset's
      ...(e.snapshot.camera
        ? {
            cameraMs:
              (e.snapshot.camera.transitionStyle === 'animate'
                ? e.snapshot.camera.transitionDurationInMs
                : undefined) ?? DefaultCameraMs,
            cameraEasing: e.snapshot.camera.transitionEasing ?? 'linear',
          }
        : {}),
    };
  }

  /** A step's picture (its image asset's file: a session's or a story's), none without one. */
  image(key: string): Blob | undefined {
    const e = this.#manager.state.entries.find((x) => x.key === key);
    return e?.image ? this.engine.managers.asset.get(e.image)?.file : undefined;
  }

  /** Where the step's camera is (position and target), none for a step that keeps no camera. */
  cameraOf(key: string): { readonly position: readonly number[]; readonly target: readonly number[] } | undefined {
    const c = this.entry(key).snapshot.camera?.current;
    return c ? { position: c.position, target: c.target } : undefined;
  }

  entry(key: string): Entry {
    const e = this.#manager.state.entries.find((x) => x.key === key);
    if (!e) throw codedError('struct.snapshot.not-found', `No step "${key}"`, undefined, undefined, { key });
    return e;
  }

  /** What is kept beside a step taken now. */
  #meta(include: readonly SessionLevel[]): StepMeta {
    const numbers = include.includes('data') ? this.host.numbers?.() : undefined;
    return { include, ...(numbers && Object.keys(numbers).length ? { numbers } : {}) };
  }

  #snapshot(include: readonly SessionLevel[]): PluginState.Snapshot {
    const scene = include.includes('scene');
    const snapshot = this.engine.state.getSnapshot({
      durationInMs: undefined,
      data: include.includes('data'),
      behavior: include.includes('behaviors'),
      componentManager: scene,
      // the look travels as the canvas feature's custom state (through the look model); the device never
      canvas3d: false,
      canvas3dContext: false,
      interactivity: scene,
      // a camera only where a view is attached (headless, a step has none)
      camera: include.includes('camera') && !!this.engine.canvas3d,
      animation: false,
      structureSelection: false,
      image: false,
    });
    // a step keeps the document only: transient cells (a drawing, its behaviors) are not in it (plugin › Engine ›
    // Transient cells)
    const strip = <S extends { tree: { transforms: { ref: string; parent: string; tags?: string[] }[] } } | undefined>(
      s: S,
      cells: ReturnType<typeof transientCells>,
    ): S => {
      if (!s || !cells) return s;
      const transforms = cells.withoutTransientSerialized(s.tree.transforms);
      return transforms === s.tree.transforms ? s : ({ ...s, tree: { ...s.tree, transforms } } as S);
    };
    const data = strip(snapshot.data, transientCells(this.engine.state.data));
    const behaviour = strip(snapshot.behaviour, transientCells(this.engine.state.behaviors));
    if (data === snapshot.data && behaviour === snapshot.behaviour) return snapshot;
    return { ...snapshot, data, behaviour };
  }

  /**
   * A new key from a title: an id, unique in the list and never the restorable removed step's (its restore would
   * repeat it).
   */
  #newKey(title: string | undefined): string {
    this.#expireRemoved();
    const used = new Set(this.#manager.state.entries.toArray().map((e) => e.key));
    if (this.#removed?.entry.key) used.add(this.#removed.entry.key);
    const slug =
      (title ?? '')
        .toLowerCase()
        .replace(/[^\p{L}\p{N}]+/gu, '-')
        .replace(/^-+|-+$/g, '') || 'step';
    let key = slug;
    for (let n = 2; used.has(key); n++) key = `${slug}-${n}`;
    return key;
  }

  /**
   * A step's picture (v5's `image`): a PNG data URL (none removes it); its file is the step's asset, the one it had
   * deleted. A story's picture is the person's view at the step: the caller makes it (the viewer's Add).
   */
  setImage(key: string, image: string | undefined) {
    const e = this.entry(key);
    let asset: Asset | undefined;
    if (image) {
      const bin = atob(image.slice(image.indexOf(',') + 1));
      const bytes = Uint8Array.from(bin, (c) => c.charCodeAt(0));
      asset = { kind: 'file', id: UUID.create22(), name: `${key}-image.png` };
      this.engine.managers.asset.set(asset, new File([bytes as BlobPart], asset.name, { type: 'image/png' }));
    }
    if (e.image) this.engine.managers.asset.delete(e.image);
    (e as { image?: Asset }).image = asset;
    this.sync();
  }

  add(o: { title?: string; description?: string; include?: readonly SessionLevel[]; image?: string }): string {
    const include = o.include ?? this.config.snapshot.include;
    const key = this.#newKey(o.title);
    // (a step beside a story's own is of the story: its text names the same files)
    const sourceUrl = this.#manager.current?.sourceUrl;
    this.#manager.add({
      timestamp: Date.now(),
      snapshot: this.#snapshot(include),
      key,
      ...(o.title ? { name: o.title } : {}),
      ...(o.description ? { description: o.description } : {}),
      ...(sourceUrl ? { sourceUrl } : {}),
      _transientData: { step: this.#meta(include) },
    });
    if (o.image) this.setImage(key, o.image);
    this.sync();
    return key;
  }

  retake(key: string) {
    const e = this.entry(key);
    const meta = stepMeta(e);
    const snapshot = this.#snapshot(meta.include);
    snapshot.durationInMs = e.snapshot.durationInMs;
    if (e.snapshot.transition) snapshot.transition = e.snapshot.transition;
    this.#manager.replace(e.snapshot.id, snapshot, {
      key: e.key,
      name: e.name,
      description: e.description,
      descriptionFormat: e.descriptionFormat,
    });
    const made = this.#manager.getEntry(snapshot.id);
    if (made) made._transientData = { step: this.#meta(meta.include) };
    this.sync();
  }

  remove(key: string) {
    const e = this.entry(key);
    const index = this.#manager.getIndex(e);
    // the step removed before is no longer restorable: its picture goes
    this.#releaseRemoved();
    // the picture stays with the removal: Restore brings it back (the engine's remove would delete its asset)
    this.#removed = { entry: e, index, at: this.clock.now() };
    const image = e.image;
    if (image) (e as { image?: unknown }).image = undefined;
    this.#manager.remove(e.snapshot.id);
    if (image) (e as { image?: unknown }).image = image;
    this.#lastRemoved.set(this.#stepOf(e));
    this.sync();
  }

  restoreRemoved(): boolean {
    this.#expireRemoved();
    const r = this.#removed;
    if (!r) return false;
    this.#removed = undefined;
    this.#lastRemoved.set(undefined);
    const current = this.#manager.state.current;
    this.#manager.add(r.entry);
    this.#moveTo(r.entry.key!, r.index);
    this.#keepCurrent(current);
    this.sync();
    return true;
  }

  /**
   * The removed step is let go (a newer removal, its restore time passed, a clear, dispose): its picture's asset is
   * deleted, as the engine's remove would have (the step is no longer anyone's).
   */
  #releaseRemoved() {
    const r = this.#removed;
    if (!r) return;
    this.#removed = undefined;
    this.#lastRemoved.set(undefined);
    if (r.entry.image) this.engine.managers.asset.delete(r.entry.image);
  }

  /** The removed step past `config.snapshot.restoreMs` is let go (read at each change of the list and at a restore). */
  #expireRemoved() {
    const r = this.#removed;
    if (r && this.clock.now() - r.at > this.config.snapshot.restoreMs) this.#releaseRemoved();
  }

  #keepCurrent(id: string | undefined) {
    if (id && this.#manager.getEntry(id)) this.#manager.setCurrent(id);
    else this.#manager.clearCurrent();
  }

  #moveTo(key: string, to: number) {
    const e = this.entry(key);
    const n = this.#manager.state.entries.size;
    const target = Math.max(0, Math.min(n - 1, to));
    // the engine swaps a step with its neighbor: as many swaps as places, never across an end
    for (let at = this.#manager.getIndex(e); at !== target; at += at < target ? 1 : -1)
      this.#manager.move(e.snapshot.id, at < target ? 1 : -1);
  }

  move(key: string, to: number): boolean {
    const e = this.entry(key);
    if (this.#manager.getIndex(e) === to) return false;
    const current = this.#manager.state.current;
    this.#moveTo(key, to);
    this.#keepCurrent(current);
    this.sync();
    return true;
  }

  #update(e: Entry, o: { key?: string; name?: string; description?: string }) {
    const meta = e._transientData;
    this.#manager.update(e, {
      key: o.key ?? e.key,
      name: o.name ?? e.name,
      description: o.description ?? e.description,
      descriptionFormat: e.descriptionFormat,
    });
    const made = this.#manager.getEntry(e.snapshot.id);
    if (made) made._transientData = meta;
  }

  rename(key: string, title: string) {
    this.#update(this.entry(key), { name: title });
    this.sync();
  }

  /** A key renamed with its links: every `#old` (and `apply-snapshot=old`) in the story's descriptions, in one edit. */
  setKey(key: string, to: string) {
    const e = this.entry(key);
    if (refToId(to) !== to || to.startsWith('r_'))
      throw codedError(
        'struct.snapshot.invalid-key',
        `"${to}" is not a key: letters, digits, _, ., + or -`,
        undefined,
        undefined,
        { key: to },
      );
    if (to !== key && this.#manager.state.entries.find((x) => x.key === to))
      throw codedError('struct.snapshot.key-taken', `A step "${to}" is there already`, undefined, undefined, {
        key: to,
      });
    const esc = key.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');
    const link = new RegExp(`(\\]\\(#|apply-snapshot=)${esc}(?=[)&\\s])`, 'g');
    for (const x of this.#manager.state.entries.toArray()) {
      const description = x.description?.replace(link, `$1${to}`);
      if (x === e) this.#update(x, { key: to, ...(description !== undefined ? { description } : {}) });
      else if (description !== x.description) this.#update(x, { description: description! });
    }
    this.sync();
  }

  setDescription(key: string, description: string) {
    this.#update(this.entry(key), { description });
    this.sync();
  }

  /** A step's duration (`null`: the list's), or the list's delay without a key. */
  setDuration(key: string | undefined, ms: number | null) {
    if (key === undefined) {
      // the engine's list has no setter for its delay yet: its state written as the manager does
      (this.#manager as unknown as { updateState(s: object): void }).updateState({
        nextSnapshotDelayInMs: ms ?? this.config.snapshot.playDelayMs,
      });
    } else this.entry(key).snapshot.durationInMs = ms ?? undefined;
    this.sync();
  }

  /**
   * How long the camera eases into a step (v5's camera transition, always `animate` with its duration: 0 jumps; the
   * engine's `instant` passes no duration and falls back to its camera reset's, 250 ms); a step without a camera has
   * none to ease. Saved, not undone, as the other edits.
   */
  setCameraTransition(key: string, ms: number, easing?: EasingKind) {
    const e = this.entry(key);
    const camera = e.snapshot.camera;
    if (!camera) return false;
    // a new snapshot object, as `setTransition`; the easing kept unless given (v5's, the engine applies it)
    e.snapshot = {
      ...e.snapshot,
      camera: {
        ...camera,
        transitionStyle: 'animate',
        transitionDurationInMs: ms,
        ...(easing ? { transitionEasing: easing } : {}),
      },
    };
    this.sync();
    return true;
  }

  setTransition(key: string, transition: PluginState.StateTransition | null) {
    const e = this.entry(key);
    // a new snapshot object: the engine memoizes a transition's length by it
    e.snapshot = { ...e.snapshot, transition: transition ?? undefined };
    this.#tell(e.snapshot);
    this.sync();
  }

  /**
   * v5's transition of a step edited: its autoplay, its loop, each frame's length (`durations`, one per frame) or a
   * frame removed (the last one takes the transition away). Whether it changed.
   */
  editTransition(
    key: string,
    patch: { autoplay?: boolean; loop?: boolean; durations?: readonly number[]; remove?: number },
  ): boolean {
    const t = this.entry(key).snapshot.transition;
    if (!t)
      throw codedError('struct.snapshot.no-transition', `"${key}" has no transition`, undefined, undefined, { key });
    let frames = t.frames;
    if (patch.durations) {
      if (patch.durations.length !== frames.length)
        throw codedError(
          'struct.snapshot.bad-frames',
          `"${key}" has ${frames.length} frames, not ${patch.durations.length}`,
        );
      if (frames.some((f, i) => f.durationInMs !== patch.durations![i]))
        frames = frames.map((f, i) =>
          f.durationInMs === patch.durations![i] ? f : { ...f, durationInMs: patch.durations![i] },
        );
    }
    if (patch.remove !== undefined) {
      if (!Number.isInteger(patch.remove) || patch.remove < 0 || patch.remove >= frames.length)
        throw codedError('struct.snapshot.bad-frames', `"${key}" has no frame ${patch.remove}`);
      frames = frames.filter((_, i) => i !== patch.remove);
    }
    const next = frames.length
      ? { ...t, frames, autoplay: patch.autoplay ?? t.autoplay, loop: patch.loop ?? t.loop }
      : null;
    if (next && next.frames === t.frames && next.autoplay === t.autoplay && next.loop === t.loop) return false;
    this.setTransition(key, next);
    return true;
  }

  /**
   * A frame of a step's transition taken from the scene as it is now (v5's transition frames: a state of the data, the
   * camera where a view is attached), `durationMs` long; the step's first frame makes its transition.
   */
  addFrame(key: string, durationMs: number) {
    const e = this.entry(key);
    const t = e.snapshot.transition;
    const camera = this.engine.canvas3d
      ? { current: this.engine.canvas3d.camera.getSnapshot(), transitionStyle: 'instant' as const }
      : undefined;
    if ((t?.frames.length ?? 0) >= MaxTransitionFrames)
      throw codedError(
        'struct.snapshot.bad-frames',
        `A transition has at most ${MaxTransitionFrames} frames: "${key}" has them`,
      );
    // a frame is the document: transient cells (a drawing, a played animation's) are not in it, as in a step's
    const data = this.engine.state.data.getSnapshot();
    const cells = transientCells(this.engine.state.data);
    const stored = cells
      ? { ...data, tree: { ...data.tree, transforms: cells.withoutTransientSerialized(data.tree.transforms) } }
      : data;
    const frame = { durationInMs: durationMs, data: stored, ...(camera ? { camera } : {}) };
    this.setTransition(key, {
      autoplay: t?.autoplay ?? false,
      loop: t?.loop ?? false,
      frames: [...(t?.frames ?? []), frame],
    });
  }

  clear() {
    this.stop();
    this.#releaseRemoved();
    this.#manager.clear();
    this.sync();
  }

  /**
   * Shows a step (viewing: the current step is the view's, never an undo step). Its on-load commands are read through
   * the link table and run as `link` (only safe ones; the engine's `tryExecute` never runs); they are returned, each
   * that failed said in the log. None (undefined): given up while it was read (`still`), the scene and the current step
   * as before.
   */
  async apply(key: string): Promise<LinkCommand[] | undefined> {
    const e = this.entry(key);
    const asking = ++this.#askings;
    this.#asked.set(key);
    // (one asked for after it is told now)
    const isThere = () => asking === this.#askings && this.#asked.set(undefined);
    try {
      return await this.#apply(key, e, isThere);
    } finally {
      isThere();
    }
  }
  #askings = 0;

  async #apply(key: string, e: Entry, isThere: () => void): Promise<LinkCommand[] | undefined> {
    const { current } = this.#manager.state;
    const stilled = this.#stilled;
    this.#stopTransition();
    this.#manager.setCurrent(e.snapshot.id);
    const { onLoadMarkdownCommands, transition, ...rest } = e.snapshot;
    // an autoplaying transition plays on the clock (`transitionTick`), never on the engine's own timers
    const snapshot = transition ? { ...rest, transition: { ...transition, autoplay: false } } : rest;
    // transient cells (a drawing, plugin › Engine › Transient cells): the step's dropped, the live behaviors kept, the
    // drawing drawn again after
    await this.host.applying?.(!!(snapshot.camera?.current || snapshot.camera?.focus));
    const givenUp = () => {
      this.#keepCurrent(current);
      this.sync();
      return undefined;
    };
    if (stilled !== this.#stilled) return givenUp();
    const { data, behaviors } = this.engine.state;
    const keep = transientCells(behaviors);
    const own = snapshot.behaviour;
    const applied =
      keep && own
        ? {
            ...snapshot,
            behaviour: {
              ...own,
              tree: { ...own.tree, transforms: keep.keepLive(own.tree.transforms, behaviors.tree) },
            },
          }
        : snapshot;
    const giveUp = (this.#giveUp = new AbortController());
    const { signal } = giveUp;
    const { numbers } = stepMeta(e);
    // (a view saved here has numbers, a document's step has none)
    const options = { keepErrors: this.#isPartial, isPublished: !numbers, signal };
    const work = () => this.engine.state.setSnapshot(applied as PluginState.Snapshot, options);
    const came = numbers && this.host.bringBack?.(numbers);
    const showing = (this.host.showing?.(signal, work) ?? work()).catch((e: unknown) => {
      if (!signal.aborted) throw e;
      givenUp();
    });
    const shown = showing.catch(() => {});
    this.#showing = shown;
    try {
      await showing;
    } finally {
      came?.();
      if (this.#showing === shown) this.#showing = undefined;
    }
    // the scene is another's, or about to be: neither its animation nor its links run there
    if (stilled !== this.#stilled) return undefined;
    transientCells(data)?.restored?.();
    this.#shownAt = undefined;
    this.sync();
    isThere();
    if (transition?.autoplay && this.#autoplay.value && this.#duration.value > 0) this.#startTransition(0);
    // before its on-load commands: what reacts to a step (stopping audio) runs before the step's own links
    this.host.applied?.(key);
    const links = this.#onLoadOf(onLoadMarkdownCommands, key);
    for (const c of links) await this.#runLink(c, 'struct.snapshot.on-load-failed', key);
    return links;
  }

  /**
   * A visual's link commands (an engine action's arguments) read through the link table and run as `link` (only safe
   * ones), each that failed said in the log; returns them.
   */
  async runLinks(
    commands: Readonly<Record<string, unknown>> | undefined,
    code: 'struct.snapshot.on-load-failed' | 'struct.snapshot.link-failed',
    key: string,
  ) {
    const links = readOnLoad(commands, this.host.links());
    for (const c of links) await this.#runLink(c, code, key);
    return links;
  }

  async #runLink(c: LinkCommand, code: 'struct.snapshot.on-load-failed' | 'struct.snapshot.link-failed', key: string) {
    const r = await this.host.runLink(placeRefs(c, (name) => this.placesOf(name)));
    if (!r.ok) this.#reportLink(code, key, c.id, r.message ?? '');
  }
  #reportLink(code: Parameters<SnapshotsModel['runLinks']>[1], key: string, id: string, message: string) {
    this.host.report({ code, severity: 'warning', message: codeMessage(code, { key, id, message }), source: key });
  }

  /**
   * The scene's nodes that a link's ref names: a node by its own id, else by the name a MolViewSpec file gives a node of
   * its own (the engine keeps it as a tag). What is drawn of a component is that component's: a target names atoms.
   */
  placesOf(name: string): string[] {
    const isPlace = (ref: string) => this.host.isPlace?.(ref) === true;
    if (isPlace(name)) return [name];
    const { cells } = this.engine.state.data;
    const tag = `mvs-ref:${name}`;
    const out = new Set<string>();
    for (const cell of cells.values()) {
      if (!cell.transform.tags?.includes(tag)) continue;
      let at = cell.transform.ref;
      while (!isPlace(at)) {
        const parent = cells.get(at)?.transform.parent;
        if (parent === undefined || parent === at) break;
        at = parent;
      }
      if (isPlace(at)) out.add(at);
    }
    return [...out];
  }

  /** Whether a transition that autoplays plays when its step shows (off: it waits for its play). */
  setAutoplay(on: boolean) {
    this.#autoplay.set(on);
  }

  /**
   * A transition the engine started on its own timers (a snapshot it applied, outside `apply`, that autoplays): the
   * story takes it over, so every transition is the model's (time, stop, seek): the engine's stopped, the current
   * step's played on the clock from the start (unless autoplay is off). The reaction to `adoptEngineTransitions`.
   */
  adoptEngineTransition() {
    const animation = this.engine.managers.animation;
    if (!animation.isAnimatingStateTransition) return;
    void animation.stop();
    this.sync();
    if (this.#autoplay.value && this.#duration.value > 0 && !this.#transition.value) this.#startTransition(0);
  }

  /** The step after (or before) the current one, wrapping as the engine's list does. */
  neighbor(dir: 1 | -1): string | undefined {
    const id = this.#manager.getNextId(this.#manager.state.current, dir);
    return id ? this.#manager.getEntry(id)?.key : undefined;
  }

  async play(o: { restart?: boolean; delayMs?: number } = {}) {
    if (this.#playing.value && !o.restart) return false;
    this.stop();
    if (!this.#manager.state.entries.size) return false;
    if (o.restart || !this.#manager.current) await this.apply(this.#steps.value[0].key);
    this.#playing.set(true);
    this.#playDelay = o.delayMs;
    this.#shownAt = undefined;
    this.#cancelFrame = this.clock.requestFrame(this.#onPlaybackFrame);
    return true;
  }

  #playDelay: number | undefined;

  /** The playback's reaction: a clock frame (trigger) moves to the next step once the current one has shown (effect). */
  playbackTick(time: number) {
    this.#cancelFrame = undefined;
    if (!this.#playing.value) return;
    // the next step is still being shown: frames wait for it (never two steps applied at once)
    if (this.#inFlight) {
      this.#cancelFrame = this.clock.requestFrame(this.#onPlaybackFrame);
      return;
    }
    this.#shownAt ??= time;
    const current = this.#manager.current;
    const duration = current?.snapshot.durationInMs ?? this.#playDelay ?? this.#manager.state.nextSnapshotDelayInMs;
    if (time - this.#shownAt >= duration) {
      const next = this.neighbor(1);
      this.#shownAt = time;
      if (!next || next === current?.key) {
        this.stop();
        return;
      }
      // a step that fails to show stops playback, said once; settle waits for the step in flight
      const replaced = this.host.replaces?.();
      const shown = this.apply(next).then(
        () => {
          replaced?.();
          this.#shownAt = time;
        },
        (e: unknown) => {
          this.stop();
          this.host.report({
            code: 'struct.snapshot.apply-failed',
            severity: 'error',
            message: `The step "${next}" could not be shown: ${e instanceof Error ? e.message : String(e)}`,
            source: next,
          });
        },
      );
      const flight: Promise<void> = shown.finally(() => {
        if (this.#inFlight === flight) this.#inFlight = undefined;
      });
      this.#inFlight = flight;
    }
    this.#cancelFrame = this.clock.requestFrame(this.#onPlaybackFrame);
  }

  /**
   * Plays the current step's (or `key`'s) transition, frame by frame on the clock, from `fromMs` (default the start;
   * at or past the end of one that does not loop, the start: a replay). Stops the story's playback (the person took
   * over).
   */
  async playTransition(key?: string, fromMs = 0): Promise<boolean> {
    const e = key ? this.entry(key) : this.#manager.current;
    if (!e?.snapshot.transition) return false;
    this.stop();
    if (this.#manager.state.current !== e.snapshot.id) await this.apply(e.key!);
    this.#stopTransition();
    const from = Math.max(0, fromMs) || 0;
    this.#startTransition(!this.#loop.value && from >= this.#duration.value ? 0 : from);
    return true;
  }

  #startTransition(fromMs: number) {
    this.#cancelTransition?.();
    this.#transition.set(true);
    this.#transitionStart = undefined;
    this.#transitionFrom = fromMs;
    this.engine.queryWork.playing();
    this.#cancelTransition = this.clock.requestFrame(this.#onTransitionFrame);
  }

  /** The frames ask and compare more than a page has time for (Security › Bounds): the transition stops where it is. */
  #standStill() {
    if (!this.#transition.value) return;
    this.#stopTransition();
    const code = 'struct.snapshot.too-heavy';
    const key = this.#manager.current?.key ?? '';
    this.host.report({ code, severity: 'warning', message: codeMessage(code, { key }), source: key });
  }

  #stopTransition() {
    this.#cancelTransition?.();
    this.#cancelTransition = undefined;
    this.#transition.set(false);
  }

  /** The transition's reaction: a clock frame (trigger) shows the frame its time falls in (effect), then ends. */
  transitionTick(time: number) {
    this.#cancelTransition = undefined;
    if (!this.#transition.value) return;
    this.#transitionStart ??= time;
    const e = this.#manager.current;
    const total = this.#duration.value;
    const elapsed = this.#transitionFrom + time - this.#transitionStart;
    const loop = this.#loop.value;
    this.#show(loop && total > 0 ? elapsed % total : Math.min(elapsed, total));
    if (!e || (!loop && elapsed >= total)) {
      this.#transition.set(false);
      return;
    }
    this.#cancelTransition = this.clock.requestFrame(this.#onTransitionFrame);
  }

  #show(timeMs: number) {
    this.#manager.setSnapshotAnimationFrame(timeMs, true);
    this.#time.set(this.#duration.value > 0 ? (this.#manager.state.currentAnimationTimeMs ?? 0) : 0);
  }

  /** The current step's transition shown at `timeMs`, held to its length; what plays stops (a scrub took over). */
  seek(timeMs: number) {
    this.stop();
    const total = this.#duration.value;
    this.#show(Math.min(Math.max(0, timeMs) || 0, total > 0 ? total : Number.POSITIVE_INFINITY));
  }

  stop(): boolean {
    const engine = this.engine.managers.animation;
    // one the engine started that is not adopted yet (it is, at once: belt and braces for `snapshot.stop`)
    const theirs = engine.isAnimating && engine.isAnimatingStateTransition;
    if (theirs) void engine.stop();
    const was = this.#playing.value || this.#transition.value || theirs;
    this.#cancelFrame?.();
    this.#cancelFrame = undefined;
    this.#playing.set(false);
    this.#stopTransition();
    return was;
  }

  dispose() {
    this.stop();
    this.#changed.unsubscribe();
    this.#tooHeavy.unsubscribe();
    this.#releaseRemoved();
  }
}
