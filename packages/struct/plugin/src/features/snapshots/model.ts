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
import type { PluginContext } from '@molstar/plugin/context';
import { PluginState } from '@molstar/plugin/state';
import type { Asset } from '@molstar/core/util/assets';
import { UUID } from '@molstar/core/util/uuid';
import type { EasingKind } from '@molstar/core/math/easing';
import type { PluginStateSnapshotManager } from '@molstar/plugin/state/manager/snapshots';
import type { StructClock } from '../../engine/ports.js';
import { codeMessage } from '../../reporting/codes.js';
import { codedError } from '../../reporting/errors.js';
import { stepKeys, stepMeta } from '../../session/meta.js';
import { refToId } from '../../session/ref-id.js';
import type { SessionConfig, SessionLevel } from '../../session/types.js';
import type { SettleSource } from '../../engine/settle.js';
import type { StructIssue } from '../../reporting/log.js';
import { type LinkCommand, type LinkContext, readOnLoad } from './links.js';

/** What the story reaches of the plugin: the link context, a link's run (origin `link`), the log, its occurrences. */
export interface SnapshotsHost {
  links(): LinkContext;
  runLink(command: LinkCommand): Promise<{ readonly ok: boolean; readonly message?: string }>;
  report(issue: StructIssue): void;
  /** A step shown, once whichever path showed it (`apply`, or the engine's own): the `snapshot` occurrence. */
  applied?(key: string): void;
}

/** The most frames a step's transition holds (`snapshot.add-frame` refuses past it). */
export const MaxTransitionFrames = 100;

/** The engine's camera reset duration (ms; Canvas3D's `cameraResetDurationMs`): a step's camera ease without its own. */
export const DefaultCameraMs = 250;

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

type Entry = PluginStateSnapshotManager.Entry;

/** A removed step, kept for `snapshot.restore-removed` until `config.snapshot.restoreMs` passes. */
interface Removed {
  readonly entry: Entry;
  readonly index: number;
  readonly at: number;
}

export class SnapshotsModel {
  readonly #steps = new State<readonly SnapshotStep[]>([]);
  readonly #current = new State<string | undefined>(undefined);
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
  readonly current: ReadonlyState<string | undefined> = this.#current.asReadonly;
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
    this.sync();
  }

  /** The step being shown by playback, as settle's source: a test waits for it. */
  readonly settleSource: SettleSource = {
    collect: (out) => {
      if (this.#inFlight) out.push({ kind: 'command', label: 'snapshot step' });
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
    this.#readTransition();
  }

  /**
   * A snapshot the engine applied: a step shown on its own path (its keys, a loaded story's first) when it is the current
   * entry's own snapshot; `apply` applies a copy and says it itself; an edit of the list (an add, a move) applies
   * nothing. The reaction to `followEngineApplied`.
   */
  engineApplied(snapshot: PluginState.Snapshot) {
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
    this.#manager.add({
      timestamp: Date.now(),
      snapshot: this.#snapshot(include),
      key,
      ...(o.title ? { name: o.title } : {}),
      ...(o.description ? { description: o.description } : {}),
      _transientData: { step: { include } },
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
    if (made) made._transientData = { step: meta };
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
    if (to !== key && this.#manager.state.entries.some((x) => x.key === to))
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
   * that failed said in the log.
   */
  async apply(key: string): Promise<LinkCommand[]> {
    const e = this.entry(key);
    this.#stopTransition();
    this.#manager.setCurrent(e.snapshot.id);
    const { onLoadMarkdownCommands, transition, ...rest } = e.snapshot;
    // an autoplaying transition plays on the clock (`transitionTick`), never on the engine's own timers
    const snapshot = transition ? { ...rest, transition: { ...transition, autoplay: false } } : rest;
    // transient cells (a drawing, plugin › Engine › Transient cells): the step's dropped, the live behaviors kept, the
    // drawing drawn again after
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
    await this.engine.state.setSnapshot(applied as PluginState.Snapshot);
    transientCells(data)?.restored?.();
    this.#shownAt = undefined;
    this.sync();
    if (transition?.autoplay && this.#autoplay.value && this.#duration.value > 0) this.#startTransition(0);
    // before its on-load commands: what reacts to a step (stopping audio) runs before the step's own links
    this.host.applied?.(key);
    return this.runLinks(onLoadMarkdownCommands, 'struct.snapshot.on-load-failed', key);
  }

  /**
   * Link commands (an engine action's arguments, as a step's on-load or a visual's) read through the link table and
   * run as `link` (only safe ones), each that failed said in the log; returns them.
   */
  async runLinks(
    commands: Readonly<Record<string, unknown>> | undefined,
    code: 'struct.snapshot.on-load-failed' | 'struct.snapshot.link-failed',
    key: string,
  ) {
    const links = readOnLoad(commands, this.host.links());
    for (const c of links) {
      const r = await this.host.runLink(c);
      if (!r.ok)
        this.host.report({
          code,
          severity: 'warning',
          message: codeMessage(code, { key, id: c.id, message: r.message ?? '' }),
          source: key,
        });
    }
    return links;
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
      const shown = this.apply(next).then(
        () => {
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
    this.#cancelTransition = this.clock.requestFrame(this.#onTransitionFrame);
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
    this.#releaseRemoved();
  }
}
