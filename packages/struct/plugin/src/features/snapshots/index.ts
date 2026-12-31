/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The `snapshots` feature (plugin › Session › Snapshots): `plugin.models.snapshots` and the `snapshot.*` commands. The
// list's edits (add, retake, remove, restore, move, rename, key, description, duration, transition, clear) are saved,
// not undone; apply, next, previous, play, stop, seek and a transition are viewing. Each is a `view` run. The story's
// keys are its commands' own (`shortcut`, scope `canvas`: plugin › Keys): ← → a step, Space play or pause, `,` `.` the
// animation a frame; the keys behavior's table changes them as every key.

import { EasingParamDefinition, type EasingKind } from '@molstar/core/math/easing';
import { derive } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginState } from '@molstar/engine/state';
import type { Cmd, NoArgs } from '../../commands/table.js';
import type { BehaviorParams, GestureLink, StructBehavior } from '../../behaviors/types.js';
import type { StructCommand } from '../../commands/types.js';
import { heldLocation } from '../../load/described.js';
import { isSceneEdit } from '../../models/overlay.js';
import { optional, Unchanged } from '../../models/scene-edit.js';
import { SessionLevels, type SessionLevel } from '../../session/types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { stepImages } from '../../security/canvas-owner.js';
import { cameraMoves } from '../camera/moves.js';
import { securityPartOf } from '../security/index.js';
import type { LinkCommand } from './links.js';
import { GivenUp, SnapshotsModel } from './model.js';

export { type LinkCommand, type LinkContext, type LinkReading, parseLinkArgs, readLink, readOnLoad } from './links.js';
export { SnapshotsModel, type SnapshotStep } from './model.js';

/** `plugin.events.snapshot`: a step shown (plugin › Behaviors › Events), once whichever path showed it. */
export interface SnapshotEvent {
  readonly kind: 'applied';
  readonly key: string;
}

declare module '../../behaviors/types.js' {
  interface StructEventTable {
    readonly snapshot: SnapshotEvent;
  }
}

declare module '../../commands/types.js' {
  interface StructModels {
    /** The story's steps (plugin › Session › Snapshots). */
    readonly snapshots: SnapshotsModel;
  }
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /** `image`: a PNG data URL of at most 1,000,000 bytes, the step's picture (v5's image). */
    'snapshot.add': Cmd<
      { title?: string; description?: string; include?: readonly SessionLevel[]; image?: string },
      { key: string }
    >;
    /** A step's picture (a PNG data URL; empty removes it): what the viewer captures a moment after Add and Retake. */
    'snapshot.set-image': Cmd<{ key: string; image: string }>;
    'snapshot.retake': Cmd<{ key: string }>;
    'snapshot.remove': Cmd<{ key: string }>;
    'snapshot.restore-removed': Cmd<NoArgs>;
    'snapshot.move': Cmd<{ key: string; to: number }>;
    'snapshot.rename': Cmd<{ key: string; title: string }>;
    /** The `#key` links in other descriptions renamed with it. */
    'snapshot.set-key': Cmd<{ key: string; to: string }>;
    'snapshot.set-description': Cmd<{ key: string; description: string }>;
    /** No `key`: the list's delay; `ms: null` returns a step to it. */
    'snapshot.set-duration': Cmd<{ key?: string; ms: number | null }>;
    'snapshot.set-transition': Cmd<{ key: string; transition: object | null }>;
    /**
     * v5's transition of a step edited: `autoplay`, `loop`, each frame's length (`durations`: one per frame, ms) or a
     * frame removed (`remove`, its index; the last takes the transition away).
     */
    'snapshot.edit-transition': Cmd<{
      key: string;
      autoplay?: boolean;
      loop?: boolean;
      durations?: readonly number[];
      remove?: number;
    }>;
    /** The scene as it is now becomes a frame of the step's transition (`durationMs` long, default 1000). */
    'snapshot.add-frame': Cmd<{ key: string; durationMs?: number }>;
    /** How long and how the camera eases into a step (ms, 0: it jumps; v5's camera transition and its easing). */
    'snapshot.set-camera-transition': Cmd<{ key: string; ms: number; easing?: EasingKind }>;
    'snapshot.clear': Cmd<{ confirm?: boolean }>;
    /** Its on-load commands, read through the link table, for the host to run as `link`. */
    'snapshot.apply': Cmd<{ key: string }, { onLoad: readonly LinkCommand[] }>;
    'snapshot.next': Cmd<NoArgs, { onLoad: readonly LinkCommand[] }>;
    'snapshot.previous': Cmd<NoArgs, { onLoad: readonly LinkCommand[] }>;
    'snapshot.play': Cmd<{ restart?: boolean; delayMs?: number }>;
    'snapshot.stop': Cmd<NoArgs>;
    /** What plays stops; else the story plays, or a one-step story's animation from where it is (Space). */
    'snapshot.toggle-play': Cmd<NoArgs>;
    /** The current step's animation a frame (`transitionFrameMs`) back or forward; what plays stops. */
    'snapshot.frame-back': Cmd<NoArgs>;
    'snapshot.frame-forward': Cmd<NoArgs>;
    /** `time` (ms) held to the transition's length; what plays stops. */
    'snapshot.seek': Cmd<{ key?: string; time?: number }>;
    /** From `from` (ms; default the start, and the start at the end of one that does not loop). */
    'snapshot.play-transition': Cmd<{ key?: string; from?: number }>;
    /** A visual's link: its step, else its commands (an engine action's arguments) through the link table, as `link`. */
    'snapshot.follow-link': Cmd<GestureLink, { ran: readonly LinkCommand[] }>;
  }
}

declare module '../../behaviors/types.js' {
  interface StructBehaviorTable {
    /** A click on a visual that links (a MolViewSpec label): its step, or its link commands. */
    'snapshots.behavior.click-links': Record<string, never>;
  }
}

const key = () => PD.Text('');

/** A transition frame's longest length (ms). */
const MaxFrameMs = 600_000;

/** A picture's bound (v5's image, small: 256 px a side is about 100 kB). */
const ImageMaxBytes = 1_000_000;

/** Whether a data URL's base64 decodes, so a bad picture is refused before a step is made. */
function decodes(url: string): boolean {
  try {
    atob(url.slice(url.indexOf(',') + 1));
    return true;
  } catch {
    return false;
  }
}

/** What is wrong with a step's picture: a PNG data URL within the bound, or none. */
function badImage(image: string | undefined) {
  if (!image || (image.startsWith('data:image/png;base64,') && image.length <= ImageMaxBytes && decodes(image)))
    return undefined;
  return {
    message: `A thumbnail is a PNG data URL of at most ${ImageMaxBytes} bytes`,
    code: 'struct.session.bad-thumbnail',
    field: 'image',
  };
}

export function snapshotCommands(ctx: StructFeatureContext, model: SnapshotsModel): StructCommand[] {
  const view = { category: 'Snapshots', effect: 'view' as const };
  // a step's camera, taken or shown, is the canvas's: one being made is waited for
  const shows = { ...view, usesCanvas: () => true };
  /** A step takes the camera where the last command put it, its frame drawn or not. */
  const settleCamera = () => cameraMoves(ctx).settle(ctx.config.views.defaultId);
  const steps = () => model.steps.value;
  const some = () => (steps().length ? true : { message: 'No steps in the story', code: 'struct.snapshot.none' });

  const add: StructCommand<
    { title?: string; description?: string; include?: readonly SessionLevel[]; image?: string },
    { key: string }
  > = {
    ...shows,
    id: 'snapshot.add',
    title: 'Add step',
    // a step holds no value half dragged (plugin › Persistence)
    awaitsEdits: true,
    params: () => ({
      title: optional(PD.Text('')),
      description: optional(PD.Text('')),
      include: optional(PD.Value<readonly SessionLevel[]>([...ctx.config.snapshot.include])),
      image: optional(PD.Text('')),
    }),
    check: (args: { include?: readonly SessionLevel[]; image?: string }) => {
      const bad = args.include?.find((l) => !SessionLevels.includes(l));
      return bad === undefined
        ? badImage(args.image)
        : { message: `No level "${bad}"`, code: 'struct.session.unknown-level', field: 'include' };
    },
    async run(args) {
      settleCamera();
      const k = model.add(args);
      return { data: { key: k }, message: `Added "${k}"` };
    },
  };
  const byKey = <A extends { key: string }>(
    id: string,
    title: string,
    extra: () => object,
    run: (args: A) => Promise<{ changed?: boolean; message?: string }> | { changed?: boolean; message?: string },
    check?: StructCommand<A>['check'],
  ): StructCommand<A> => ({
    ...view,
    id,
    title,
    when: some,
    ...(check ? { check } : {}),
    params: () => ({ key: key(), ...extra() }),
    async run(args) {
      return run(args);
    },
  });
  const retake = byKey<{ key: string }>(
    'snapshot.retake',
    'Retake step',
    () => ({}),
    ({ key }) => {
      settleCamera();
      model.retake(key);
      return { message: `Retook "${key}"` };
    },
  );
  const remove = byKey<{ key: string }>(
    'snapshot.remove',
    'Remove step',
    () => ({}),
    ({ key }) => {
      model.remove(key);
      return { message: `Removed "${key}"` };
    },
  );
  const restore: StructCommand = {
    ...view,
    id: 'snapshot.restore-removed',
    title: 'Restore step',
    when: () =>
      model.lastRemoved.value ? true : { message: 'Nothing to restore', code: 'struct.snapshot.nothing-removed' },
    async run() {
      if (!model.restoreRemoved()) return Unchanged('Too late to restore it');
      return { message: 'Restored' };
    },
  };
  const move = byKey<{ key: string; to: number }>(
    'snapshot.move',
    'Move step',
    () => ({ to: PD.Numeric(0, { min: 0 }) }),
    (a) => (model.move(a.key, a.to) ? { message: `Moved "${a.key}"` } : Unchanged(`"${a.key}" is there already`)),
  );
  const rename = byKey<{ key: string; title: string }>(
    'snapshot.rename',
    'Rename step',
    () => ({ title: PD.Text('') }),
    (a) => {
      model.rename(a.key, a.title);
      return { message: `Renamed "${a.key}"` };
    },
  );
  const setKey = byKey<{ key: string; to: string }>(
    'snapshot.set-key',
    'Set step key',
    () => ({ to: PD.Text('') }),
    (a) => {
      if (a.key === a.to) return Unchanged(`The key is "${a.to}" already`);
      model.setKey(a.key, a.to);
      return { message: `"${a.key}" is "${a.to}"` };
    },
  );
  const setDescription = byKey<{ key: string; description: string }>(
    'snapshot.set-description',
    'Set step description',
    () => ({ description: PD.Text('') }),
    (a) => {
      model.setDescription(a.key, a.description);
      return { message: `Described "${a.key}"` };
    },
  );
  const setDuration: StructCommand<{ key?: string; ms: number | null }> = {
    ...view,
    id: 'snapshot.set-duration',
    title: 'Set step duration',
    params: () => ({ key: optional(key()), ms: PD.Value<number | null>(null) }),
    check: (args: { ms?: number | null }) =>
      args.ms === null || args.ms === undefined || (typeof args.ms === 'number' && args.ms >= 0)
        ? undefined
        : {
            message: 'A duration is a number of milliseconds, or null',
            code: 'struct.snapshot.invalid-duration',
            field: 'ms',
          },
    async run(args) {
      model.setDuration(args.key, args.ms ?? null);
      return { message: 'Duration set' };
    },
  };
  // `ms` outside 0–10,000 is refused by its param (`invalid`, naming it)
  const setCameraTransition = byKey<{ key: string; ms: number; easing?: EasingKind }>(
    'snapshot.set-camera-transition',
    'Set the camera transition',
    () => ({
      ms: PD.Numeric(250, { min: 0, max: 10000, step: 50 }),
      easing: optional(EasingParamDefinition('linear')),
    }),
    (a) =>
      model.setCameraTransition(a.key, a.ms, a.easing)
        ? { message: a.ms > 0 ? `The camera eases into "${a.key}" in ${a.ms} ms` : `The camera jumps to "${a.key}"` }
        : { changed: false, message: `"${a.key}" keeps no camera` },
  );
  const setTransition = byKey<{ key: string; transition: object | null }>(
    'snapshot.set-transition',
    'Set step transition',
    () => ({ transition: PD.Value<object | null>(null) }),
    (a) => {
      model.setTransition(a.key, a.transition as PluginState.StateTransition | null);
      return { message: `Transition of "${a.key}" set` };
    },
  );
  const setImage: StructCommand<{ key: string; image: string }> = {
    ...view,
    id: 'snapshot.set-image',
    title: 'Set the step picture',
    when: some,
    params: () => ({ key: key(), image: PD.Text('') }),
    check: (args: { image: string }) => badImage(args.image),
    async run(args) {
      model.setImage(args.key, args.image || undefined);
      return { message: args.image ? `"${args.key}" has a picture` : `"${args.key}" has no picture` };
    },
  };
  const editTransition = byKey<{
    key: string;
    autoplay?: boolean;
    loop?: boolean;
    durations?: readonly number[];
    remove?: number;
  }>(
    'snapshot.edit-transition',
    'Edit the step transition',
    () => ({
      autoplay: optional(PD.Boolean(false)),
      loop: optional(PD.Boolean(false)),
      durations: optional(PD.Value<readonly number[]>([])),
      remove: optional(PD.Numeric(0, { min: 0, step: 1 })),
    }),
    (a) =>
      model.editTransition(a.key, a)
        ? { message: `Transition of "${a.key}" edited` }
        : { changed: false, message: `Transition of "${a.key}" is so already` },
    (args) => {
      const bad = ((args as { durations?: readonly number[] }).durations ?? []).find(
        (d) => !Number.isFinite(d) || d < 1 || d > MaxFrameMs,
      );
      return bad === undefined
        ? undefined
        : {
            message: `A frame's length is 1 to ${MaxFrameMs} ms, not ${bad}`,
            code: 'struct.snapshot.bad-frames',
            field: 'durations',
          };
    },
  );
  const addFrame = byKey<{ key: string; durationMs?: number }>(
    'snapshot.add-frame',
    'Add a transition frame',
    () => ({ durationMs: optional(PD.Numeric(1000, { min: 1, max: 600_000, step: 100 })) }),
    (a) => {
      settleCamera();
      model.addFrame(a.key, a.durationMs ?? 1000);
      return { message: `A frame added to the transition of "${a.key}"` };
    },
  );
  const clear: StructCommand<{ confirm?: boolean }> = {
    ...view,
    id: 'snapshot.clear',
    title: 'Clear the story',
    params: () => ({ confirm: optional(PD.Boolean(false)) }),
    check: (args: { confirm?: boolean }) =>
      args.confirm || !steps().length
        ? undefined
        : {
            message: 'Clearing the story removes every step: run it with confirm',
            code: 'struct.snapshot.confirm-required',
            field: 'confirm',
          },
    async run() {
      if (!steps().length) return Unchanged('No steps');
      model.clear();
      return { message: 'Cleared the story' };
    },
  };
  const shown = (key: string, onLoad: readonly LinkCommand[] | undefined) =>
    onLoad ? { data: { onLoad }, message: `Showing "${key}"` } : { ...Unchanged(GivenUp), data: { onLoad: [] } };
  const apply: StructCommand<{ key: string }, { onLoad: readonly LinkCommand[] }> = {
    ...shows,
    id: 'snapshot.apply',
    title: 'Show step',
    safe: true,
    replacesData: true,
    replacesScene: () => true,
    when: some,
    params: () => ({ key: key() }),
    async run(args) {
      return shown(args.key, await model.apply(args.key));
    },
  };
  // not `safe`: a link never runs another link's commands; what it runs is checked as the link's. Its body is a chunk
  // of its own (`follow.ts`): only a document's visuals link
  const followLink: StructCommand<GestureLink, { ran: readonly LinkCommand[] }> = {
    ...shows,
    id: 'snapshot.follow-link',
    title: 'Follow a link',
    replacesData: true,
    replacesScene: (args) => args.snapshotKey !== undefined,
    params: () => ({ snapshotKey: optional(key()), commands: optional(PD.Value<object>({})) }),
    run: async (args) => (await import('./follow.js')).followLink(model, args),
  };
  // the story's keys (plugin › Keys): ← → anywhere in the viewer (a field, a slider, a tab keeps its own); the others
  // on the canvas, where Space scrolls no panel
  const keyed = (k: string) => ({ shortcut: { key: k }, scope: 'canvas' });
  const step = (
    id: 'snapshot.next' | 'snapshot.previous',
    dir: 1 | -1,
  ): StructCommand<NoArgs, { onLoad: readonly LinkCommand[] }> => ({
    ...shows,
    shortcut: { key: dir === 1 ? 'ArrowRight' : 'ArrowLeft' },
    id,
    title: dir === 1 ? 'Next step' : 'Previous step',
    safe: true,
    replacesData: true,
    replacesScene: () => true,
    when: some,
    async run() {
      const k = model.neighbor(dir)!;
      return shown(k, await model.apply(k));
    },
  });
  const play: StructCommand<{ restart?: boolean; delayMs?: number }> = {
    ...shows,
    id: 'snapshot.play',
    title: 'Play the story',
    safe: true,
    // (from where it is, it shows nothing new yet: each step it plays on to, as it does)
    replacesScene: (args) => !!args.restart || !model.current.value,
    when: some,
    params: () => ({
      restart: optional(PD.Boolean(false)),
      delayMs: optional(PD.Numeric(ctx.config.snapshot.playDelayMs, { min: 0 })),
    }),
    async run(args) {
      return (await model.play(args)) ? { message: 'Playing' } : Unchanged('Playing already');
    },
  };
  const stop: StructCommand = {
    ...view,
    id: 'snapshot.stop',
    title: 'Stop',
    safe: true,
    async run() {
      return model.stop() ? { message: 'Stopped' } : Unchanged('Nothing plays');
    },
  };
  const animation = () =>
    model.transitionDuration.value > 0 ? true : { message: 'No animation in this step', code: 'struct.snapshot.none' };
  const plays = derive([model.playing, model.transitionPlaying], (a, b) => a || b);
  const togglePlay: StructCommand = {
    ...shows,
    ...keyed(' '),
    id: 'snapshot.toggle-play',
    title: 'Play or pause the story',
    safe: true,
    replacesScene: () => !model.current.value,
    on: () => plays,
    when: () => {
      const has = some();
      if (has !== true) return has;
      return model.playing.value || model.transitionPlaying.value || steps().length > 1 ? true : animation();
    },
    async run() {
      if (model.stop()) return { message: 'Stopped' };
      if (steps().length > 1) return (await model.play()) ? { message: 'Playing' } : Unchanged('Playing already');
      return (await model.playTransition(undefined, model.transitionTime.value))
        ? { message: 'Playing the transition' }
        : Unchanged('No transition');
    },
  };
  const frame = (id: 'snapshot.frame-back' | 'snapshot.frame-forward', dir: 1 | -1): StructCommand => ({
    ...shows,
    ...keyed(dir === 1 ? '.' : ','),
    id,
    title: dir === 1 ? 'Animation forward a frame' : 'Animation back a frame',
    safe: true,
    // what `seek` declares: it shows the step's frame (plugin › Commands › Effects)
    replacesData: true,
    when: animation,
    async run() {
      // seek holds the time to the animation's length and stops what plays (the person took over)
      model.seek(model.transitionTime.value + dir * model.transitionFrameMs.value);
      return { message: 'Seeked' };
    },
  });
  const seek: StructCommand<{ key?: string; time?: number }> = {
    ...shows,
    id: 'snapshot.seek',
    title: 'Seek',
    safe: true,
    replacesData: true,
    when: some,
    params: () => ({ key: optional(key()), time: optional(PD.Numeric(0, { min: 0 })) }),
    async run(args) {
      if (args.key !== undefined && !(await model.apply(args.key))) return Unchanged(GivenUp);
      if (args.time !== undefined) model.seek(args.time);
      return { message: 'Seeked' };
    },
  };
  const playTransition: StructCommand<{ key?: string; from?: number }> = {
    ...shows,
    id: 'snapshot.play-transition',
    title: 'Play the transition',
    safe: true,
    when: some,
    params: () => ({ key: optional(key()), from: optional(PD.Numeric(0, { min: 0 })) }),
    async run(args) {
      return (await model.playTransition(args.key, args.from))
        ? { message: 'Playing the transition' }
        : Unchanged('No transition');
    },
  };
  return [
    add,
    { ...retake, usesCanvas: () => true },
    remove,
    restore,
    move,
    rename,
    setKey,
    setDescription,
    setDuration,
    setCameraTransition,
    setImage,
    setTransition,
    editTransition,
    { ...addFrame, usesCanvas: () => true },
    clear,
    apply,
    followLink,
    step('snapshot.next', 1),
    step('snapshot.previous', -1),
    play,
    stop,
    togglePlay,
    frame('snapshot.frame-back', -1),
    frame('snapshot.frame-forward', 1),
    seek,
    playTransition,
  ];
}

const Models = new WeakMap<object, SnapshotsModel>();

/**
 * `snapshots.behavior.click-links` (on; plugin › Events › Bindings): a plain click in the Interact mode on a visual that
 * links (the pointer input's `click-link`: props carrying `snapshotKey` or `markdownCommands`, a MolViewSpec label)
 * follows it (`snapshot.follow-link`); one it does not take is the plain click it is. Any button, as the bindings take
 * a click (the engine's primary is 1, a surface's 0).
 */
export const ClickLinks: StructBehavior<BehaviorParams<'snapshots.behavior.click-links'>> = {
  id: 'snapshots.behavior.click-links',
  label: 'Click a link in the scene',
  params: {},
  triggers: [{ gesture: 'canvas.click-link' }],
  register(ctx) {
    ctx.gesture('canvas.click-link', ({ modifiers: m, link }) => {
      const mode = (ctx.models as { selection?: { mode: { value: string } } }).selection?.mode.value;
      if (m.shift || m.alt || m.control || m.meta || !link || (mode && mode !== 'interact')) return undefined;
      void ctx.run('snapshot.follow-link', link);
      return 'snapshot.follow-link';
    });
    return { update() {}, unregister() {} };
  },
};

/**
 * The list follows the engine's (its owner for now): read again after each engine update, where the MolViewSpec
 * runtime writes it with its cells. The reaction, named: a data change (trigger) reads the list again (effect).
 */
export function followEngineList(ctx: StructFeatureContext, model: SnapshotsModel): () => void {
  const sub = ctx.engineData.subscribe(() => model.sync());
  return () => sub.unsubscribe();
}

/** A step the engine showed on its own path (its keys, a loaded story's first): said applied (`engineApplied`). */
export function followEngineApplied(ctx: StructFeatureContext, model: SnapshotsModel): () => void {
  const sub = ctx.engineSnapshotApplied.subscribe((s) => model.engineApplied(s));
  return () => sub.unsubscribe();
}

/** The engine's own transitions (a snapshot it applied that autoplays) taken over by the story (`adoptEngineTransition`). */
export function adoptEngineTransitions(ctx: StructFeatureContext, model: SnapshotsModel): () => void {
  const sub = ctx.engineTransitions.subscribe(() => model.adoptEngineTransition());
  return () => sub.unsubscribe();
}

export const Snapshots: StructFeature = {
  id: 'snapshots',
  title: 'Snapshots',
  models(ctx) {
    const model = new SnapshotsModel(ctx.engine, ctx.config, ctx.clock, {
      links: () => ({ commands: ctx.commands, linkCommands: ctx.config.security.linkCommands }),
      runLink: async (c) => {
        const r = await ctx.commands.run(c.id, c.args, {
          origin: 'link',
          // the plugin's own doing, as a behavior's (Commands › Runner, Who is told)
          scope: { origin: 'link', depth: 1 },
        });
        return r.ok ? { ok: true } : { ok: false, message: r.message };
      },
      isPlace: (ref) => {
        const kind = ctx.models.scene.get(ref)?.kind;
        return kind === 'structure' || kind === 'component';
      },
      report: (issue) => ctx.report(issue),
      numbers: () => ctx.models.scene.numbersNow(),
      bringBack: (numbers) => ctx.models.scene.bringBack(numbers),
      idle: () => ctx.runs.idle(),
      replaces: () => ctx.runs.replaces(),
      listed: (snapshot) => {
        const { data, transition } = snapshot;
        const { grants, canvas } = securityPartOf(ctx.config) ?? {};
        for (const images of stepImages(snapshot)) canvas?.keep(images, canvas.brought);
        for (const d of [data, ...(transition?.frames.map((f) => f.data) ?? [])])
          for (const t of d?.tree.transforms ?? []) if (t.params && t.version) grants?.keep(t.version, t.params);
      },
      // (one its archive lacks too: said, never looked for beside the page)
      hasPicture: (src) => heldLocation(ctx, src) !== undefined,
      picture: (src, { held, signal }) => {
        // (a picture in the text itself is its own: nothing read, its bytes judged as any)
        const known = heldLocation(ctx, src);
        if (held && known === undefined) return undefined;
        return import('./picture.js').then((m) => m.readPicture(ctx, src, known, signal));
      },
      unlisted: () => securityPartOf(ctx.config)?.grants.keepNone(),
      applying: (camera) => {
        // before the scene changes too: an edit's send runs beside this (plugin › Models › Overlay)
        ctx.commands.transactions.drop(isSceneEdit);
        return (ctx.models as Partial<typeof ctx.models>).focus?.leave?.(camera);
      },
      showing: (signal, work) => ctx.runs.showing(signal, work),
      applied: (key) => {
        if (ctx.events.wants('snapshot')) ctx.events.emit('snapshot', { kind: 'applied', key });
      },
    });
    Models.set(ctx.config, model);
    return { snapshots: model };
  },
  commands(ctx) {
    return snapshotCommands(ctx, Models.get(ctx.config)!);
  },
  behaviors: [ClickLinks],
  init(ctx) {
    const model = Models.get(ctx.config)!;
    const off = followEngineList(ctx, model);
    const offAdopt = adoptEngineTransitions(ctx, model);
    const offCurrent = followEngineApplied(ctx, model);
    const offSettle = ctx.settle.add(model.settleSource);
    // the story is no part of the document: it goes with its scene (plugin › History, A scene replaced)
    const offScene = ctx.checkpoint.add({
      id: 'story',
      revision: () => 0,
      checkpoint: () => undefined,
      restore: () => {},
      ofScene: () => model.keep(),
      still: (only) => model.still(only),
    });
    return () => {
      offScene();
      off();
      offAdopt();
      offCurrent();
      offSettle();
      model.dispose();
      Models.delete(ctx.config);
    };
  },
};
