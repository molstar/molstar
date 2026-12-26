/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The animations a run plays (the package's `_spec`, The tasks): Spin and Rock as the engine's camera animations, Other
// as any exportable engine animation (through the engine hook until animation providers exist, F-ANIM-3), Story through
// the story model and Trajectory through `trajectory.set-frame`, each on the held clock: the run steps the clock a
// frame time and the task's frames run at it, so every run makes the same frames (EC-309).

import { Quat, Vec3 } from '@molstar/core/math/linear-algebra';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Camera } from '@molstar/graphics/canvas3d/camera';
import { codedError, type StructExtensionContext } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import type {} from '@molstar/struct-plugin/default';
import type { StructEngineContext } from '@molstar/struct-plugin/extension';
import {
  type AnimationOption,
  type RockParams,
  type SpinParams,
  type StoryParams,
  type TrajectoryParams,
  type VideoAxis,
  VideoDefaults,
  type VideoTask,
  VideoTasks,
} from './types.js';

/** A task ready to play: its length (ms; none, a Length is asked for), and its frames' work. */
export interface PlayingTask {
  /** Its own length in ms; none: the args' `length` gives it (EC-393). */
  readonly lengthMs: number | undefined;
  /** Its own frame count (a Trajectory's frame per video frame); else `length × fps`. */
  readonly frames?: (fps: number) => number;
  /** Sets the scene at its start; the first frame runs at the held clock's time (a step of 0). */
  start(): Promise<void>;
  /** The scene of frame `i` of `n` at frame time `time`, before the clock is stepped to it. */
  frame?(i: number, n: number, time: number): Promise<void>;
  /** Stops what plays (every outcome). */
  stop(): Promise<void>;
}

/** The engine (the engine hook's: an extension reaches it only there). */
export type Engine = StructEngineContext['engine'];
/** An engine animation, as the engine's animation manager lists it. */
export type EngineAnimation = Engine['managers']['animation']['animations'][number];

/** The run's part of the plugin: its context and the engine (the engine hook's). */
export interface TaskHost {
  readonly ctx: StructExtensionContext;
  readonly engine: Engine;
}

/** A camera-space axis: the engine's (0, -1, 0) is the view's up seen counter-clockwise from above. */
export function axisVector(axis: VideoAxis | undefined, sign: 1 | -1): Vec3 {
  const a = axis ?? 'up';
  const v =
    a === 'up'
      ? Vec3.create(0, -1, 0)
      : a === 'right'
        ? Vec3.create(-1, 0, 0)
        : a === 'forward'
          ? Vec3.create(0, 0, -1)
          : Vec3.create(a.x, a.y, a.z);
  return Vec3.scale(v, v, sign);
}

/**
 * A playback's runs are the host's own, not part of the export's (plugin › Commands › Runner, What cannot be known): they
 * show the session's own steps and frames, whoever asked for the video, and its `stop` runs once the export is cancelled,
 * when a run given its signal would not.
 */
const HostsOwn = { origin: 'host', quiet: true } as const;
const clampInt = (v: unknown, min: number, max: number, d: number) =>
  typeof v === 'number' && Number.isFinite(v) ? Math.max(min, Math.min(max, Math.round(v))) : d;

/** The structures with more than one frame (top-level structures). */
export function structuresWithFrames(ctx: StructExtensionContext): { ref: string; frames: number }[] {
  const frames = (ctx.models as { frames?: { of(r: string): { value: { frames: number } } } }).frames;
  if (!frames) return [];
  return ctx.models.scene.roots.value
    .filter((n) => n.kind === 'structure')
    .map((n) => ({ ref: n.id, frames: frames.of(n.id).value.frames }))
    .filter((s) => s.frames > 1);
}

// The snapshots model is typed as always there; a plugin composed without the feature has none, so it is read with `?.`.
const stepsOf = (ctx: StructExtensionContext) => ctx.models.snapshots?.steps.value ?? [];

/** The story's length: each step its own duration, else the list's delay (`config.snapshot.playDelayMs`). */
export function storyMs(ctx: StructExtensionContext): number {
  const delay = (ctx.config as { snapshot?: { playDelayMs?: number } }).snapshot?.playDelayMs ?? 3000;
  return stepsOf(ctx).reduce((t, s) => t + (s.durationMs ?? delay), 0);
}

/** The engine's exportable animations Other lists (the four's own excluded). */
export function otherAnimations(engine: Engine): EngineAnimation[] {
  const own = new Set([
    'built-in.animate-camera-spin',
    'built-in.animate-camera-rock',
    'built-in.animate-state-snapshots',
    'built-in.animate-state-snapshot-transition',
  ]);
  return engine.managers.animation.animations.filter((a) => a.isExportable && !own.has(a.name));
}

/** Why a task cannot play now (EC-392), or none. */
export function taskReason(host: TaskHost, task: string, params?: object): string | undefined {
  const { ctx, engine } = host;
  if (task === 'spin' || task === 'rock') return engine.canvas3d ? undefined : 'No view is attached';
  if (task === 'story') {
    const snapshots = ctx.models.snapshots;
    if (!snapshots || !stepsOf(ctx).length) return 'No story: add a step in Snapshots';
    if ((params as StoryParams | undefined)?.steps === 'current' && !(snapshots.transitionDuration.value > 0))
      return 'No animation in this step';
    return undefined;
  }
  if (task === 'trajectory') {
    const ref = (params as TrajectoryParams | undefined)?.structure;
    const all = structuresWithFrames(ctx);
    if (!all.length) return 'No structure has more than one frame';
    if (ref && !all.some((s) => s.ref === ref)) return `"${ref}" has one frame`;
    return undefined;
  }
  const a = engineAnimation(engine, task);
  if (!a) return `No animation "${task}"`;
  const can = a.canApply?.(engine);
  return can && !can.canApply ? (can.reason ?? `${a.display.name} cannot play now`) : undefined;
}

function engineAnimation(engine: Engine, id: string): EngineAnimation | undefined {
  const name = id.replace(/^animation:/, '');
  return otherAnimations(engine).find((a) => a.name === name);
}

/** The animations Animation's select lists (the four, then Other), each greyed with its reason. */
export function animationOptions(host: TaskHost): AnimationOption[] {
  const { ctx, engine } = host;
  const four = VideoTasks.map(([id, label]): AnimationOption => {
    const reason = taskReason(host, id);
    const seconds =
      id === 'spin'
        ? VideoDefaults.spin.seconds
        : id === 'rock'
          ? VideoDefaults.rock.seconds
          : id === 'story'
            ? storyMs(ctx) / 1000 || undefined
            : undefined;
    return { id, label, task: true, ...(reason ? { reason } : {}), ...(seconds ? { seconds } : {}) };
  });
  const other = otherAnimations(engine).map((a): AnimationOption => {
    const reason = taskReason(host, `animation:${a.name}`);
    const d = a.getDuration?.(PD.getDefaultValues(a.params(engine) as PD.Params), engine);
    return {
      id: `animation:${a.name}`,
      label: a.display.name,
      task: false,
      ...(reason ? { reason } : {}),
      ...(d?.kind === 'fixed' ? { seconds: d.durationMs / 1000 } : {}),
    };
  });
  return [...four, ...other];
}

/** The default animation by what is loaded: Story, else Trajectory, else Spin. */
export function defaultAnimation(host: TaskHost): VideoTask {
  if (!taskReason(host, 'story')) return 'story';
  if (!taskReason(host, 'trajectory')) return 'trajectory';
  return 'spin';
}

const _dir = Vec3();
const _axis = Vec3();
const _up = Vec3();
const _side = Vec3();
const _rot = Quat();

/**
 * The camera of `s` turned by `angle` about `axis` (camera space) through its target, as the engine's camera
 * animations turn it (v5's Camera Spin and Camera Rock).
 */
export function turnedCamera(s: Camera.Snapshot, axis: Vec3, angle: number): Partial<Camera.Snapshot> {
  Vec3.sub(_dir, s.position, s.target);
  Vec3.normalize(_axis, _dir);
  Vec3.normalize(_up, s.up);
  Vec3.normalize(_side, Vec3.cross(_side, _up, _axis));
  Vec3.set(
    _axis,
    axis[0] * _side[0] + axis[1] * _up[0] + axis[2] * _axis[0],
    axis[0] * _side[1] + axis[1] * _up[1] + axis[2] * _axis[1],
    axis[0] * _side[2] + axis[1] * _up[2] + axis[2] * _axis[2],
  );
  Vec3.normalize(_axis, _axis);
  Quat.setAxisAngle(_rot, _axis, angle);
  Vec3.transformQuat(_dir, _dir, _rot);
  const up = Vec3.transformQuat(Vec3(), s.up, _rot);
  return { ...s, position: Vec3.add(Vec3(), s.target, _dir), up };
}

/** Spin or Rock: the camera at phase `i / n` (so a turn loops without a doubled frame), from where it was at the start. */
function cameraTask(engine: Engine, lengthMs: number, axis: Vec3, angleAt: (phase: number) => number): PlayingTask {
  let start: Camera.Snapshot | undefined;
  return {
    lengthMs,
    async start() {
      start = engine.canvas3d?.camera.getSnapshot();
    },
    async frame(i, n) {
      const c = engine.canvas3d;
      if (!c || !start) return;
      c.requestCameraReset({ snapshot: turnedCamera(start, axis, angleAt(i / n)), durationMs: 0, runsOn: true });
    },
    // the run puts the camera back (EC-397)
    async stop() {},
  };
}

/** An engine animation played on the engine's loop (the held clock steps it): its frames are the loop's ticks. */
function engineTask(engine: Engine, def: EngineAnimation, params: object): PlayingTask {
  const d = def.getDuration?.(params, engine);
  return {
    lengthMs: d?.kind === 'fixed' ? d.durationMs : undefined,
    start: () => engine.managers.animation.play(def, params),
    // the frame's phase given (v5's encoder's): the loop's tick at the same time applies the same frame again
    frame: (i, n, time) => engine.managers.animation.tick(time, true, { currentFrame: i, frameCount: n - 1 }),
    stop: () => engine.managers.animation.stop(),
  };
}

/** A sequence of a trajectory's frames for one pass: forward or back, palindrome there and back. */
export function framePass(frames: number, mode: TrajectoryParams['mode'], direction: TrajectoryParams['direction']) {
  const once = Array.from({ length: frames }, (_, i) => i);
  const pass = mode === 'palindrome' ? [...once, ...once.slice(1, -1).reverse()] : once;
  return direction === 'backward' ? pass.map((f) => frames - 1 - f) : pass;
}

/**
 * The task `id` with `params` and `length` (seconds) ready to play, or a coded refusal: one that cannot play now
 * (EC-392), or one with no length of its own and none given (EC-393).
 */
export function playingTask(host: TaskHost, id: string, params: object, lengthS: number | undefined): PlayingTask {
  const { ctx, engine } = host;
  const reason = taskReason(host, id, params);
  if (reason) throw codedError('struct.video.cannot-play', reason, undefined, undefined, { animation: id });
  const lengthMs = lengthS !== undefined ? lengthS * 1000 : undefined;
  if (id === 'spin') {
    const p = params as SpinParams;
    const turns = clampInt(p.turns, 1, 10, VideoDefaults.spin.turns);
    const axis = axisVector(p.axis, p.direction === 'cw' ? -1 : 1);
    return cameraTask(engine, lengthMs ?? VideoDefaults.spin.seconds * 1000, axis, (t) => 2 * Math.PI * t * turns);
  }
  if (id === 'rock') {
    const p = params as RockParams;
    const swings = clampInt(p.swings, 1, 10, VideoDefaults.rock.swings);
    const angle = typeof p.angle === 'number' ? Math.max(0, Math.min(180, p.angle)) : VideoDefaults.rock.angle;
    const axis = axisVector(p.axis, 1);
    return cameraTask(
      engine,
      lengthMs ?? VideoDefaults.rock.seconds * 1000,
      axis,
      (t) => Math.sin(t * swings * 2 * Math.PI) * ((angle * Math.PI) / 180),
    );
  }
  if (id === 'story') {
    const current = (params as StoryParams).steps === 'current';
    const snapshots = ctx.models.snapshots;
    // a looping transition, or a story of zero duration, has no length of its own (EC-393)
    const own = current
      ? snapshots.transitionLoop.value
        ? undefined
        : snapshots.transitionDuration.value
      : storyMs(ctx);
    return {
      lengthMs: lengthMs ?? (own || undefined),
      async start() {
        // the first step shown as a step is (`snapshot.apply`), then played from it: `snapshot.play`'s own restart
        // would show it inside a view run
        const first = ctx.models.snapshots.steps.value[0]?.key;
        if (!current && first) {
          const shown = await ctx.commands.run('snapshot.apply', { key: first }, HostsOwn);
          if (!shown.ok) throw codedError('struct.video.failed', shown.message);
        }
        const r = current
          ? await ctx.commands.run('snapshot.play-transition', { from: 0 }, HostsOwn)
          : await ctx.commands.run('snapshot.play', {}, HostsOwn);
        if (!r.ok) throw codedError('struct.video.failed', r.message);
      },
      async stop() {
        await ctx.commands.run('snapshot.stop', {}, HostsOwn);
      },
    };
  }
  if (id === 'trajectory') {
    const p = params as TrajectoryParams;
    const targets = structuresWithFrames(ctx).filter((s) => !p.structure || s.ref === p.structure);
    const passes = targets.map((s) => ({ ref: s.ref, pass: framePass(s.frames, p.mode, p.direction) }));
    const longest = Math.max(...passes.map((s) => s.pass.length));
    const byLength = p.pacing === 'length';
    const at = (pass: readonly number[], i: number, n: number) =>
      byLength
        ? pass[Math.min(pass.length - 1, Math.floor((i * pass.length) / n))]
        : p.mode === 'loop'
          ? pass[i % pass.length]
          : pass[Math.min(pass.length - 1, i)];
    return {
      // a frame per video frame: the pass's frames (a loop with a Length repeats them); by Length: the Length's
      lengthMs: byLength ? lengthMs : undefined,
      ...(byLength || (p.mode === 'loop' && lengthMs !== undefined) ? {} : { frames: () => longest }),
      async start() {},
      async frame(i, n) {
        // each frame waits for its data (no frame skipped, EC-111 does not apply)
        for (const s of passes) {
          const r = await ctx.commands.run(
            'trajectory.set-frame',
            { structure: s.ref, frame: at(s.pass, i, n) },
            HostsOwn,
          );
          if (!r.ok) throw codedError('struct.video.failed', r.message);
        }
      },
      async stop() {},
    };
  }
  const def = engineAnimation(engine, id)!;
  const values = PD.normalizeParams(def.params(engine) as PD.Params, params as Record<string, unknown>, 'all');
  const task = engineTask(engine, def, values);
  return lengthMs !== undefined ? { ...task, lengthMs } : task;
}
