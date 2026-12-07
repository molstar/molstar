/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `video.export`'s run (the package's `_spec`, The run), in order: resolve the frame once (the image path's plan, the
// sides made the encoder's, EC-394; Auto-crop's box every frame fits), check the encoder, hold the clock, set the
// animation at its start, then for each frame step the clock by 1000 / fps (the step settles without the screen's
// frames, EC-309, EC-399), read the frame as RGBA through the frame renderer and add it to the encoder; finish; restore
// the scene, the camera, the story's step and the frames as they were (EC-397), on every outcome. The loop is ours: the
// engine's is not (its loop and its screenshot helper's pass).

import type { Camera } from '@molstar/graphics/canvas3d/camera';
import { codedError, isCodedError } from '@molstar/struct-plugin';
import type { ImageRect } from '@molstar/graphics/canvas3d/passes/image-tiles';
import { type DrawnCrop, drawnCrop, type ImageRequest, isAutoCrop } from '@molstar/struct-plugin/features/export/plan';
import type {} from '@molstar/struct-plugin/features/snapshots/index';
import { autoRegion, drawnBox, frameRegion, turnBox } from '@molstar/struct-plugin/features/export/render';
import type { VideoRendererBackend, VideoRendererSession } from '../backend.js';
import { alignmentOf, backendValues, type ComposedEncoders } from './encoders.js';
import { defaultAnimation, playingTask, type TaskHost } from './tasks.js';
import {
  type VideoCodec,
  type VideoExportArgs,
  VideoDefaults,
  type VideoFormat,
  videoFileName,
  type VideoPlan,
  type VideoResult,
} from './types.js';

type Progress = (current: number, max: number, label: string) => void;

const message = (e: unknown) => (e instanceof Error ? e.message : String(e));

/** The run's numbers resolved: the task, the frame rate, the frames and the frame's request. */
function resolveArgs(host: TaskHost, args: VideoExportArgs) {
  const { ctx } = host;
  const animation = args.animation || defaultAnimation(host);
  const fps = args.fps ?? VideoDefaults.fps;
  if (!Number.isFinite(fps) || fps < 1 || fps > 120)
    throw codedError('struct.video.bad-rate', `A frame rate is 1 to 120 fps, not ${fps}`);
  const task = playingTask(host, animation, args.params ?? {}, args.length);
  const frames = task.frames
    ? task.frames(fps)
    : task.lengthMs !== undefined
      ? Math.ceil((task.lengthMs / 1000) * fps)
      : 0;
  if (!task.frames && task.lengthMs === undefined)
    throw codedError(
      'struct.video.no-length',
      'This animation has no length of its own: give one',
      undefined,
      undefined,
      { field: 'length' },
    );
  if (frames < 1) throw codedError('struct.video.no-length', 'The animation is shorter than a frame: give a length');
  const maxFrames = ctx.config.video?.maxFrames ?? VideoDefaults.maxFrames;
  if (frames > maxFrames)
    throw codedError(
      'struct.video.too-many-frames',
      `${frames} frames is past the bound of ${maxFrames} (config.video.maxFrames)`,
      undefined,
      undefined,
      { frames, maxFrames },
    );
  // the shared frame: the export model's request unless the args give one
  const shared = ctx.models.export.request.value;
  const frame = { size: shared.size, crop: shared.crop, overlays: shared.overlays, ...args.frame };
  const drawn = !!drawnCrop(frame.crop);
  // Auto-crop: the box every frame fits, a turn's known from the scene's sphere, a story's or a trajectory's from
  // sampled frames; another animation's the whole frame (EC-396)
  const fit = !isAutoCrop(frame.crop)
    ? undefined
    : animation === 'spin' || animation === 'rock'
      ? ('turn' as const)
      : animation === 'story' || animation === 'trajectory'
        ? ('sampled' as const)
        : undefined;
  // the camera helper (axes, scale line) drawn in the frame's corner: a turn's box holds it only once it is read
  const overlaid = !!(frame.overlays?.axes || frame.overlays?.scale);
  // the box known when the run starts (rendered), not in the plan: the whole frame's size at most
  const later = fit === 'sampled' || (fit === 'turn' && overlaid);
  return {
    animation,
    fps,
    task,
    frames,
    frame,
    drawn,
    fit: fit as 'turn' | 'sampled' | undefined,
    later,
  };
}

/** The file's name: the args' name, else `<entries>_<animation>` (`1tqn_spin`). */
function baseName(host: TaskHost, args: VideoExportArgs, animation: string): string {
  if (args.name?.trim()) return args.name;
  const entries = host.ctx.models.scene.roots.value
    .filter((n) => n.kind === 'structure')
    .map((n) => n.label.split(/\s+/)[0].toLowerCase())
    .filter((l, i, all) => l && all.indexOf(l) === i)
    .slice(0, 3);
  return [...entries, animation.replace(/^animation:(built-in\.)?(animate-)?/, '')].join('_');
}

/** Whether a story's steps have narration (audio links), not recorded (EC-401). */
function narrated(host: TaskHost): boolean {
  // typed as always there; a plugin composed without the snapshots feature has none
  const steps = host.ctx.models.snapshots?.steps.value;
  return !!steps?.some((s) => /\]\([^)]*\.(mp3|ogg|wav|m4a)(\)|[?#])/i.test(s.description ?? ''));
}

/** The plan Render would make, or a coded refusal: what the footer greys with. */
export async function videoPlan(host: TaskHost, encoders: ComposedEncoders, args: VideoExportArgs): Promise<VideoPlan> {
  return (await planned(host, encoders, args)).plan;
}

/**
 * The plan and the encoder it is for (the package's `_spec`, Encoders): the composed backend; for MP4 as H.264 the
 * fallback where the backend cannot encode it at the size (or at all): its refusal stands, never another codec.
 */
async function planned(host: TaskHost, encoders: ComposedEncoders, args: VideoExportArgs) {
  const r = resolveArgs(host, args);
  const exp = host.ctx.models.export;
  const plan = exp.resolve({ ...r.frame, format: 'rgba' });
  if ('refused' in plan) throw codedError(plan.code, plan.refused);
  // the frame renderer's own rounding (`frameRegion`): one, for the plan and the frames; a drawn crop, a turn's
  // Auto-crop, else the whole frame (an Auto-crop known when the run starts: at most that)
  // a turn's box: none (the whole frame: an empty scene, the camera inside its sphere) is no Auto-crop to fit, with
  // overlays too; else known now, or with overlays when the run starts
  const turn = r.fit === 'turn' ? turnCrop(host, plan, r.frame.crop) : undefined;
  if (turn === 'none') {
    r.fit = undefined;
    r.later = false;
  }
  const crop = r.drawn ? r.frame.crop : turn && turn !== 'none' && !r.later ? turn : 'none';
  const { width: w0, height: h0 } = frameRegion(plan.width, plan.height, crop);
  const format = args.format ?? VideoDefaults.format;
  const asked = codecAsked(args, format);
  const sized = async (backend: VideoRendererBackend, hint: boolean, a = args) => {
    if (asked) {
      // the codec known first: the sides made multiples of its alignment before it is asked (H.264 refuses an odd
      // side): a crop's outward, the whole frame's inward
      const region = frameRegion(plan.width, plan.height, crop, alignmentOf(backend, asked));
      const { width, height } = region;
      const probe = await encoderFor(backend, { width, height, fps: r.fps }, a, format, asked, hint);
      return { width, height, region, probe };
    }
    const probe = await encoderFor(backend, { width: w0, height: h0, fps: r.fps }, args, format);
    const region = frameRegion(plan.width, plan.height, crop, alignmentOf(backend, probe.codec));
    const { width, height } = region;
    if (width !== w0 || height !== h0) await encoderFor(backend, { width, height, fps: r.fps }, args, format);
    return { width, height, region, probe };
  };
  let backend = await encoders.backend();
  let software: ReturnType<typeof inSoftware> | undefined;
  let encoderArgs = args;
  let s: Awaited<ReturnType<typeof sized>>;
  try {
    s = await sized(backend, true);
  } catch (e) {
    if (!(encoders.fallback && format === 'mp4' && asked === 'avc' && isCodedError(e))) throw e;
    if (e.code !== 'struct.video.no-encoder') throw e;
    // the fallback only where H.264 itself cannot encode at the size: asked again with the defaults (no Encoding
    // rows), a refusal of the person's settings (a bitrate, a profile) stands, in the backend's own words (no size
    // hint)
    if (await encodesH264(backend, plan.width, plan.height, crop, r.fps))
      throw codedError('struct.video.no-encoder', message(e.cause ?? e), undefined, e.cause ?? e);
    backend = await encoders.fallback().catch((f: unknown) => {
      throw codedError('struct.video.failed', `The H.264 encoder could not load: ${message(f)}`, undefined, f);
    });
    software = inSoftware(args);
    encoderArgs = software.args;
    s = await sized(backend, false, encoderArgs);
  }
  const { width, height, region, probe } = s;
  const out: VideoPlan = {
    width,
    height,
    frames: r.frames,
    seconds: r.frames / r.fps,
    fps: r.fps,
    format: probe.format,
    codec: probe.codec,
    animation: r.animation,
    // a side of the region encoded cut (the whole frame's, odd): said; a crop's grown by a pixel is the region
    // encoded, nothing to say; nor for a box fitted when the run starts (made even outward, as a crop)
    ...(region.rounded && !r.later ? { rounded: { width: w0, height: h0 } } : {}),
    ...(software ? { software: true } : {}),
    ...(software?.unused.length ? { unused: software.unused } : {}),
    // the crop used: with no view a turn's Auto-crop is the whole frame
    crop: r.drawn ? 'drawn' : r.later || crop !== 'none' ? 'auto' : 'whole',
    ...(r.later ? { upTo: true } : {}),
    // the region encoded where it is a crop (the preview outlines it)
    ...(crop !== 'none' ? { region: asCrop(region, plan.width, plan.height) } : {}),
    ...(r.animation === 'story' && narrated(host) ? { silent: true } : {}),
    name: videoFileName(baseName(host, args, r.animation), probe.format),
  };
  return { plan: out, backend, r, encoderArgs, frame: { width: plan.width, height: plan.height }, crop };
}

/** A region of a `w` × `h` frame as a drawn crop's fractions (whole pixels: `frameRegion` reads it back exactly). */
const asCrop = (r: ImageRect, w: number, h: number): DrawnCrop => ({
  x: r.x / w,
  y: r.y / h,
  width: r.width / w,
  height: r.height / h,
});

/**
 * A Spin's or a Rock's Auto-crop (the package's `_spec`, The run): the scene's sphere as a turn about the camera's
 * target draws it (`turnBox`), with Auto-crop's margin and the Expand; none (the whole frame) with no view, an empty
 * scene or the camera inside it.
 */
function turnCrop(host: TaskHost, frame: { width: number; height: number }, crop: ImageRequest['crop']) {
  const c = host.engine.canvas3d;
  if (!c) return 'none' as const;
  const { width: w, height: h } = frame;
  const box = turnBox({ sphere: c.boundingSphereVisible, camera: c.camera.getSnapshot() }, w, h);
  const r = autoRegion(box, w, h, crop, host.ctx.config.export.crop);
  // the whole frame (an empty scene, the camera inside it): no crop, and the plan says so
  return r.width >= w && r.height >= h ? ('none' as const) : asCrop(r, w, h);
}

/** The frames an Auto-crop samples spread over the run (its first and last among them), besides a story's steps. */
export const SampledFrames = 8;
/** A sampled frame's long side (px): what it draws read small, its box scaled to the frame outward. */
const SampleSide = 512;

/**
 * A sample's size: the frame's aspect, its long side `SampleSide`, its short one ≥ `minPx`, never past the frame on
 * either side.
 */
export function sampleSize(w: number, h: number, minPx: number): { width: number; height: number } {
  const k = Math.min(1, Math.max(SampleSide / Math.max(w, h), minPx / Math.min(w, h)));
  // never past the frame on either side (a frame under `minPx` a side is read whole)
  return {
    width: Math.min(w, Math.max(minPx, Math.round(w * k))),
    height: Math.min(h, Math.max(minPx, Math.round(h * k))),
  };
}

/** The story's step shown now (a step's change is a boundary every sample pass sees), none without a story. */
const shownStep = (host: TaskHost) => host.ctx.models.snapshots?.current.value;

/**
 * An Auto-crop known when the run starts (the package's `_spec`, The run): frames read small as drafts (no
 * multi-sampling, no path tracing) with the camera helper's overlays (axes, scale line: drawn in the frame's corner),
 * opaque, and their drawn boxes' union, in the frame's pixels outward. A turn's: the scene as it is now with its
 * overlays, with the turn's sphere (`turnBox`). A story's or a trajectory's: the task played before the run, at
 * `SampledFrames` frames spread over it; a story's (its frames the clock's) stepped through every frame, as the run
 * does (a step moves at most once a clock frame), read at each step's first frame too; its frames at whole
 * milliseconds (the run starts at one). Then Auto-crop's margin and the Expand. The task stopped after; the caller
 * puts the view back.
 */
async function fittedCrop(
  host: TaskHost,
  r: ReturnType<typeof resolveArgs>,
  frame: { width: number; height: number },
  stepper: ReturnType<TaskHost['ctx']['clock']['hold']>,
  signal: AbortSignal,
  timeoutMs: number,
): Promise<DrawnCrop> {
  const { ctx, engine } = host;
  const { width: w, height: h } = frame;
  const { width: sw, height: sh } = sampleSize(w, h, ctx.config.export.crop.minPx);
  const o = r.frame.overlays;
  // the legend is drawn after the crop, inside it: not the frame's
  const overlays = { ...(o?.axes ? { axes: true } : {}), ...(o?.scale ? { scale: true } : {}) };
  const renderer = await ctx.models.export.frames({
    size: { width: sw, height: sh },
    format: 'rgba',
    transparent: false,
    draft: true,
    ...(Object.keys(overlays).length ? { overlays } : {}),
  });
  let x0 = sw;
  let y0 = sh;
  let x1 = 0;
  let y1 = 0;
  const read = async () => {
    const c = engine.canvas3d;
    if (!c) throw codedError('struct.video.context-lost', 'The view was lost while rendering');
    const b = drawnBox(await renderer.frame(signal), sw, sh, c, false);
    x0 = Math.min(x0, b.x);
    y0 = Math.min(y0, b.y);
    x1 = Math.max(x1, b.x + b.width);
    y1 = Math.max(y1, b.y + b.height);
  };
  if (r.fit === 'turn') await read();
  else {
    const n = Math.min(r.frames, SampledFrames);
    const spread = new Set(
      Array.from({ length: n }, (_, s) => (n > 1 ? Math.round((s * (r.frames - 1)) / (n - 1)) : 0)),
    );
    // a task whose frames are the clock's (a story) is stepped through every frame; one that sets its own frames
    // (a trajectory) only at the samples
    const every = !r.task.frame;
    await r.task.start();
    try {
      const t0 = stepper.time;
      let step = shownStep(host);
      for (let i = 0; i < r.frames; i++) {
        if (!every && !spread.has(i)) continue;
        if (signal.aborted) throw new DOMException('Aborted', 'AbortError');
        const time = t0 + Math.round((i * 1000) / r.fps);
        await r.task.frame?.(i, r.frames, time);
        await stepper.step(time - stepper.time, signal, { timeoutMs });
        const now = shownStep(host);
        const boundary = now !== step;
        step = now;
        if (spread.has(i) || boundary) await read();
      }
    } finally {
      await r.task.stop();
    }
  }
  // the union in the frame's pixels, outward
  const fx0 = Math.floor((x0 * w) / sw);
  const fy0 = Math.floor((y0 * h) / sh);
  let box: ImageRect = {
    x: fx0,
    y: fy0,
    width: Math.ceil((x1 * w) / sw) - fx0,
    height: Math.ceil((y1 * h) / sh) - fy0,
  };
  const c = engine.canvas3d;
  if (r.fit === 'turn' && c) {
    const t = turnBox({ sphere: c.boundingSphereVisible, camera: c.camera.getSnapshot() }, w, h);
    const bx0 = Math.min(box.x, t.x);
    const by0 = Math.min(box.y, t.y);
    box = {
      x: bx0,
      y: by0,
      width: Math.max(box.x + box.width, t.x + t.width) - bx0,
      height: Math.max(box.y + box.height, t.y + t.height) - by0,
    };
  }
  return asCrop(autoRegion(box, w, h, r.frame.crop, ctx.config.export.crop), w, h);
}

/** Quality's presets as the WASM encoder's quantization, in the fallback (lower keeps more detail; 18 its default). */
export const SoftwareQuantization = { low: 28, medium: 23, high: 18, 'very-high': 14 } as const;

/**
 * The args for the MP4 fallback (the package's `_spec`, Encoders): Quality's preset as a quantization (a Custom
 * bitrate: 18), and what has no software equivalent, said (`unused`), never dropped silently: a Custom bitrate, a
 * keyframe interval other than its default, a codec profile, a preference for hardware (software is what it is).
 */
function inSoftware(args: VideoExportArgs): { args: VideoExportArgs; unused: string[] } {
  const e = args.encoding ?? {};
  const quality = args.quality ?? VideoDefaults.quality;
  const unused: string[] = [];
  if (quality === 'bitrate') unused.push('bitrate');
  if (e.keyFrameInterval !== undefined && e.keyFrameInterval !== VideoDefaults.keyFrameInterval)
    unused.push('keyframe interval');
  if (e.profile) unused.push('codec profile');
  if (e.hardwareAcceleration === 'prefer-hardware') unused.push('hardware acceleration');
  const quantization = e.quantization ?? (quality === 'bitrate' ? 18 : SoftwareQuantization[quality]);
  return { args: { ...args, encoding: { ...e, quantization } }, unused };
}

/** Whether `backend` encodes an MP4 as H.264 at the frame's even sides with the default settings. */
async function encodesH264(
  backend: VideoRendererBackend,
  width: number,
  height: number,
  crop: Parameters<typeof frameRegion>[2],
  fps: number,
): Promise<boolean> {
  const sides = frameRegion(width, height, crop, alignmentOf(backend, 'avc'));
  try {
    await backendValues(backend, { ...sides, fps }, { format: 'mp4', codec: 'avc', quality: VideoDefaults.quality });
    return true;
  } catch {
    return false;
  }
}

/**
 * The codec asked of the encoder (the package's `_spec`, Encoders): the one given, else H.264 for MP4 (the file a
 * player opens: never another codec silently), else none (the format's first that encodes).
 */
export function codecAsked(args: VideoExportArgs, format: VideoFormat): VideoCodec | undefined {
  return args.encoding?.codec ?? (format === 'mp4' ? 'avc' : undefined);
}

async function encoderFor(
  backend: VideoRendererBackend,
  config: { width: number; height: number; fps: number },
  args: VideoExportArgs,
  format: VideoFormat,
  codec = args.encoding?.codec,
  hint = true,
) {
  try {
    return await backendValues(backend, config, {
      format,
      ...(codec ? { codec } : {}),
      quality: args.quality ?? VideoDefaults.quality,
      ...(args.encoding ? { encoding: args.encoding } : {}),
    });
  } catch (e) {
    const text = message(e);
    throw codedError(
      'struct.video.no-encoder',
      /no video encoder/i.test(text)
        ? 'This browser cannot encode video'
        : hint
          ? `${text}: try a smaller size or another codec`
          : text,
      undefined,
      e,
    );
  }
}

/**
 * What the run puts back itself on every outcome (EC-397): the camera, the story's step and time, an engine animation
 * that played before (stopped for the run, played again). The document (the tree, every checkpoint level) is the
 * runner's to put back (`restores`: plugin › Commands › Effects).
 */
async function saveScene(host: TaskHost) {
  const { engine } = host;
  const camera: Camera.Snapshot | undefined = engine.canvas3d?.camera.getSnapshot();
  const snapshots = engine.managers.snapshot;
  const current = snapshots.state.current;
  const time = snapshots.state.currentAnimationTimeMs;
  const animation = engine.managers.animation;
  const played = animation.isAnimating && !animation.isAnimatingStateTransition ? animation.getSnapshot() : undefined;
  if (played) await animation.stop();
  // `final`: the run's end (an engine animation played again); before the run (a sampled Auto-crop) the view only
  return async (final = true) => {
    if (played && final) {
      const def = animation.animations.find((a) => a.name === played.state.params.current);
      if (def) await animation.play(def, played.current?.paramValues ?? {});
    }
    if (current) {
      snapshots.setCurrent(current);
      if (time) snapshots.setSnapshotAnimationFrame(time, false);
    } else snapshots.clearCurrent();
    // the story's model reads the engine's list again: its current step the one put back (`?.`: the model is typed as always there,
    // a plugin composed without the snapshots feature has none)
    host.ctx.models.snapshots?.sync();
    if (camera) engine.canvas3d?.requestCameraReset({ snapshot: camera, durationMs: 0 });
  };
}

/** Renders and encodes the animation; the result's file is the encoder's whole output (held in memory, EC-400). */
export async function runVideo(
  host: TaskHost,
  encoders: ComposedEncoders,
  args: VideoExportArgs,
  signal: AbortSignal,
  progress: Progress,
): Promise<VideoResult> {
  const { ctx, engine } = host;
  const { plan, backend, r, encoderArgs, frame, crop } = await planned(host, encoders, args);
  const transparent = plan.codec === 'vp9' && args.encoding?.alpha === 'keep';
  const align = alignmentOf(backend, plan.codec);
  let config = { width: plan.width, height: plan.height, fps: plan.fps };
  let { values } = await encoderFor(backend, config, encoderArgs, plan.format, plan.codec);
  // the clock first: held by another run, refused before anything is prepared (the pass, the scene)
  if (ctx.clock.held) throw codedError('struct.video.busy', 'Another run is rendering frame by frame');
  const stepper = ctx.clock.hold();
  let restore: ((final?: boolean) => Promise<void>) | undefined;
  let encoder: VideoRendererSession | undefined;
  // each frame's wait for its scene bounded (`config.video.frameTimeoutMs`), never settle's 30 s default silently
  const timeoutMs = ctx.config.video?.frameTimeoutMs ?? VideoDefaults.frameTimeoutMs;
  let frameCrop: ImageRequest['crop'] = crop;
  // the region encoded's sides before an encoder's alignment cut them: the plan's, or a fitted box's
  let cut = plan.rounded;
  try {
    restore = await saveScene(host);
    frameCrop = crop;
    if (r.later) {
      progress(0, r.frames, 'Fitting the crop');
      frameCrop = await fittedCrop(host, r, frame, stepper, signal, timeoutMs);
      // the person's view put back before the run
      await restore(false);
      const fitted = frameRegion(frame.width, frame.height, frameCrop, align);
      // a fitted box spanning an odd side of the frame is cut there (its edge): said after the run
      if (fitted.rounded) {
        const { width, height } = frameRegion(frame.width, frame.height, frameCrop);
        cut = { width, height };
      }
      config = { width: fitted.width, height: fitted.height, fps: plan.fps };
      ({ values } = await encoderFor(backend, config, encoderArgs, plan.format, plan.codec));
    }
    const renderer = await ctx.models.export.frames({
      ...r.frame,
      crop: frameCrop,
      format: 'rgba',
      ...(transparent ? { transparent: true } : {}),
      align,
    });
    if (renderer.width !== config.width || renderer.height !== config.height)
      throw codedError('struct.video.failed', `The frames are ${renderer.width} × ${renderer.height}, not the plan's`);
    encoder = await backend.create(config, values);
    progress(0, r.frames, `Rendering frame 1 of ${r.frames}`);
    await r.task.start();
    const dt = 1000 / r.fps;
    // the held clock starts at a whole millisecond; each frame's time from the start (never a sum of steps), to the
    // microsecond: the same times on every run (EC-309)
    const t0 = stepper.time;
    for (let i = 0; i < r.frames; i++) {
      if (signal.aborted) throw new DOMException('Aborted', 'AbortError');
      const time = t0 + Math.round((i * 1e6) / r.fps) / 1000;
      await r.task.frame?.(i, r.frames, time);
      await stepper.step(time - stepper.time, signal, { timeoutMs });
      if (!engine.canvas3d) throw codedError('struct.video.context-lost', 'The view was lost while rendering');
      const px = await renderer.frame(signal);
      await encoder.addFrame(px, i / r.fps, Math.min(dt, (r.frames - i) * dt) / 1000);
      progress(i + 1, r.frames, `Rendering frame ${Math.min(i + 2, r.frames)} of ${r.frames}`);
    }
    progress(r.frames, r.frames, 'Finishing the file');
    const out = await encoder.finalize();
    const name = plan.name.replace(/\.[^.]+$/, `.${out.extension}`);
    return {
      file: { name, bytes: out.data, type: out.mimeType },
      width: config.width,
      height: config.height,
      frames: r.frames,
      seconds: r.frames / r.fps,
      bytes: out.data.byteLength,
      codec: plan.codec,
      ...(cut ? { rounded: cut } : {}),
      // the region encoded where it is a crop (a fitted Auto-crop's known only now)
      ...(frameCrop !== 'none'
        ? { region: asCrop(frameRegion(frame.width, frame.height, frameCrop, align), frame.width, frame.height) }
        : {}),
    };
  } catch (e) {
    if (signal.aborted) throw e;
    throw isCodedError(e)
      ? e
      : codedError('struct.video.failed', `The video could not be made: ${message(e)}`, undefined, e);
  } finally {
    // every outcome: what plays stopped, the encoder disposed (nothing saved), the clock released, the scene restored
    const steps: (() => unknown)[] = [
      () => r.task.stop(),
      () => encoder?.dispose(),
      () => stepper.release(),
      () => restore?.(),
    ];
    for (const s of steps) {
      try {
        await s();
      } catch (e) {
        // said, never over the run's own outcome
        ctx.report({
          code: 'struct.video.restore-failed',
          severity: 'warning',
          message: `Not put back: ${message(e)}`,
        });
      }
    }
  }
}
