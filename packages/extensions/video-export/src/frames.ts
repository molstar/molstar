/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Frames to a video file (the package's `_spec`, Frames), for an app that has frames of its own: no plugin, no viewer,
// no engine. `encodeFrames` asks for each frame; `openVideo` takes them from a loop that is the caller's (the classic
// export's and the Struct* run's).

import {
  resolveVideoParams,
  type VideoRendererBackend,
  type VideoRendererConfig,
  type VideoRendererSession,
  type VideoResult,
} from './backend.js';
import {
  backendKind,
  chosenValues,
  takesEvenSides,
  unusedSettings,
  type VideoCodec,
  type VideoFormat,
  type VideoQuality,
  type VideoSettings,
} from './settings.js';

export type { VideoRendererBackend, VideoResult } from './backend.js';
export type { VideoCodec, VideoFormat, VideoQuality, VideoSettings } from './settings.js';

/** A backend, or its loader (kept lazy: `() => import(…).then((m) => m.H264WasmBackend)`). */
export type VideoBackendOption = VideoRendererBackend | (() => Promise<VideoRendererBackend>);

/**
 * A frame, of the video's size:
 * - a canvas or an `ImageBitmap`, read when it is given (a WebGL or WebGPU canvas is given in the task that drew it);
 *   it stays the caller's: an `ImageBitmap` made for the frame is closed by who made it, or by `encodeFrames` with
 *   `closeFrames`
 * - a `VideoFrame`, which is closed
 * - bytes: RGBA, rows top to bottom, straight alpha. The encoder may take their buffer (transferred, the array
 *   empty after), so each frame is an array of its own, or a copy (`bytes.slice()`)
 */
export type FrameSource =
  | HTMLCanvasElement
  | OffscreenCanvas
  | ImageBitmap
  | VideoFrame
  | Uint8Array
  | Uint8ClampedArray;

export interface VideoOptions {
  /** Pixels; H.264 and H.265 take even sides. */
  readonly width: number;
  readonly height: number;
  /** Frames a second (30). */
  readonly fps?: number;
  /** The file (`'mp4'`); refused where the backend cannot be asked for one. */
  readonly format?: VideoFormat;
  /** Where left out: H.264 for MP4, VP9 where transparency is kept, else the format's first the backend encodes. */
  readonly codec?: VideoCodec;
  /** (`'high'`; `'bitrate'` where `settings.bitrate` is given.) */
  readonly quality?: VideoQuality;
  readonly settings?: VideoSettings;
  /** The encoder: Mediabunny's (WebCodecs) where left out, loaded at the first use. */
  readonly backend?: VideoBackendOption;
  /** The backend's own values (its `getParams`), in place of the format, codec, quality and settings (not both). */
  readonly backendParams?: Record<string, any>;
}

/** The file, and what was chosen that its encoder has no equivalent for (`VideoWriter.unused`), if anything. */
export interface EncodedVideo extends VideoResult {
  readonly unused?: readonly string[];
}

/** A video being made: its frames added one after another. */
export interface VideoWriter {
  /** Whether a `VideoFrame` or a canvas goes to the encoder as it is; else it is read back. */
  readonly takesVideoFrames: boolean;
  /** The chosen settings the encoder has no equivalent for, by name ("bitrate", "codec profile"). */
  readonly unused: readonly string[];
  /**
   * The next frame, shown for `duration` seconds (1 / fps); the frame `i` is shown at `i / fps`, `i` counted at the
   * call. Await it to keep the encoder's pace; calls that overlap are encoded in their order, each frame held until its
   * turn (a canvas is read at the call, bytes must stay as they are). A frame that fails to encode ends the video.
   */
  add(frame: FrameSource, duration?: number): Promise<void>;
  /** The file, once every frame added is encoded. */
  finish(): Promise<EncodedVideo>;
  /** Frees the encoder, on every outcome: after `finish`, or in its place (nothing is kept, what waits is refused). */
  dispose(): Promise<void>;
}

/** The frame asked for. */
export interface FrameRequest {
  readonly index: number;
  /** Seconds from the video's start. */
  readonly time: number;
  /** Whether a `VideoFrame` or a canvas goes to the encoder as it is (`VideoWriter`): bytes else save a copy. */
  readonly takesVideoFrames: boolean;
}

export interface EncodeFramesOptions extends VideoOptions {
  /** How many frames. */
  readonly count: number;
  /** Draws a frame; asked in order, the next once the last is encoded. */
  readonly frame: (at: FrameRequest) => FrameSource | Promise<FrameSource>;
  /**
   * The frames are handed over: an `ImageBitmap` is closed once it is encoded, or on whatever ends the video. Without
   * it (the default) `frame`'s bitmaps are the app's to close.
   */
  readonly closeFrames?: boolean;
  /** After each frame, and before the first (0); awaited, so it may let the page paint. */
  readonly onProgress?: (done: number, count: number) => void | Promise<void>;
  /** Stops it at any time, a wait for a frame or the encoder too, with the signal's reason; no file. */
  readonly signal?: AbortSignal;
}

/** Encodes `count` frames of the app's own as a video file. */
export async function encodeFrames(options: EncodeFramesOptions): Promise<EncodedVideo> {
  const { count, frame, closeFrames, onProgress, signal } = options;
  if (!Number.isInteger(count) || count <= 0) throw new Error('The frame count must be a positive integer.');
  signal?.throwIfAborted();
  const fps = options.fps ?? DefaultFps;
  const stop = ending();
  const onAbort = () => stop.end(signal!.reason);
  signal?.addEventListener('abort', onAbort, { once: true });
  const release = (source: FrameSource) => {
    if ((closeFrames || isVideoFrame(source)) && 'close' in source) source.close();
  };
  let video: VideoWriter | undefined;
  try {
    video = await stop.orEnd(openVideo(options), (late) => void late.dispose());
    await stop.orEnd(onProgress?.(0, count));
    for (let index = 0; index < count; index++) {
      signal?.throwIfAborted();
      const at = { index, time: index / fps, takesVideoFrames: video.takesVideoFrames };
      // one that comes after the stop is let go
      const source = await stop.orEnd(frame(at), release);
      try {
        await stop.orEnd(video.add(source));
      } finally {
        // an `ImageBitmap` handed over: a canvas and bytes have nothing to close, `add` closed a `VideoFrame`
        if (!isVideoFrame(source)) release(source);
      }
      await stop.orEnd(onProgress?.(index + 1, count));
    }
    signal?.throwIfAborted();
    return await stop.orEnd(video.finish());
  } finally {
    signal?.removeEventListener('abort', onAbort);
    const closing = video?.dispose();
    // an encoder that no longer answers may not close either: a stop does not wait for it
    if (signal?.aborted) closing?.catch(() => {});
    else await closing;
  }
}

/** Waits that something else may end: `orEnd` gives `wait`'s result, or fails once `end` is called. */
function ending() {
  let ended = false;
  let end!: (reason: unknown) => void;
  const over = new Promise<never>((_, reject) => {
    end = (reason) => {
      ended = true;
      reject(reason);
    };
  });
  over.catch(() => {});
  return {
    end,
    /** `late` gets a result that comes after the end. */
    async orEnd<T>(wait: T | PromiseLike<T>, late?: (result: Awaited<T>) => void): Promise<Awaited<T>> {
      const result = Promise.resolve(wait).then((r) => {
        if (ended) late?.(r as Awaited<T>);
        return r as Awaited<T>;
      });
      result.catch(() => {});
      return Promise.race([result, over]);
    },
  };
}

const DefaultFps = 30;

/** A video to add frames to, its settings checked: a refusal comes before any frame. */
export async function openVideo(options: VideoOptions): Promise<VideoWriter> {
  const { width, height, fps = DefaultFps } = options;
  if (![width, height].every((v) => Number.isInteger(v) && v > 0))
    throw new Error('Video dimensions must be positive integers.');
  if (!Number.isFinite(fps) || fps <= 0) throw new Error('Frame rate must be positive.');
  const backend = await loadBackend(options.backend);
  const config = { width, height, fps };
  if (options.backendParams && (options.format || options.codec || options.quality || options.settings))
    throw new Error('Give backendParams, or a format, codec, quality and settings, not both');
  const { values, unused } = options.backendParams
    ? { values: await resolveVideoParams(backend, config, options.backendParams), unused: [] }
    : await valuesOf(backend, config, options);
  return writer(await backend.create(config, values), config, unused);
}

async function loadBackend(option: VideoBackendOption | undefined): Promise<VideoRendererBackend> {
  // a chunk of its own: an app's start carries no encoder
  if (!option) return (await import('./backends/mediabunny.js')).MediabunnyBackend;
  return typeof option === 'function' ? await option() : option;
}

async function valuesOf(backend: VideoRendererBackend, config: VideoRendererConfig, options: VideoOptions) {
  const { format = 'mp4', settings } = options;
  // the codec that keeps transparency, where that is asked and the format has it
  const codec = options.codec ?? (settings?.alpha === 'keep' && keepsAlpha(format) ? 'vp9' : undefined);
  const chosen = async (config: VideoRendererConfig) => {
    const kind = await backendKind(backend, config);
    // what the file is cannot be asked of a backend with no formats: refused, not found out at the end
    if (kind === 'plain')
      for (const key of ['format', 'codec'] as const)
        if (options[key]) throw new Error(`${backend.name} takes no ${key}: give its own values (backendParams)`);
    // a bitrate given is meant
    const byBitrate = kind === 'containers' && settings?.bitrate !== undefined;
    const quality = byBitrate ? 'bitrate' : (options.quality ?? 'high');
    const r = await chosenValues(backend, config, { format, codec, quality, settings }, kind);
    if (kind !== 'plain' && settings?.alpha === 'keep' && !(r.codec === 'vp9' && keepsAlpha(format)))
      throw new Error('Transparency is kept by VP9 in WebM or MKV only');
    return { values: r.values, unused: unusedSettings(kind, r.codec, options.quality, settings) };
  };
  try {
    return await chosen(config);
  } catch (e) {
    const { width, height } = config;
    const odd = (width % 2 || height % 2) && takesEvenSides(codec ?? (format === 'mp4' ? 'avc' : undefined));
    // the side is the reason only where the same encodes at even ones
    const even = { ...config, width: width + (width % 2), height: height + (height % 2) };
    const encodes = (c: VideoRendererConfig) =>
      chosen(c).then(
        () => true,
        () => false,
      );
    if (odd && (await encodes(even)))
      throw new Error(`H.264 and H.265 take even sides, not ${width} × ${height}`, { cause: e });
    throw e;
  }
}

const keepsAlpha = (format: VideoFormat) => format === 'webm' || format === 'mkv';

const isBytes = (source: FrameSource): source is Uint8Array | Uint8ClampedArray => ArrayBuffer.isView(source);
// by shape: the classes are not there in every environment (Node)
const isVideoFrame = (source: FrameSource): source is VideoFrame => 'displayWidth' in source;

const sizeOf = (source: Exclude<FrameSource, Uint8Array | Uint8ClampedArray>): [number, number] =>
  isVideoFrame(source) ? [source.displayWidth, source.displayHeight] : [source.width, source.height];

/**
 * Refuses a WebGPU canvas whose device was lost: it is blank from then on, with no error of its own. The loss is known
 * a moment after it happens.
 */
function deviceCheck() {
  type Device = { lost: Promise<{ message: string }> };
  type Context = { getConfiguration?(): { device?: Device } | null } | null;
  const devices = new Map<Device, string | undefined>();
  return (source: FrameSource) => {
    if (!('getContext' in source)) return;
    // the canvas's own context where it is a WebGPU one, null where it is another
    const device = (source.getContext('webgpu' as '2d') as unknown as Context)?.getConfiguration?.()?.device;
    if (!device) return;
    if (!devices.has(device)) {
      devices.set(device, undefined);
      device.lost.then(({ message }) => devices.set(device, message || 'no reason given'));
    }
    const lost = devices.get(device);
    if (lost !== undefined) throw new Error(`The canvas's WebGPU device was lost: ${lost}`);
  };
}

function writer(session: VideoRendererSession, config: VideoRendererConfig, unused: readonly string[]): VideoWriter {
  const { width, height, fps } = config;
  let index = 0;
  let finished = false;
  let disposed = false;
  let reader: OffscreenCanvasRenderingContext2D | undefined;
  const gone = ending();
  const checkDevice = deviceCheck();

  const checkSize = (w: number, h: number) => {
    if (w !== width || h !== height) throw new Error(`A frame is ${w} × ${h}, the video ${width} × ${height}`);
  };
  const checkBytes = (bytes: Uint8Array | Uint8ClampedArray) => {
    if (bytes.length === width * height * 4) return;
    // a transferred buffer reads as empty
    if (!bytes.length)
      throw new Error(
        "A frame's bytes are empty: the encoder took their buffer with an earlier frame. Give each frame an array of its own, or a copy (`bytes.slice()`)",
      );
    throw new Error(`A frame is ${bytes.length} bytes, not ${width} × ${height} RGBA`);
  };
  /** The image's RGBA, straight alpha, for an encoder that takes bytes only. */
  const readBack = (image: CanvasImageSource) => {
    if (typeof OffscreenCanvas === 'undefined')
      throw new Error('This environment cannot read an image back: give the frames as bytes');
    reader ??= new OffscreenCanvas(width, height).getContext('2d', { willReadFrequently: true })!;
    reader.clearRect(0, 0, width, height);
    reader.drawImage(image, 0, 0);
    return reader.getImageData(0, 0, width, height).data;
  };

  // the frames are encoded one after another, in the order of the calls; one that fails ends the video
  let last: Promise<void> = Promise.resolve();
  const inTurn = (encode: () => Promise<void> | void, drop?: () => void) => {
    const turn = last.then(
      () => {
        if (!disposed) return encode();
        drop?.();
        throw new Error('The video was disposed');
      },
      (e) => {
        drop?.();
        throw e;
      },
    );
    last = turn;
    // the caller has the turn's own promise; `finish` tells the failure too
    turn.catch(() => {});
    return turn;
  };

  const add = (source: FrameSource, duration: number): Promise<void> => {
    if (isBytes(source)) {
      checkBytes(source);
      const time = index++ / fps;
      return inTurn(() => {
        checkBytes(source);
        return session.addFrame(source, time, duration);
      });
    }
    // a closed one has no size
    if (isVideoFrame(source) && !source.displayWidth) throw new Error('A frame was closed before it was given');
    checkSize(...sizeOf(source));
    checkDevice(source);
    // the picture is taken now, not at its turn: a canvas is drawn again for the next frame
    let frame: VideoFrame | undefined;
    if (isVideoFrame(source)) frame = source;
    else if (session.addVideoFrame && typeof VideoFrame !== 'undefined') {
      const init = { timestamp: Math.trunc((index / fps) * 1e6), duration: Math.trunc(duration * 1e6) || undefined };
      frame = new VideoFrame(source, init);
    }
    if (session.addVideoFrame && frame) {
      const time = index++ / fps;
      // the session closes it
      return inTurn(
        () => session.addVideoFrame!(frame, time, duration),
        // the caller's is closed by `add`
        () => {
          if (frame !== source) frame.close();
        },
      );
    }
    const pixels = readBack(source);
    frame?.close();
    const time = index++ / fps;
    return inTurn(() => session.addFrame(pixels, time, duration));
  };

  return {
    takesVideoFrames: !!session.addVideoFrame,
    unused,
    async add(source, duration = 1 / fps) {
      try {
        if (finished) throw new Error('The video is finished: it takes no more frames');
        if (disposed) throw new Error('The video was disposed');
        await gone.orEnd(add(source, duration));
      } catch (e) {
        // refused, or failed: closed as one encoded is (closing twice is nothing)
        if (isVideoFrame(source)) source.close();
        throw e;
      }
    },
    async finish() {
      finished = true;
      await gone.orEnd(last);
      return { ...(await gone.orEnd(session.finalize())), ...(unused.length ? { unused } : {}) };
    },
    async dispose() {
      if (disposed) return;
      disposed = true;
      gone.end(new Error('The video was disposed'));
      await session.dispose();
    },
  };
}
