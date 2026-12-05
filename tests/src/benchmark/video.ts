/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';
import type { ImagePass, ImageProps } from '@molstar/graphics/canvas3d/passes/image';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { BallAndStickRepresentationProvider } from '@molstar/graphics/repr/structure/representation/ball-and-stick';
import { CartoonRepresentationProvider } from '@molstar/graphics/repr/structure/representation/cartoon';
import { RuntimeContext } from '@molstar/core/task';
import { PixelData } from '@molstar/core/util/image';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { VideoResult } from '@molstar/video-export-extension/backend';
import { MediabunnyBackend } from '@molstar/video-export-extension/backends/mediabunny';
import { ALL_FORMATS, BufferSource, Input, VideoSampleSink } from 'mediabunny';
import { structureRepr } from '../visual/scenes/structure.js';
import { type BenchmarkCase, type PathRun, waitForGpu } from './framework.js';
import { getScene, getStructure, type RenderInput, rotateCamera } from './render.js';

// A video export's frame by stage, as `encodeVideoAnimation` draws it: the canvas ticked without drawing
// (`manualDraw`), then the screenshot helper's image pass (`ViewportScreenshotHelper.createPass`: multi-sampling on,
// `reuseOcclusion` off) read back by `getImageData` and added to a Mediabunny encoder. The stages wrap the pass's own
// calls: `prepare` (every render prepares), `samples` (the rest of `render`, the GPU done), `read` (the rest of
// `getImageData`: the image to straight alpha and read back), `encode` (`addFrame` awaited) and `finalize` (the
// encoder's flush and the container), each per frame. A note compares the last frame read with `readRenderTarget`
// and `PixelData.divideByAlpha` on the CPU (the bytes that differ, by how much at most), another the video's first
// frame decoded with the frame encoded (how far the color channels are off: the codec's loss, and any color space
// mistaken on the way). With `canvas` (WebGPU) the frames are taken from a canvas on the device
// (`ImagePass.getVideoFrame`), not read back: `read` is the copy into it and the frame made, and a note compares a
// frame of it with the one read back.

const Frames = 30;
const Fps = 30;
const Size = { width: 1920, height: 1080 };

type VideoInput = RenderInput & {
  /** multi-sample level of the image pass (`undefined`: the screenshot helper's, 4 with float targets, else 2) */
  readonly sampleLevel?: number;
  /** multi-sampling off in the image pass */
  readonly noSamples?: boolean;
  /** the first sample's SSAO reused by the others (`MultiSampleProps.reuseOcclusion`; the screenshot helper's: off) */
  readonly reuseOcclusion?: boolean;
  /** the video's size (default 1920x1080) */
  readonly videoSize?: { readonly width: number; readonly height: number };
  /** frames read back but not encoded */
  readonly noEncode?: boolean;
  /**
   * no wait for the GPU after the samples (as the export: the stages then not apart, the frame's time the export's);
   * else waited, its time the `wait` stage (on WebGPU about 3 ms of the queue's latency above the GPU's work)
   */
  readonly noWait?: boolean;
  /** a transparent background: the image divided by alpha */
  readonly transparent?: boolean;
  /**
   * frames taken from a canvas on the device (`ImagePass.getVideoFrame`: WebGPU), not read back; `'auto'` where the
   * context is WebGPU, else read back (as the export does)
   */
  readonly canvas?: boolean | 'auto';
  /**
   * each frame's add to the encoder awaited after the next frame rendered (the queue at most one frame): rendering
   * overlapped with encoding; else awaited at once, as the export does
   */
  readonly overlap?: boolean;
  /** the encoder's settings over the defaults (the Mediabunny backend's: container, codec and its params) */
  readonly encoder?: {
    readonly container?: string;
    readonly codec?: string;
    readonly params?: Record<string, unknown>;
  };
  /** the video a part of the frame (`encodeVideoAnimation`'s viewport: top-left origin), its size the video's */
  readonly crop?: { readonly x: number; readonly y: number; readonly width: number; readonly height: number };
};

let pass: { id: string; pass: ImagePass } | undefined;

function getPass(id: string, canvas3d: Canvas3D, input: VideoInput) {
  if (pass?.id === id) return pass.pass;
  const { floatRenderTarget } = canvas3d.graphics.capabilities;
  const c = canvas3d.props;
  const props: Partial<ImageProps> = {
    transparentBackground: !!input.transparent,
    multiSample: {
      ...c.multiSample,
      mode: input.noSamples ? 'off' : 'on',
      sampleLevel: input.sampleLevel ?? (floatRenderTarget ? 4 : 2),
      reuseOcclusion: !!input.reuseOcclusion,
    },
    postprocessing: c.postprocessing,
    marking: { ...c.marking },
    clipGhost: c.clipGhost,
  };
  pass = { id, pass: canvas3d.getImagePass(props) };
  return pass.pass;
}

async function createEncoder(
  size: { readonly width: number; readonly height: number },
  settings: VideoInput['encoder'],
) {
  const config = { width: size.width, height: size.height, fps: Fps };
  const params = await MediabunnyBackend.getParams(
    config,
    settings?.container ? { container: settings.container } : {},
  );
  const values = PD.getDefaultValues(params);
  if (settings?.codec || settings?.params) {
    const name = settings.codec ?? values.codec.name;
    const codec = params.codec as PD.Mapped<any>;
    const option = codec.map(name);
    if (!option) throw new Error(`no ${name} encoder in this browser at ${size.width}x${size.height}`);
    const defaults = option.defaultValue as Record<string, unknown>;
    values.codec = { name, params: { ...defaults, ...settings.params } };
  }
  const p = values.codec.params;
  const rate = p.rate.name === 'bitrate' ? `${p.rate.params.bitrate} Mbps` : p.rate.name;
  const codec = `${values.container}/${values.codec.name}, ${rate}, ${p.latencyMode ?? 'quality'}, ${p.hardwareAcceleration}`;
  return { encoder: await MediabunnyBackend.create(config, values), codec };
}

/** A video frame's pixels as rgba8, rows top to bottom */
async function getFrameBytes(frame: VideoFrame) {
  const bytes = new Uint8ClampedArray(frame.codedWidth * frame.codedHeight * 4);
  await frame.copyTo(bytes, { format: 'RGBA' });
  return bytes;
}

/** Every how many frames one is compared decoded against encoded (`compareFrames`) */
const CompareEvery = 5;

/**
 * The video's frames decoded against the frames encoded (`frames`, by index: every `CompareEvery`th): how far the
 * color channels are off on average and at most, and the PSNR over them (the codec's loss, and any color space
 * mistaken on the way); the file's size
 */
async function compareFrames(video: VideoResult, frames: ReadonlyMap<number, Uint8ClampedArray>) {
  const input = new Input({ source: new BufferSource(video.data), formats: ALL_FORMATS });
  try {
    const track = await input.getPrimaryVideoTrack();
    if (!track) return 'no video track decoded';
    let sum = 0;
    let squares = 0;
    let count = 0;
    let max = 0;
    let index = 0;
    for await (const sample of new VideoSampleSink(track).samples()) {
      try {
        const frame = frames.get(index++);
        if (!frame) continue;
        const decoded = new Uint8Array(frame.length);
        await sample.copyTo(decoded, { format: 'RGBA' });
        for (let i = 0; i < decoded.length; i += 4) {
          for (let c = 0; c < 3; ++c) {
            const d = Math.abs(decoded[i + c] - frame[i + c]);
            sum += d;
            squares += d * d;
            if (d > max) max = d;
          }
        }
        count += (decoded.length / 4) * 3;
      } finally {
        sample.close();
      }
    }
    const psnr = squares > 0 ? 10 * Math.log10((255 * 255) / (squares / count)) : Infinity;
    const mb = video.data.byteLength / 1e6;
    return `${frames.size} frames decoded: color channels off by ${(sum / count).toFixed(2)} on average, ${max} at most, PSNR ${psnr.toFixed(2)} dB; the file ${mb.toFixed(2)} MB`;
  } finally {
    input.dispose();
  }
}

async function exportFrames(id: string, graphics: GraphicsContext, input: VideoInput): Promise<PathRun> {
  const canvas3d = await getScene(id, graphics, input);
  const imagePass = getPass(id, canvas3d, input);
  const size = input.videoSize ?? Size;
  const { encoder, codec } = input.noEncode
    ? { encoder: undefined, codec: 'none' }
    : await createEncoder(input.crop ?? size, input.encoder);
  const canvas = input.canvas === 'auto' ? graphics.capabilities.backend === 'webgpu' : !!input.canvas;

  // `samples` the render's own work (the CPU, the commands submitted), `wait` the wait for the GPU after it
  const ms = { tick: 0, prepare: 0, samples: 0, wait: 0, read: 0, encode: 0, finalize: 0 };
  // the frames compared decoded against encoded (every `CompareEvery`th), as bytes or as frames to read after
  const compared = new Map<number, Uint8ClampedArray>();
  const comparedFrames = new Map<number, VideoFrame>();
  let video: VideoResult | undefined;
  const prepare = imagePass.prepare;
  // what `getImageData` and `getVideoFrame` render with (private: `render` holds the targets around it, the reads do
  // themselves)
  const timed = imagePass as unknown as { renderUnreleased: (runtime: RuntimeContext) => Promise<void> };
  const render = timed.renderUnreleased;
  let prepareMs = 0;
  let renderMs = 0;
  let waitMs = 0;
  imagePass.prepare = async function () {
    const t = performance.now();
    await prepare.call(this);
    prepareMs += performance.now() - t;
  };
  timed.renderUnreleased = async function (runtime) {
    const t = performance.now();
    await render.call(this, runtime);
    const tw = performance.now();
    // the samples' GPU work counted here, not in the read that would wait for it; not with `noWait` (the export's
    // own pace: it waits for nothing there)
    if (!input.noWait) await waitForGpu(graphics);
    renderMs += performance.now() - t;
    waitMs += performance.now() - tw;
  };
  try {
    // the last frame's add to the encoder, awaited before the next one's (`overlap`) or at once
    let pending: Promise<void> | undefined;
    for (let i = 0; i < Frames; ++i) {
      const t0 = performance.now();
      rotateCamera(canvas3d);
      canvas3d.tick(now(), { isSynchronous: true, manualDraw: true });
      const t1 = performance.now();
      prepareMs = renderMs = waitMs = 0;
      let t2: number;
      if (canvas) {
        const frame = await imagePass.getVideoFrame(RuntimeContext.Synchronous, size.width, size.height, input.crop, {
          timestamp: Math.trunc((i / Fps) * 1e6),
          duration: Math.trunc(1e6 / Fps),
        });
        if (!frame) throw new Error('no video frame from a canvas on this context');
        t2 = performance.now();
        // the compared frames' bytes for the decode's note, outside the stages
        if (i % CompareEvery === 0 && encoder) comparedFrames.set(i, frame.clone());
        // with `overlap` the last frame's add awaited here, after this frame rendered: the queue at most one frame
        await pending;
        if (encoder) pending = Promise.resolve(encoder.addVideoFrame!(frame, i / Fps, 1 / Fps));
        else frame.close();
      } else {
        const image = await imagePass.getImageData(RuntimeContext.Synchronous, size.width, size.height);
        t2 = performance.now();
        // the encoder may take the bytes' buffer
        if (i % CompareEvery === 0 && encoder) compared.set(i, image.data.slice());
        await pending;
        pending = encoder && Promise.resolve(encoder.addFrame(image.data, i / Fps, 1 / Fps));
      }
      if (!input.overlap) {
        await pending;
        pending = undefined;
      }
      const t3 = performance.now();
      ms.tick += t1 - t0;
      ms.prepare += prepareMs;
      ms.samples += renderMs - prepareMs - waitMs;
      ms.wait += waitMs;
      ms.read += t2 - t1 - renderMs;
      ms.encode += t3 - t2;
    }
    const t = performance.now();
    await pending;
    video = await encoder?.finalize();
    ms.finalize = performance.now() - t;
  } finally {
    imagePass.prepare = prepare;
    timed.renderUnreleased = render;
    await encoder?.dispose();
  }
  for (const [i, frame] of comparedFrames) {
    compared.set(i, await getFrameBytes(frame));
    frame.close();
  }
  // a canvas's frame against the frame read back: the same image (orientation, channels, the copy)
  let canvasNote: string | undefined;
  if (canvas) {
    const frame = await imagePass.getVideoFrame(RuntimeContext.Synchronous, size.width, size.height, input.crop, {
      timestamp: 0,
    });
    const bytes = await getFrameBytes(frame!);
    frame!.close();
    // a crop the camera's on the canvas, cut from the whole frame read back
    const read = await imagePass.getImageData(RuntimeContext.Synchronous, size.width, size.height, input.crop);
    let differ = 0;
    let maxDiff = 0;
    for (let i = 0; i < bytes.length; ++i) {
      const d = Math.abs(bytes[i] - read.data[i]);
      if (d > 0) differ += 1;
      if (d > maxDiff) maxDiff = d;
    }
    canvasNote = `the canvas's frame against the frame read back: ${differ} of ${bytes.length} bytes differ, by ${maxDiff} at most`;
  }
  const image = await imagePass.getImageData(RuntimeContext.Synchronous, size.width, size.height);
  const old = await graphics.readRenderTarget(imagePass.colorTarget, 0, 0, size.width, size.height);
  PixelData.divideByAlpha(PixelData.create(old, size.width, size.height));
  let differ = 0;
  let maxDiff = 0;
  for (let i = 0; i < old.length; ++i) {
    const d = Math.abs(old[i] - image.data[i]);
    if (d > 0) differ += 1;
    if (d > maxDiff) maxDiff = d;
  }
  const { multiSample } = imagePass.props;
  return {
    stages: Object.entries(ms).map(([label, total]) => ({ label, ms: total / Frames })),
    triangles: 0,
    notes: [
      `per frame of ${Frames} at ${(input.crop ?? size).width}x${(input.crop ?? size).height}, ${codec}`,
      `multi-sampling ${multiSample.mode}, level ${multiSample.sampleLevel}, SSAO ${multiSample.reuseOcclusion ? 'of the first sample' : 'per sample'}`,
      `against the CPU division: ${differ} of ${old.length} bytes differ, by ${maxDiff} at most`,
      ...(canvasNote ? [canvasNote] : []),
      ...(video && compared.size ? [await compareFrames(video, compared)] : []),
    ],
  };
}

function videoCase(id: string, description: string, input: Partial<VideoInput> = {}): BenchmarkCase<VideoInput> {
  const path = (graphics: GraphicsContext, i: VideoInput) => exportFrames(id, graphics, i);
  return {
    id,
    description,
    setup: async () => {
      const s = await getStructure();
      return {
        size: Size,
        // 7qpd as cartoon and ball-and-stick, the default postprocessing (SSAO, SMAA)
        scene: (g) =>
          Promise.all([
            structureRepr(g, CartoonRepresentationProvider, s, {}),
            structureRepr(g, BallAndStickRepresentationProvider, s, {}),
          ]),
        ...input,
      };
    },
    // a canvas on the device WebGPU's alone (`GraphicsContext.createCanvasOutput`)
    paths: input.canvas === true ? { webgpu: path } : { webgl: path, webgpu: path },
  };
}

export const VideoCases: BenchmarkCase<any>[] = [
  videoCase('video/1080p', 'video export at 1080p with the screenshot defaults (multi-sampling level 4)'),
  videoCase('video/1080p-level-2', 'video export at 1080p, multi-sampling level 2', { sampleLevel: 2 }),
  videoCase('video/1080p-reuse-occlusion', 'video export at 1080p, multi-sampling level 4, SSAO of the first sample', {
    reuseOcclusion: true,
  }),
  videoCase(
    'video/1080p-level-2-reuse-occlusion',
    'video export at 1080p, multi-sampling level 2, SSAO of the first sample',
    {
      sampleLevel: 2,
      reuseOcclusion: true,
    },
  ),
  videoCase('video/1080p-no-samples', 'video export at 1080p, multi-sampling off', { noSamples: true }),
  videoCase('video/1080p-no-encode', 'video export at 1080p, frames read back but not encoded', { noEncode: true }),
  videoCase('video/1080p-transparent', 'video export at 1080p, a transparent background (divided by alpha)', {
    transparent: true,
  }),
  videoCase(
    'video/1080p-canvas',
    'video export at 1080p with the screenshot defaults, the frames from a canvas on the device, no readback (WebGPU)',
    { canvas: true },
  ),
  videoCase('video/1080p-level-2-canvas', 'video export at 1080p, multi-sampling level 2, the frames from a canvas', {
    sampleLevel: 2,
    canvas: true,
  }),
  videoCase('video/720p-crop-canvas', 'video export of a 1280x720 part of a 1080p frame, the frames from a canvas', {
    canvas: true,
    crop: { x: 200, y: 100, width: 1280, height: 720 },
  }),
];

/**
 * The settings' sweep (`--filter 'video-sweep/*'`, not in `video/*`): each setting alone against the defaults, the
 * frames as the export takes them (from a canvas on WebGPU, read back on WebGL): the sample level, then the encoder's
 * latency, hardware preference, quality preset and codec; each with its ms by stage, the file's size and the PSNR of
 * every fifth frame decoded
 */
export const VideoSweepCases: BenchmarkCase<any>[] = [
  ...[0, 1, 2, 3, 4].map((level) =>
    videoCase(`video-sweep/level-${level}`, `video export at 1080p, multi-sampling level ${level}`, {
      canvas: 'auto',
      ...(level === 0 ? { noSamples: true } : { sampleLevel: level }),
    }),
  ),
  // the live view's quality while it moves (temporal multi-sampling adds samples only when still: one a frame, SMAA):
  // the fastest export at it, by codec (hardware where there is one)
  ...[
    ['mp4', 'avc'],
    ['webm', 'vp9'],
    ['mp4', 'hevc'],
    ['mp4', 'av1'],
  ].map(([container, codec]) =>
    videoCase(`video-sweep/live-${codec}`, `video export at 1080p at the live view's quality (one sample), ${codec}`, {
      canvas: 'auto',
      noSamples: true,
      encoder: { container, codec },
    }),
  ),
  videoCase('video-sweep/live-no-encode', "video export at 1080p at the live view's quality, frames not encoded", {
    canvas: 'auto',
    noSamples: true,
    noEncode: true,
  }),
  // the export's own pace: no wait for the GPU between the stages (the frame's time what an export takes)
  ...[0, 2, 4].map((level) =>
    videoCase(`video-sweep/level-${level}-no-wait`, `video export at 1080p, level ${level}, no wait for the GPU`, {
      canvas: 'auto',
      noWait: true,
      ...(level === 0 ? { noSamples: true } : { sampleLevel: level }),
    }),
  ),
  // 4K, at the export's pace: rendering and encoding about four times 1080p's, overlapped or not
  ...[2, 4].flatMap((level) =>
    [false, true].map((overlap) =>
      videoCase(
        `video-sweep/4k-level-${level}${overlap ? '-overlap' : ''}`,
        `video export at 3840x2160, level ${level}${overlap ? ', rendering while the last frame encodes' : ''}`,
        { canvas: 'auto', noWait: true, sampleLevel: level, overlap, videoSize: { width: 3840, height: 2160 } },
      ),
    ),
  ),
  // 8K, level 2, at the export's pace: avc (its hardware encoders reach about 4K: may be unavailable) and av1
  ...[
    ['mp4', 'avc'],
    ['mp4', 'av1'],
    ['mp4', 'hevc'],
    ['webm', 'vp9'],
  ].flatMap(([container, codec]) =>
    [false, true].map((overlap) =>
      videoCase(
        `video-sweep/8k-${codec}${overlap ? '-overlap' : ''}`,
        `video export at 7680x4320, level 2, ${codec}${overlap ? ', rendering while the last frame encodes' : ''}`,
        {
          canvas: 'auto',
          noWait: true,
          sampleLevel: 2,
          overlap,
          videoSize: { width: 7680, height: 4320 },
          encoder: { container, codec },
        },
      ),
    ),
  ),
  videoCase('video-sweep/overlap', 'video export at 1080p, rendering the next frame while the last one encodes', {
    canvas: 'auto',
    overlap: true,
  }),
  videoCase('video-sweep/overlap-level-2', 'video export at 1080p, level 2, rendering while the last frame encodes', {
    canvas: 'auto',
    sampleLevel: 2,
    overlap: true,
  }),
  videoCase('video-sweep/realtime', 'video export at 1080p, the encoder in realtime mode', {
    canvas: 'auto',
    encoder: { params: { latencyMode: 'realtime' } },
  }),
  ...(['prefer-hardware', 'prefer-software'] as const).map((hardwareAcceleration) =>
    videoCase(`video-sweep/${hardwareAcceleration}`, `video export at 1080p, the encoder's ${hardwareAcceleration}`, {
      canvas: 'auto',
      encoder: { params: { hardwareAcceleration } },
    }),
  ),
  ...(['low', 'medium', 'very-high'] as const).map((rate) =>
    videoCase(`video-sweep/quality-${rate}`, `video export at 1080p, the quality preset ${rate}`, {
      canvas: 'auto',
      encoder: { params: { rate: { name: rate, params: {} } } },
    }),
  ),
  ...[
    ['mp4', 'hevc'],
    ['webm', 'vp9'],
    ['mp4', 'av1'],
  ].map(([container, codec]) =>
    videoCase(`video-sweep/${container}-${codec}`, `video export at 1080p, ${codec} in ${container}`, {
      canvas: 'auto',
      encoder: { container, codec },
    }),
  ),
];
