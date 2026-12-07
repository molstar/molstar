/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Video export's Struct* shapes (the package's `_spec`, Commands): its ids, `video.export`'s and `video.encoders`'
// args and results, the defaults (`config.video`, each a setting), the model the viewer part reads. No engine and no
// encoder here: the stubs and the viewer part import this module only.

import type { ReadonlyState } from '@molstar/core/reactive';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructFile } from '@molstar/struct-plugin';
import type { ImageRequest } from '@molstar/struct-plugin/features/export/plan';

export { AnimationOutputId, VideoCommandIds, VideoExportId } from './ids.js';

/** The four tasks (Animation's first four); an engine animation is `animation:<name>` (Other). */
export type VideoTask = 'spin' | 'rock' | 'story' | 'trajectory';
export const VideoTasks: readonly (readonly [VideoTask, string])[] = [
  ['spin', 'Spin'],
  ['rock', 'Rock'],
  ['story', 'Story'],
  ['trajectory', 'Trajectory'],
];

/** A rotation's axis in the view: up (a turntable), right, forward, or a vector in camera space. */
export type VideoAxis = 'up' | 'right' | 'forward' | { readonly x: number; readonly y: number; readonly z: number };

export interface SpinParams {
  /** 1–10. */
  readonly turns?: number;
  readonly axis?: VideoAxis;
  /** Seen from above (the axis's tip): counter-clockwise (default) or clockwise. */
  readonly direction?: 'ccw' | 'cw';
}

export interface RockParams {
  /** ± degrees (default 10). */
  readonly angle?: number;
  /** 1–10. */
  readonly swings?: number;
  readonly axis?: VideoAxis;
}

export interface StoryParams {
  /** The whole story (each step its duration, its transition played) or the current step's transition. */
  readonly steps?: 'all' | 'current';
}

export interface TrajectoryParams {
  /** A frame per video frame (Length = frames ÷ fps), or a Length the frames fill. */
  readonly pacing?: 'frame' | 'length';
  readonly mode?: 'once' | 'loop' | 'palindrome';
  readonly direction?: 'forward' | 'backward';
  /** A structure's ref, or every structure with frames (default). */
  readonly structure?: string;
}

export type VideoFormat = 'mp4' | 'webm' | 'mov' | 'mkv';
export type VideoCodec = 'avc' | 'hevc' | 'vp8' | 'vp9' | 'av1' | 'prores';
export type VideoQuality = 'low' | 'medium' | 'high' | 'very-high' | 'bitrate';

export const VideoFormats: readonly (readonly [VideoFormat, string])[] = [
  ['mp4', 'MP4'],
  ['webm', 'WebM'],
  ['mov', 'MOV'],
  ['mkv', 'MKV'],
];
export const VideoCodecs: readonly (readonly [VideoCodec, string])[] = [
  ['avc', 'H.264'],
  ['hevc', 'H.265'],
  ['vp8', 'VP8'],
  ['vp9', 'VP9'],
  ['av1', 'AV1'],
  ['prores', 'ProRes'],
];
export const VideoQualities: readonly (readonly [VideoQuality, string])[] = [
  ['low', 'Low'],
  ['medium', 'Medium'],
  ['high', 'High'],
  ['very-high', 'Very high'],
  ['bitrate', 'Custom bitrate'],
];

/** Encoding › the folded rows: the codec, a custom bitrate, and Advanced (v5's), each optional. */
export interface VideoEncoding {
  /** The format's default (H.264 for MP4, else the first that encodes). */
  readonly codec?: VideoCodec;
  /** Mbps, with Quality: Custom bitrate (8). */
  readonly bitrate?: number;
  readonly bitrateMode?: 'variable' | 'constant';
  /** Seconds (2). */
  readonly keyFrameInterval?: number;
  readonly hardwareAcceleration?: 'no-preference' | 'prefer-hardware' | 'prefer-software';
  /** A full codec string (a profile and level); empty: automatic. */
  readonly profile?: string;
  /** VP9 in WebM or MKV only (EC-395). */
  readonly alpha?: 'discard' | 'keep';
  /** The H.264 WASM encoder's (10–51, 18): Quality's place where that encoder is composed. */
  readonly quantization?: number;
}

/** The shared frame's request (viewer › Export, Outputs): size, crop and overlays; default the export model's. */
export type VideoFrame = Partial<Pick<ImageRequest, 'size' | 'crop' | 'overlays'>>;

/** `video.export`'s args. */
export interface VideoExportArgs {
  /** A task or `animation:<name>`; default by what is loaded (Story, else Trajectory, else Spin). */
  readonly animation?: VideoTask | `animation:${string}`;
  /** The animation's own params (`SpinParams`, `RockParams`, …; an engine animation's values). */
  readonly params?: object;
  /** Seconds: the task's length (Spin, Rock, a Trajectory's Length pacing; required where it has none, EC-393). */
  readonly length?: number;
  /** 1–120 (30). */
  readonly fps?: number;
  readonly format?: VideoFormat;
  readonly quality?: VideoQuality;
  readonly encoding?: VideoEncoding;
  /** The file's name without its extension; default `<entries>_<animation>`. */
  readonly name?: string;
  readonly frame?: VideoFrame;
}

/** A region of the frame, fractions of it. */
export interface VideoRegion {
  readonly x: number;
  readonly y: number;
  readonly width: number;
  readonly height: number;
}

/** `video.export`'s dry run: what Render would make, or a refusal (thrown, as `export.image`'s). */
export interface VideoPlan {
  readonly width: number;
  readonly height: number;
  readonly frames: number;
  readonly seconds: number;
  readonly fps: number;
  readonly format: VideoFormat;
  readonly codec: VideoCodec;
  readonly animation: string;
  /** The frame's sides before an encoder's even sides cut them (the whole frame's odd side, EC-394). */
  readonly rounded?: { readonly width: number; readonly height: number };
  /** Encoded by the MP4 fallback (H.264 in software, the WASM encoder): the browser's cannot at the size, or none. */
  readonly software?: true;
  /** In the fallback, what the person set that it has no equivalent for ("bitrate"): said on the output line. */
  readonly unused?: readonly string[];
  /**
   * A drawn crop every frame; Auto-crop's, the box every frame fits (a Spin's or a Rock's sphere, a story's or a
   * trajectory's sampled frames); else the whole frame (another animation's Auto-crop, EC-396).
   */
  readonly crop: 'drawn' | 'auto' | 'whole';
  /** An Auto-crop known when the run starts (a story's, a trajectory's, a turn's with overlays): at most this size. */
  readonly upTo?: true;
  /** The region encoded where it is a crop (a drawn one, a turn's Auto-crop), fractions of the frame. */
  readonly region?: VideoRegion;
  /** The story has narration, not recorded (EC-401). */
  readonly silent?: boolean;
  /** The file's name with its extension. */
  readonly name: string;
}

/** `video.export`'s result: the file (its bytes, kept by the model for Save again until cleared, EC-400). */
export interface VideoResult {
  readonly file: StructFile;
  readonly width: number;
  readonly height: number;
  readonly frames: number;
  readonly seconds: number;
  readonly bytes: number;
  /** The codec encoded. */
  readonly codec?: VideoCodec;
  /** The region encoded's sides before an encoder's even sides cut them (a fitted box's known only now, EC-394). */
  readonly rounded?: { readonly width: number; readonly height: number };
  /** The region encoded where it is a crop (a fitted Auto-crop's as the run fitted it), fractions of the frame. */
  readonly region?: VideoRegion;
}

/** `video.encoders`' args: the size and rate to check at. */
export interface EncodersArgs {
  readonly width: number;
  readonly height: number;
  readonly fps: number;
}

/** A format and codec this platform encodes at a size and rate, or why not. */
export interface EncoderOption {
  readonly format: VideoFormat;
  readonly codec: VideoCodec;
  readonly label: string;
  readonly ok: boolean;
  readonly reason?: string;
}

/** `video.encoders`' result: the options, or the reason no encoder exists (EC-197). */
export interface EncodersResult {
  readonly backend: string;
  readonly options: readonly EncoderOption[];
  /** Why nothing encodes here ("This browser cannot encode video", EC-197). */
  readonly reason?: string;
  /** The backend's own quality row (the WASM encoder's Quantization) instead of Quality. */
  readonly quantization?: boolean;
}

/** An animation Animation's select lists: a task or an engine animation, greyed with its reason (EC-392). */
export interface AnimationOption {
  readonly id: string;
  readonly label: string;
  /** One of the four (else Other). */
  readonly task: boolean;
  readonly reason?: string;
  /** Its own length in seconds, none: Length asked for (EC-393). */
  readonly seconds?: number;
}

/** `plugin.models.ext['video-export'].video`: what the Animation side reads. */
export interface VideoModel {
  /** The animations, each with whether it can play now. */
  readonly animations: ReadonlyState<readonly AnimationOption[]>;
  /** The default animation by what is loaded (Story, else Trajectory, else Spin). */
  readonly defaultAnimation: ReadonlyState<string>;
  /** The last file rendered, until cleared, the next Render or the viewer goes (EC-400). */
  readonly last: ReadonlyState<VideoResult | undefined>;
  clear(): void;
  /** An engine animation's own params (Other: `animation:<name>`), its form; none for a task. */
  paramsOf(id: string): PD.Params | undefined;
  /** `video.export`'s args with the defaults (`config.video.defaults`) under them. */
  withDefaults(args: VideoExportArgs): VideoExportArgs;
}

/** `config.video` (plugin › Configuration, Extensions' areas): video export's defaults, each a setting. */
export interface VideoConfig {
  /** `video.export`'s args' defaults (one key a row); a command's own args win. */
  readonly defaults?: VideoExportArgs;
  /** 18,000 (10 min at 30 fps): the file is held in memory until saved. */
  readonly maxFrames?: number;
  /** 10,000: how long a frame waits for its scene (a story's step, a trajectory's frame) before the run fails. */
  readonly frameTimeoutMs?: number;
}

declare module '@molstar/struct-plugin/config' {
  interface ExtensionConfigs {
    video: VideoConfig;
  }
}

/** The defaults (the package's `_spec`, Defaults). */
export const VideoDefaults = {
  fps: 30,
  format: 'mp4' as VideoFormat,
  quality: 'high' as VideoQuality,
  maxFrames: 18_000,
  frameTimeoutMs: 10_000,
  spin: { turns: 1, seconds: 4, axis: 'up' as VideoAxis, direction: 'ccw' as const },
  rock: { angle: 10, swings: 1, seconds: 4, axis: 'up' as VideoAxis },
  bitrate: 8,
  keyFrameInterval: 2,
};

/** The file's name: `<entries>_<animation>` cleaned, the format's extension. */
export function videoFileName(base: string, format: VideoFormat): string {
  const name = base.trim().replace(/[\\/:*?"<>|\s]+/g, '_') || 'molstar_video';
  return `${name}.${format}`;
}
