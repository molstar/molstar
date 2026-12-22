/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A video's settings as a backend's values (the package's `_spec`, Frames): the format, codec and quality an app
// chooses, by the backend's kind. Shared by the frames entry and the Struct* run; nothing of either here.

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { resolveVideoParams, type VideoRendererBackend, type VideoRendererConfig } from './backend.js';

export type VideoFormat = 'mp4' | 'webm' | 'mov' | 'mkv';
export type VideoCodec = 'avc' | 'hevc' | 'vp8' | 'vp9' | 'av1' | 'prores';
export type VideoQuality = 'low' | 'medium' | 'high' | 'very-high' | 'bitrate';

/** The rest of the encoder's settings, each the backend's own default where left out. */
export interface VideoSettings {
  /** Mbps, in the quality's place. */
  readonly bitrate?: number;
  readonly bitrateMode?: 'variable' | 'constant';
  /** Seconds. */
  readonly keyFrameInterval?: number;
  /** `'auto'`: a hardware encoder where the device has one for the codec. */
  readonly hardwareAcceleration?: 'auto' | 'no-preference' | 'prefer-hardware' | 'prefer-software';
  /** A full codec string (a profile and level). */
  readonly profile?: string;
  /** Transparency kept: VP9 in WebM or MKV only. */
  readonly alpha?: 'discard' | 'keep';
  /** The H.264 WASM encoder's own (10–51, lower keeps more detail), in the quality's place. */
  readonly quantization?: number;
}

export interface VideoChoice {
  readonly format: VideoFormat;
  readonly codec?: VideoCodec;
  readonly quality: VideoQuality;
  readonly settings?: VideoSettings;
}

/** The quality presets as the H.264 WASM encoder's quantization (lower keeps more detail; 18 its default). */
export const SoftwareQuantization = { low: 28, medium: 23, high: 18, 'very-high': 14 } as const;

export type BackendKind = 'containers' | 'quantized' | 'plain';

/**
 * A backend's kind by its params: `containers` (the WebCodecs one: formats and codecs), `quantized` (the H.264 WASM
 * encoder: its quantization in the quality's place, MP4 and H.264 only), or `plain` (a custom one: its own defaults).
 */
export async function backendKind(backend: VideoRendererBackend, config: VideoRendererConfig): Promise<BackendKind> {
  const params = await backend.getParams(config, {});
  return 'container' in params ? 'containers' : 'quantization' in params ? 'quantized' : 'plain';
}

/** Whether H.264 or H.265, which take even sides (most players need them). */
export const takesEvenSides = (codec: VideoCodec | undefined) => codec === 'avc' || codec === 'hevc';

/** `values` without the undefined ones: those are the backend's defaults. */
const given = (values: Record<string, unknown>) =>
  Object.fromEntries(Object.entries(values).filter(([, v]) => v !== undefined));

/**
 * The backend's values for `choice` at `config`, checked (`resolveVideoParams`: a refusal is the backend's own
 * reason), and the codec when none is given: H.264 for MP4 (refused where it cannot encode, never another), else the
 * format's first that encodes.
 */
export async function chosenValues(
  backend: VideoRendererBackend,
  config: VideoRendererConfig,
  choice: VideoChoice,
  kind?: BackendKind,
): Promise<{ values: Record<string, unknown>; codec: VideoCodec; format: VideoFormat }> {
  const { format, quality, settings: s = {} } = choice;
  kind ??= await backendKind(backend, config);
  if (kind === 'plain')
    return { values: await resolveVideoParams(backend, config, {}), codec: choice.codec ?? 'avc', format };
  if (kind === 'quantized') {
    if (format !== 'mp4' || (choice.codec && choice.codec !== 'avc'))
      throw new Error(`${backend.name} encodes MP4 (H.264) only`);
    const quantization = s.quantization ?? SoftwareQuantization[quality === 'bitrate' ? 'high' : quality];
    return { values: await resolveVideoParams(backend, config, { quantization }), codec: 'avc', format };
  }
  const params = await backend.getParams(config, { container: format });
  // MP4 is H.264 unless another codec is chosen: never the format's next codec silently
  const codec = (choice.codec ??
    (format === 'mp4' ? 'avc' : undefined) ??
    (params.codec as PD.Mapped<PD.NamedParams<unknown>> | undefined)?.defaultValue?.name ??
    'avc') as VideoCodec;
  const codecParams = given({
    rate: {
      name: quality,
      params: quality === 'bitrate' ? given({ bitrate: s.bitrate, mode: s.bitrateMode }) : {},
    },
    hardwareAcceleration: s.hardwareAcceleration,
    fullCodecString: s.profile,
    keyFrameInterval: codec !== 'prores' ? s.keyFrameInterval : undefined,
    alpha: codec === 'vp9' && (format === 'webm' || format === 'mkv') ? s.alpha : undefined,
  });
  const values = await resolveVideoParams(backend, config, {
    container: format,
    codec: { name: codec, params: codecParams },
  });
  return { values, codec, format };
}

/** What was chosen that a backend of `kind` has no equivalent for, by name: said, never dropped silently. */
export function unusedSettings(
  kind: BackendKind,
  codec: VideoCodec,
  quality: VideoQuality | undefined,
  s: VideoSettings = {},
): string[] {
  const has = (key: keyof VideoSettings) => s[key] !== undefined;
  const containers = kind === 'containers';
  const byBitrate = quality === 'bitrate' || has('bitrate');
  const preset = quality !== undefined && quality !== 'bitrate';
  const rows: [string, boolean][] = [
    // a bitrate or a quantization given is meant over a preset
    ['quality', preset && (kind === 'plain' || (containers ? byBitrate : has('quantization')))],
    ['bitrate', byBitrate && !containers],
    ['bitrate mode', has('bitrateMode') && !(containers && byBitrate)],
    ['keyframe interval', has('keyFrameInterval') && (!containers || codec === 'prores')],
    ['codec profile', !!s.profile && !containers],
    // software is what the H.264 WASM encoder is; no preference is kept by any
    ['hardware acceleration', !containers && isPreference(s, kind)],
    ['transparency', kind === 'plain' && s.alpha === 'keep'],
    ['quantization', has('quantization') && kind !== 'quantized'],
  ];
  return rows.filter(([, unused]) => unused).map(([name]) => name);
}
const isPreference = ({ hardwareAcceleration: h }: VideoSettings, kind: BackendKind) =>
  h === 'prefer-hardware' || (h === 'prefer-software' && kind === 'plain');
