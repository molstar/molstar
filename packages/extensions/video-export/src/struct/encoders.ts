/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The encoder side of a run (the package's `_spec`, Encoders): `video.export`'s format, quality and Encoding as the
// composed backend's values (the WebCodecs one's container and codec, the WASM one's Quantization), checked by the
// package's `resolveVideoParams`; `video.encoders`' listing. The backend loads here, a chunk of its own (Lazy).

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { resolveVideoParams, type VideoRendererBackend, type VideoRendererConfig } from '../backend.js';
import {
  type EncoderOption,
  type EncodersResult,
  type VideoCodec,
  VideoCodecs,
  VideoDefaults,
  type VideoEncoding,
  type VideoFormat,
  type VideoQuality,
} from './types.js';

/** What a composition gives (`videoExport({ backend })`): a backend, or its loader; default the WebCodecs one. */
export type BackendOption = VideoRendererBackend | (() => Promise<VideoRendererBackend>);

/** The composed encoders, each loaded once at its first use: the backend and the MP4 fallback, if any. */
export interface ComposedEncoders {
  readonly backend: () => Promise<VideoRendererBackend>;
  /** An H.264 encoder for an MP4 the backend cannot encode as H.264 (at the size, or at all). */
  readonly fallback?: () => Promise<VideoRendererBackend>;
}

/** Loaded once; a load that fails is dropped, so the next use loads again (a chunk refused by a flaky network). */
const once = (load: () => Promise<VideoRendererBackend>) => {
  let loaded: Promise<VideoRendererBackend> | undefined;
  return () =>
    (loaded ??= load().catch((e: unknown) => {
      loaded = undefined;
      throw e;
    }));
};
const loaderOf = (option: BackendOption) => (typeof option === 'function' ? option : () => Promise.resolve(option));

/**
 * The composition's encoders (the package's `_spec`, Encoders): the backend (the WebCodecs one by default:
 * `mediabunny`, a chunk of its own); the MP4 fallback the one given, else the H.264 WASM encoder where the backend is
 * the default one (a chunk of its own, loaded only when an MP4 needs it), none with `false` or a backend of the
 * composition's own. A load that fails is not kept: the next use loads again.
 */
export function composedEncoders(
  options: { backend?: BackendOption; fallback?: BackendOption | false } = {},
): ComposedEncoders {
  const fallback =
    options.fallback === false
      ? undefined
      : options.fallback
        ? loaderOf(options.fallback)
        : options.backend
          ? undefined
          : () => import('../backends/h264-wasm.js').then((m) => m.H264WasmBackend);
  return {
    backend: once(
      options.backend
        ? loaderOf(options.backend)
        : () => import('../backends/mediabunny.js').then((m) => m.MediabunnyBackend),
    ),
    ...(fallback ? { fallback: once(fallback) } : {}),
  };
}

/**
 * A backend's kind by its params: `containers` (the WebCodecs one: formats and codecs), `quantized` (the H.264 WASM
 * encoder: its Quantization in Quality's place, MP4 and H.264 only), or `plain` (a custom one: its own defaults).
 */
async function kindOf(backend: VideoRendererBackend, config: VideoRendererConfig) {
  const params = await backend.getParams(config, {});
  return 'container' in params ? 'containers' : 'quantization' in params ? 'quantized' : 'plain';
}

/** Even sides for H.264 and H.265 (most players need them), the backend's own alignment else (EC-394). */
export function alignmentOf(backend: VideoRendererBackend, codec: VideoCodec): number {
  return Math.max(backend.dimensionAlignment, codec === 'avc' || codec === 'hevc' ? 2 : 1);
}

/** The run's encoder settings: the format, the codec, the quality and Encoding's rows. */
export interface EncoderChoice {
  readonly format: VideoFormat;
  readonly codec?: VideoCodec;
  readonly quality: VideoQuality;
  readonly encoding?: VideoEncoding;
}

/**
 * The backend's values for `choice` at `config`, checked (`resolveVideoParams`): a refusal names the codec's reason,
 * and the codec when none is given: H.264 for MP4 (refused where it cannot encode, never another), else the format's
 * first that encodes.
 */
export async function backendValues(
  backend: VideoRendererBackend,
  config: VideoRendererConfig,
  choice: EncoderChoice,
): Promise<{ values: Record<string, unknown>; codec: VideoCodec; format: VideoFormat }> {
  const e = choice.encoding ?? {};
  const kind = await kindOf(backend, config);
  if (kind === 'plain')
    return {
      values: await resolveVideoParams(backend, config, {}),
      codec: choice.codec ?? 'avc',
      format: choice.format,
    };
  if (kind === 'quantized') {
    if (choice.format !== 'mp4' || (choice.codec && choice.codec !== 'avc'))
      throw new Error(`${backend.name} encodes MP4 (H.264) only`);
    const values = await resolveVideoParams(backend, config, { quantization: e.quantization ?? 18 });
    return { values, codec: 'avc', format: 'mp4' };
  }
  const rate =
    choice.quality === 'bitrate'
      ? {
          name: 'bitrate',
          params: { bitrate: e.bitrate ?? VideoDefaults.bitrate, mode: e.bitrateMode ?? 'variable' },
        }
      : { name: choice.quality, params: {} };
  const params = await backend.getParams(config, { container: choice.format });
  // MP4 is H.264 unless another codec is chosen: never the format's next codec silently (Encoders)
  const codec = (choice.codec ??
    (choice.format === 'mp4' ? 'avc' : undefined) ??
    (params.codec as PD.Mapped<PD.NamedParams<unknown>> | undefined)?.defaultValue?.name ??
    'avc') as VideoCodec;
  const codecParams = {
    rate,
    hardwareAcceleration: e.hardwareAcceleration ?? 'no-preference',
    fullCodecString: e.profile ?? '',
    ...(codec !== 'prores' ? { keyFrameInterval: e.keyFrameInterval ?? VideoDefaults.keyFrameInterval } : {}),
    ...(codec === 'vp9' && (choice.format === 'webm' || choice.format === 'mkv')
      ? { alpha: e.alpha ?? 'discard' }
      : {}),
  };
  const values = await resolveVideoParams(backend, config, {
    container: choice.format,
    codec: { name: codec, params: codecParams },
  });
  return { values, codec, format: choice.format };
}

const labelOf = (format: VideoFormat, codec: VideoCodec) =>
  `${format.toUpperCase()} (${VideoCodecs.find(([c]) => c === codec)?.[1] ?? codec})`;

const message = (e: unknown) => (e instanceof Error ? e.message : String(e));

/** `video.encoders`: each format and codec the backend offers at `config`, each with whether it encodes and why not. */
export async function listEncoders(
  backend: VideoRendererBackend,
  config: VideoRendererConfig,
): Promise<EncodersResult> {
  let kind: Awaited<ReturnType<typeof kindOf>>;
  try {
    kind = await kindOf(backend, config);
  } catch {
    return { backend: backend.name, options: [], reason: 'This browser cannot encode video' };
  }
  if (kind !== 'containers') {
    const reason = await backend.validate(config, kind === 'quantized' ? { quantization: 18 } : {});
    return {
      backend: backend.name,
      ...(kind === 'quantized' ? { quantization: true } : {}),
      options: [
        { format: 'mp4', codec: 'avc', label: labelOf('mp4', 'avc'), ok: !reason, ...(reason ? { reason } : {}) },
      ],
    };
  }
  const first = await backend.getParams(config, {});
  const formats = ((first.container as PD.Select<string> | undefined)?.options ?? []).map(([f]) => f as VideoFormat);
  const options: EncoderOption[] = [];
  for (const format of formats) {
    const params = await backend.getParams(config, { container: format });
    const codecs = ((params.codec as PD.Mapped<PD.NamedParams<unknown>> | undefined)?.select.options ?? []).map(
      ([c]) => c as VideoCodec,
    );
    for (const codec of codecs) {
      try {
        await backendValues(backend, config, { format, codec, quality: 'high' });
        options.push({ format, codec, label: labelOf(format, codec), ok: true });
      } catch (e) {
        options.push({ format, codec, label: labelOf(format, codec), ok: false, reason: message(e) });
      }
    }
  }
  return {
    backend: backend.name,
    options,
    ...(options.some((o) => o.ok) ? {} : { reason: 'This browser cannot encode video' }),
  };
}
