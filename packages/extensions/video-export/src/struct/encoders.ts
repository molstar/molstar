/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The encoder side of a run (the package's `_spec`, Encoders): `video.export`'s format, quality and Encoding as the
// composed backend's values, over the frames entry's `chosenValues` with Struct*'s defaults; `video.encoders`' listing.
// The backend loads here, a chunk of its own (Lazy).

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { VideoRendererBackend, VideoRendererConfig } from '../backend.js';
import type { VideoBackendOption } from '../frames.js';
import { backendKind, chosenValues, takesEvenSides } from '../settings.js';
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
export type BackendOption = VideoBackendOption;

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
 * `mediabunny`, a chunk of its own); the MP4 fallback only the one given (the H.264 WASM encoder is opt-in: a bundle
 * that composes none carries none). A load that fails is not kept: the next use loads again.
 */
export function composedEncoders(
  options: { backend?: BackendOption; fallback?: BackendOption } = {},
): ComposedEncoders {
  const fallback = options.fallback ? loaderOf(options.fallback) : undefined;
  return {
    backend: once(
      options.backend
        ? loaderOf(options.backend)
        : () => import('../backends/mediabunny.js').then((m) => m.MediabunnyBackend),
    ),
    ...(fallback ? { fallback: once(fallback) } : {}),
  };
}

/** Even sides for H.264 and H.265 (most players need them), the backend's own alignment else (EC-394). */
export function alignmentOf(backend: VideoRendererBackend, codec: VideoCodec): number {
  return Math.max(backend.dimensionAlignment, takesEvenSides(codec) ? 2 : 1);
}

/** The run's encoder settings: the format, the codec, the quality and Encoding's rows. */
export interface EncoderChoice {
  readonly format: VideoFormat;
  readonly codec?: VideoCodec;
  readonly quality: VideoQuality;
  readonly encoding?: VideoEncoding;
}

/**
 * The backend's values for `choice` at `config`, checked (`chosenValues`), what is left out Struct*'s default
 * (Quantization in Quality's place where the backend has it).
 */
export function backendValues(backend: VideoRendererBackend, config: VideoRendererConfig, choice: EncoderChoice) {
  const { format, codec, quality, encoding: e = {} } = choice;
  return chosenValues(backend, config, {
    format,
    codec,
    quality,
    settings: {
      bitrate: e.bitrate ?? VideoDefaults.bitrate,
      bitrateMode: e.bitrateMode ?? 'variable',
      keyFrameInterval: e.keyFrameInterval ?? VideoDefaults.keyFrameInterval,
      hardwareAcceleration: e.hardwareAcceleration ?? 'no-preference',
      profile: e.profile ?? '',
      alpha: e.alpha ?? 'discard',
      quantization: e.quantization ?? 18,
    },
  });
}

const labelOf = (format: VideoFormat, codec: VideoCodec) =>
  `${format.toUpperCase()} (${VideoCodecs.find(([c]) => c === codec)?.[1] ?? codec})`;

const message = (e: unknown) => (e instanceof Error ? e.message : String(e));

/** `video.encoders`: each format and codec the backend offers at `config`, each with whether it encodes and why not. */
export async function listEncoders(
  backend: VideoRendererBackend,
  config: VideoRendererConfig,
): Promise<EncodersResult> {
  let kind: Awaited<ReturnType<typeof backendKind>>;
  try {
    kind = await backendKind(backend, config);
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
