/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The declarations an app of its own frames reads (`tsc`, strict, the declarations checked too): what an app writes
// type-checks, and no declaration names a package it has not installed.

import type { VideoRendererBackend } from '@molstar/video-export-extension/backend';
import { H264WasmBackend } from '@molstar/video-export-extension/backends/h264-wasm';
import { MediabunnyBackend } from '@molstar/video-export-extension/backends/mediabunny';
import { type EncodedVideo, encodeFrames, openVideo, type VideoOptions } from '@molstar/video-export-extension/frames';

const options: VideoOptions = { width: 64, height: 48, fps: 30, format: 'webm', settings: { bitrate: 5 } };
export const backends: VideoRendererBackend[] = [H264WasmBackend, MediabunnyBackend];

export function fromCanvas(canvas: HTMLCanvasElement, signal: AbortSignal): Promise<EncodedVideo> {
  return encodeFrames({ ...options, count: 2, signal, frame: () => canvas, onProgress: (done: number) => void done });
}

export async function fromPixels(frames: Uint8ClampedArray[]): Promise<Blob> {
  const video = await openVideo({ ...options, backend: async () => H264WasmBackend });
  for (const pixels of frames) await video.add(pixels, 0.1);
  const { data, mimeType, unused } = await video.finish();
  await video.dispose();
  return new Blob([data], { type: unused?.length ? '' : mimeType });
}

// @ts-expect-error a frame is a picture, not a number
export const wrong = () => encodeFrames({ ...options, count: 1, frame: () => 1 });
