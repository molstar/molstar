/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { encodeFrames } from '@molstar/video-export-extension/frames';

/** Four seconds of a canvas the app draws itself, as an MP4 file. */
export async function recordCanvas(
  canvas: HTMLCanvasElement,
  draw: (seconds: number) => void,
  onProgress?: (done: number, count: number) => void,
  signal?: AbortSignal,
) {
  const video = await encodeFrames({
    width: canvas.width,
    height: canvas.height,
    fps: 30,
    count: 120,
    quality: 'high',
    frame: ({ time }) => {
      draw(time);
      return canvas;
    },
    onProgress,
    signal,
  });
  return new File([video.data], `turn.${video.extension}`, { type: video.mimeType });
}
