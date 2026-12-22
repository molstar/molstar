/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Bundled in the consumer and run in a browser: a canvas encoded through the packed frames entry and decoded again.

import { encodeFrames, openVideo, type EncodedVideo, type FrameSource } from '@molstar/video-export-extension/frames';
import { ALL_FORMATS, BufferSource, Input, VideoSampleSink } from 'mediabunny';

const [width, height, fps, count] = [160, 90, 30, 20];
const canvas = document.createElement('canvas');
canvas.width = width;
canvas.height = height;
const context = canvas.getContext('2d')!;

/** The frame's index as five blocks, white for a set bit. */
function draw(index: number): FrameSource {
  for (let bit = 0; bit < 5; bit++) {
    context.fillStyle = (index >> bit) & 1 ? '#fff' : '#000';
    context.fillRect(bit * 32, 0, 32, height);
  }
  return canvas;
}

async function read(video: EncodedVideo) {
  const input = new Input({ source: new BufferSource(video.data), formats: ALL_FORMATS });
  const track = (await input.getPrimaryVideoTrack())!;
  const reader = new OffscreenCanvas(width, height).getContext('2d', { willReadFrequently: true })!;
  const frames: number[] = [];
  for await (const sample of new VideoSampleSink(track).samples()) {
    sample.draw(reader, 0, 0);
    sample.close();
    let index = 0;
    for (let bit = 0; bit < 5; bit++)
      if (reader.getImageData(bit * 32 + 16, height / 2, 1, 1).data[0] > 128) index |= 1 << bit;
    frames.push(index);
  }
  const size = [await track.getDisplayWidth(), await track.getDisplayHeight()];
  const seconds = await input.computeDuration();
  input.dispose();
  return { type: video.mimeType, size, frames, seconds };
}

async function run() {
  // WebM: every Chromium encodes VP8, H.264 only some
  const options = { width, height, fps, format: 'webm' } as const;
  const asked = await encodeFrames({ ...options, count, frame: ({ index }) => draw(index) });
  const video = await openVideo(options);
  for (let i = 0; i < count; i++) void video.add(draw(i));
  const added = await video.finish();
  await video.dispose();
  return [await read(asked), await read(added)];
}

declare global {
  interface Window {
    runFrames: typeof run;
  }
}
window.runFrames = run;
