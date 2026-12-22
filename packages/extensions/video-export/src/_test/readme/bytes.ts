/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { H264WasmBackend } from '@molstar/video-export-extension/backends/h264-wasm';
import { encodeFrames } from '@molstar/video-export-extension/frames';

/** Frames as RGBA bytes, encoded where there is no WebCodecs (Node): H.264 in WebAssembly. */
export function encodePixels(frames: Uint8Array[], width: number, height: number) {
  return encodeFrames({
    width,
    height,
    fps: 10,
    count: frames.length,
    backend: H264WasmBackend,
    frame: ({ index }) => frames[index],
  });
}
