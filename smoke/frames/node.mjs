/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The frames entry of the packed video export with core alone installed (Node): it encodes; an entry whose peers are
// missing fails naming one.

import assert from 'node:assert/strict';
import { encodeFrames } from '@molstar/video-export-extension/frames';

const missing =
  /Cannot find package '(@molstar\/(engine|engine-headless|graphics|plugin-ui-v5|struct-plugin|struct-viewer|ui)|react)'/;
const Package = '@molstar/video-export-extension';
for (const entry of ['', '/ui', '/controls', '/encoder', '/headless', '/struct-viewer'])
  await assert.rejects(import(`${Package}${entry}`), { code: 'ERR_MODULE_NOT_FOUND', message: missing }, entry);
// the Struct* plugin part is a stub: its peers are needed when it loads
const { VideoExport } = await import(`${Package}/struct-plugin`);
await assert.rejects(VideoExport.load(), { code: 'ERR_MODULE_NOT_FOUND', message: missing });

// last: the encoder's module takes over Node's uncaught errors, an assertion's text among them
const { H264WasmBackend } = await import(`${Package}/backends/h264-wasm`);
const [width, height] = [64, 48];
const video = await encodeFrames({
  width,
  height,
  fps: 10,
  count: 5,
  backend: H264WasmBackend,
  frame: ({ index }) => new Uint8Array(width * height * 4).fill(40 * index),
});
assert.equal(video.extension, 'mp4');
assert.equal(new TextDecoder().decode(video.data.subarray(4, 8)), 'ftyp');
console.log('Frames entry in Node passed: a video encoded, the other entries name their missing peers');
