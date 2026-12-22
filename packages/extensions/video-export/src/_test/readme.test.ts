/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { ALL_FORMATS, BufferSource, EncodedPacketSink, Input } from 'mediabunny';
import { describe, expect, it, vi } from 'vitest';
import type { VideoRendererSession } from '../backend.js';
import { MediabunnyBackend } from '../backends/mediabunny.js';
import { encodePixels } from './readme/bytes.js';
import { recordCanvas } from './readme/canvas.js';

// The README's examples are `readme/`'s files, run here: the canvas one with the WebCodecs encoder replaced (none in
// Node), the bytes one for real.

const text = (path: string) => readFileSync(new URL(path, import.meta.url), 'utf8');

describe("the README's examples", () => {
  it("are the test's files", () => {
    const blocks = [...text('../../README.md').matchAll(/```ts\n([\s\S]*?)```/g)].map((m) => m[1]);
    const files = ['canvas', 'bytes'].map((n) => text(`readme/${n}.ts`).replace(/^\/\*\*[\s\S]*?\*\/\n\n/, ''));
    expect(blocks).toEqual(files);
  });

  it("a canvas: drawn at each frame's time, the file named by its format", async () => {
    const added: number[] = [];
    const session: VideoRendererSession = {
      addFrame: () => {},
      addVideoFrame: (_, timestamp) => void added.push(timestamp),
      finalize: () => ({ data: new Uint8Array(4), mimeType: 'video/mp4', extension: 'mp4' }),
      dispose: () => {},
    };
    vi.stubGlobal('VideoFrame', class {});
    vi.spyOn(MediabunnyBackend, 'getParams').mockResolvedValue({});
    vi.spyOn(MediabunnyBackend, 'validate').mockResolvedValue(undefined);
    const create = vi.spyOn(MediabunnyBackend, 'create').mockResolvedValue(session);
    const drawn: number[] = [];
    let last = 0;
    const canvas = { width: 64, height: 48 } as HTMLCanvasElement;
    const file = await recordCanvas(
      canvas,
      (t) => void drawn.push(t),
      (done) => void (last = done),
    );
    expect(create.mock.calls[0][0]).toEqual({ width: 64, height: 48, fps: 30 });
    expect(drawn).toHaveLength(120);
    expect(drawn[60]).toBe(2);
    expect(added).toEqual(drawn);
    expect(last).toBe(120);
    expect([file.name, file.type, file.size]).toEqual(['turn.mp4', 'video/mp4', 4]);
  });

  it('bytes, with the H.264 WASM encoder: a file of their frames, size and length', async () => {
    const [width, height] = [64, 48];
    const frames = Array.from({ length: 5 }, (_, i) => new Uint8Array(width * height * 4).fill(40 * i));
    const video = await encodePixels(frames, width, height);
    const input = new Input({ source: new BufferSource(video.data), formats: ALL_FORMATS });
    try {
      const track = (await input.getPrimaryVideoTrack())!;
      let packets = 0;
      for await (const _ of new EncodedPacketSink(track).packets()) packets++;
      expect([track.codec, packets]).toEqual(['avc', 5]);
      expect([await track.getDisplayWidth(), await track.getDisplayHeight()]).toEqual([width, height]);
      expect(await input.computeDuration()).toBeCloseTo(0.5, 2);
    } finally {
      input.dispose();
    }
  });
});
