/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { describe, expect, it, vi } from 'vitest';
import type { VideoRendererBackend, VideoRendererConfig } from '../backend.js';
import { H264WasmBackend } from '../backends/h264-wasm.js';
import { encodeFrames, type FrameSource, openVideo } from '../frames.js';

// Frames encoded with no viewer (the package's `_spec`, Frames): the app's frames in order at their times, the
// settings as the backend's values, progress, a stop.

const Size = { width: 16, height: 16 };
const rgba = (value = 255) => new Uint8Array(Size.width * Size.height * 4).fill(value);

function fixture(options: { gpu?: boolean; params?: PD.Params } = {}) {
  const added: { how: 'bytes' | 'gpu'; timestamp: number; duration: number }[] = [];
  const created: { config: VideoRendererConfig; values: Record<string, unknown> }[] = [];
  const dispose = vi.fn();
  const backend: VideoRendererBackend = {
    name: 'Test',
    dimensionAlignment: 1,
    getParams: async () => options.params ?? {},
    validate: async () => undefined,
    create: async (config, values) => {
      created.push({ config, values });
      return {
        addFrame: (_, timestamp, duration) => void added.push({ how: 'bytes', timestamp, duration }),
        ...(options.gpu
          ? {
              addVideoFrame: (frame: VideoFrame, timestamp: number, duration: number) => {
                frame.close();
                added.push({ how: 'gpu', timestamp, duration });
              },
            }
          : {}),
        finalize: () => ({ data: new Uint8Array([1]), mimeType: 'video/test', extension: 'test' }),
        dispose,
      };
    },
  };
  return { backend, added, created, dispose };
}
const videoFrame = (width = Size.width) =>
  ({ displayWidth: width, displayHeight: Size.height, close: vi.fn() }) as unknown as VideoFrame;

describe('encodeFrames', () => {
  it('asks for each frame in order with its time, encodes it for 1 / fps, tells the progress', async () => {
    const f = fixture();
    const asked: unknown[] = [];
    const progress: [number, number][] = [];
    const out = await encodeFrames({
      ...Size,
      fps: 2,
      count: 3,
      backend: f.backend,
      frame: (at) => {
        asked.push(at);
        return rgba();
      },
      onProgress: (done, count) => void progress.push([done, count]),
    });
    expect(out.extension).toBe('test');
    expect(asked).toEqual([
      { index: 0, time: 0, takesVideoFrames: false },
      { index: 1, time: 0.5, takesVideoFrames: false },
      { index: 2, time: 1, takesVideoFrames: false },
    ]);
    expect(f.added.map((a) => [a.timestamp, a.duration])).toEqual([
      [0, 0.5],
      [0.5, 0.5],
      [1, 0.5],
    ]);
    expect(progress).toEqual([
      [0, 3],
      [1, 3],
      [2, 3],
      [3, 3],
    ]);
    expect(f.dispose).toHaveBeenCalledTimes(1);
  });

  it('stops at the signal: no frame asked after it, the one it came in closed, the encoder disposed', async () => {
    const f = fixture({ gpu: true });
    const stop = new AbortController();
    const frames: VideoFrame[] = [];
    await expect(
      encodeFrames({
        ...Size,
        count: 10,
        backend: f.backend,
        signal: stop.signal,
        frame: async ({ index }) => {
          if (index === 2) stop.abort();
          frames.push(videoFrame());
          return frames[index];
        },
      }),
    ).rejects.toMatchObject({ name: 'AbortError' });
    expect(frames).toHaveLength(3);
    expect(frames[2].close).toHaveBeenCalledTimes(1);
    expect(f.added).toHaveLength(2);
    expect(f.dispose).toHaveBeenCalledTimes(1);
  });

  it('a frame that fails ends it with its own error, the encoder disposed', async () => {
    const f = fixture();
    const error = new Error('lost');
    const frame = () => {
      throw error;
    };
    await expect(encodeFrames({ ...Size, count: 2, backend: f.backend, frame })).rejects.toBe(error);
    expect(f.dispose).toHaveBeenCalledTimes(1);
  });

  it.each([0, 1.5, NaN])('refuses a count of %s before an encoder is made', async (count) => {
    const f = fixture();
    await expect(encodeFrames({ ...Size, count, backend: f.backend, frame: () => rgba() })).rejects.toThrow(/count/i);
    expect(f.created).toHaveLength(0);
  });
});

describe('openVideo', () => {
  it('takes a frame on the GPU where the encoder does, and refuses one of another size, closed', async () => {
    const f = fixture({ gpu: true });
    const video = await openVideo({ ...Size, fps: 4, backend: async () => f.backend });
    expect(video.takesVideoFrames).toBe(true);
    await video.add(videoFrame());
    await video.add(rgba(), 0.1);
    expect(f.added).toEqual([
      { how: 'gpu', timestamp: 0, duration: 0.25 },
      { how: 'bytes', timestamp: 0.25, duration: 0.1 },
    ]);
    const other = videoFrame(20);
    await expect(video.add(other)).rejects.toThrow('A frame is 20 × 16, the video 16 × 16');
    expect(other.close).toHaveBeenCalledTimes(1);
    await expect(video.add(new Uint8Array(12))).rejects.toThrow(/12 bytes/);
    const canvas = { width: 8, height: 16 } as unknown as FrameSource;
    await expect(video.add(canvas)).rejects.toThrow('A frame is 8 × 16');
    await video.dispose();
    await video.dispose();
    expect(f.dispose).toHaveBeenCalledTimes(1);
  });

  it("the format, codec, quality and settings are the backend's values; what is left out is its default", async () => {
    const codec = (more: PD.Params = {}) =>
      PD.Group<object>({
        rate: PD.MappedStatic('high', {
          low: PD.EmptyGroup(),
          high: PD.EmptyGroup(),
          bitrate: PD.Group({ bitrate: PD.Numeric(8), mode: PD.Text('variable') }),
        }),
        hardwareAcceleration: PD.Text('auto'),
        keyFrameInterval: PD.Numeric(2),
        fullCodecString: PD.Text(''),
        ...more,
      });
    const params = {
      container: PD.Select('mp4', PD.arrayToOptions(['mp4', 'webm'])),
      codec: PD.MappedStatic('avc', { avc: codec(), vp9: codec({ alpha: PD.Text('discard') }) }),
    };
    const f = fixture({ params });
    await openVideo({ ...Size, backend: f.backend });
    expect(f.created[0]).toEqual({
      config: { ...Size, fps: 30 },
      values: {
        container: 'mp4',
        codec: {
          name: 'avc',
          params: {
            rate: { name: 'high', params: {} },
            hardwareAcceleration: 'auto',
            keyFrameInterval: 2,
            fullCodecString: '',
          },
        },
      },
    });
    const settings = { bitrate: 12, alpha: 'keep', keyFrameInterval: 1 } as const;
    await openVideo({ ...Size, format: 'webm', codec: 'vp9', quality: 'bitrate', settings, backend: f.backend });
    expect(f.created[1].values).toMatchObject({
      container: 'webm',
      codec: {
        name: 'vp9',
        params: {
          rate: { name: 'bitrate', params: { bitrate: 12, mode: 'variable' } },
          keyFrameInterval: 1,
          alpha: 'keep',
        },
      },
    });
    // transparency is never dropped silently
    await expect(openVideo({ ...Size, settings: { alpha: 'keep' }, backend: f.backend })).rejects.toThrow(/VP9/);
    expect(f.created).toHaveLength(2);
  });

  it("the H.264 WASM encoder: Quality as its quantization, its own values as given, what it can't do refused", async () => {
    const create = vi.spyOn(H264WasmBackend, 'create').mockResolvedValue({
      addFrame() {},
      finalize: () => ({ data: new Uint8Array(), mimeType: '', extension: '' }),
      dispose() {},
    });
    const backend = H264WasmBackend;
    await openVideo({ ...Size, quality: 'low', backend });
    await openVideo({ ...Size, settings: { quantization: 40 }, backend });
    await openVideo({ ...Size, backend, backendParams: { quantization: 11 } });
    expect(create.mock.calls.map(([, values]) => values.quantization)).toEqual([28, 40, 11]);
    await expect(openVideo({ ...Size, format: 'webm', backend })).rejects.toThrow(/MP4/);
    await expect(openVideo({ width: 15, height: 16, backend })).rejects.toThrow('even sides, not 15 × 16');
  });

  it.each([
    [{ width: 0 }, 'dimensions'],
    [{ height: 1.5 }, 'dimensions'],
    [{ fps: 0 }, 'Frame rate'],
  ])('refuses %o', async (wrong, message) => {
    const f = fixture();
    await expect(openVideo({ ...Size, ...wrong, backend: f.backend })).rejects.toThrow(message);
    expect(f.created).toHaveLength(0);
  });
});

const turns = async () => {
  for (let i = 0; i < 20; i++) await Promise.resolve();
};

describe('frames added without waiting', () => {
  it('each has its own time, encoded one after another in the order of the calls; finish waits for them', async () => {
    const f = fixture();
    const open: (() => void)[] = [];
    const create = f.backend.create;
    f.backend.create = async (...args) => {
      const s = await create(...args);
      return {
        ...s,
        addFrame: async (d, t, l) => {
          await new Promise<void>((r) => open.push(r));
          await s.addFrame(d, t, l);
        },
      };
    };
    const video = await openVideo({ ...Size, fps: 4, backend: f.backend });
    const adds = [video.add(rgba()), video.add(rgba(), 0.1), video.add(rgba())];
    let finished = false;
    const end = video.finish().then(() => (finished = true));
    for (let i = 0; i < 3; i++) {
      await turns();
      expect(open).toHaveLength(i + 1);
      expect(finished).toBe(false);
      open[i]();
    }
    await Promise.all([...adds, end]);
    expect(f.added.map((a) => [a.timestamp, a.duration])).toEqual([
      [0, 0.25],
      [0.25, 0.1],
      [0.5, 0.25],
    ]);
    await expect(video.add(rgba())).rejects.toThrow(/finished/);
  });

  it('a frame that fails to encode ends the video: the next ones closed, finish refused with its error', async () => {
    const f = fixture({ gpu: true });
    const create = f.backend.create;
    const error = new Error('encoder lost');
    f.backend.create = async (...args) => ({ ...(await create(...args)), addFrame: () => Promise.reject(error) });
    const video = await openVideo({ ...Size, backend: f.backend });
    const next = videoFrame();
    const adds = [video.add(rgba()), video.add(next)];
    await expect(adds[0]).rejects.toBe(error);
    await expect(adds[1]).rejects.toBe(error);
    expect(next.close).toHaveBeenCalledTimes(1);
    await expect(video.finish()).rejects.toBe(error);
  });
});

describe('whose a frame is', () => {
  const bitmap = (width = Size.width) => ({ width, height: Size.height, close: vi.fn() }) as unknown as ImageBitmap;

  it("an ImageBitmap is the app's, unless closeFrames hands it over: closed on every outcome", async () => {
    vi.stubGlobal(
      'VideoFrame',
      class {
        displayWidth = Size.width;
        close() {}
      },
    );
    const f = fixture({ gpu: true });
    const run = async (closeFrames: boolean | undefined, widths: number[], signal?: AbortController) => {
      const made: ImageBitmap[] = [];
      await encodeFrames({
        ...Size,
        count: widths.length,
        backend: f.backend,
        closeFrames,
        signal: signal?.signal,
        frame: ({ index }) => {
          made.push(bitmap(widths[index]));
          if (index === 1) signal?.abort();
          return made[index];
        },
      }).catch(() => {});
      return made.map((b) => vi.mocked(b.close).mock.calls.length);
    };
    expect(await run(undefined, [16, 16])).toEqual([0, 0]);
    expect(await run(true, [16, 16])).toEqual([1, 1]);
    expect(await run(true, [16, 20])).toEqual([1, 1]);
    expect(await run(true, [16, 16, 16], new AbortController())).toEqual([1, 1]);
  });

  it('bytes whose buffer the encoder took are refused with the cause', async () => {
    const f = fixture();
    const create = f.backend.create;
    f.backend.create = async (...args) => {
      const s = await create(...args);
      return {
        ...s,
        addFrame: (d, t, l) => {
          structuredClone(d.buffer, { transfer: [d.buffer as ArrayBuffer] });
          return s.addFrame(d, t, l);
        },
      };
    };
    const video = await openVideo({ ...Size, backend: f.backend });
    const pixels = rgba();
    await video.add(pixels);
    await expect(video.add(pixels)).rejects.toThrow(/encoder took .*buffer.*slice\(\)/);
    // given twice without waiting: refused at its turn
    const twice = rgba();
    const adds = [video.add(twice), video.add(twice)];
    await adds[0];
    await expect(adds[1]).rejects.toThrow(/encoder took/);
  });
});
