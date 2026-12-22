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

/** The containers' schema as Mediabunny's: MP4 (H.264, VP9), WebM (VP8, VP9), transparency in WebM's VP9. */
function containers(values: Record<string, any> = {}) {
  const codec = (more: PD.Params = {}) =>
    PD.Group<object>({
      rate: PD.MappedStatic('high', {
        low: PD.EmptyGroup(),
        high: PD.EmptyGroup(),
        bitrate: PD.Group({ bitrate: PD.Numeric(8), mode: PD.Text('variable') }),
      }),
      keyFrameInterval: PD.Numeric(2),
      ...more,
    });
  const webm = values.container === 'webm';
  return {
    container: PD.Select(webm ? 'webm' : 'mp4', PD.arrayToOptions(['mp4', 'webm'])),
    codec: webm
      ? PD.MappedStatic('vp8', { vp8: codec(), vp9: codec({ alpha: PD.Text('discard') }) })
      : PD.MappedStatic('avc', { avc: codec(), vp9: codec() }),
  } as PD.Params;
}
function containersFixture() {
  const f = fixture();
  f.backend.getParams = async (_, values) => containers(values);
  return f;
}

describe('settings that cannot be kept', () => {
  const unused = async (options: object, backend: VideoRendererBackend) => {
    const video = await openVideo({ ...Size, backend, ...options });
    return [...video.unused];
  };

  it('a bitrate given is meant: the quality where none is said, over another one, said', async () => {
    const f = containersFixture();
    expect(await unused({ settings: { bitrate: 5 } }, f.backend)).toEqual([]);
    expect(await unused({ quality: 'low', settings: { bitrate: 6 } }, f.backend)).toEqual(['quality']);
    const rate = (i: number) => (f.created[i].values.codec as any).params.rate;
    expect(rate(0)).toEqual({ name: 'bitrate', params: { bitrate: 5, mode: 'variable' } });
    expect(rate(1).params.bitrate).toBe(6);
    expect(await unused({ settings: { bitrateMode: 'constant', quantization: 20 } }, f.backend)).toEqual([
      'bitrate mode',
      'quantization',
    ]);
  });

  it('the H.264 WASM encoder: what it has no equivalent for, in the result too', async () => {
    vi.spyOn(H264WasmBackend, 'create').mockResolvedValue({
      addFrame() {},
      finalize: () => ({ data: new Uint8Array(), mimeType: '', extension: 'mp4' }),
      dispose() {},
    });
    const settings = {
      bitrate: 5,
      keyFrameInterval: 1,
      profile: 'avc1.42001f',
      hardwareAcceleration: 'prefer-hardware',
    } as const;
    const all = ['bitrate', 'keyframe interval', 'codec profile', 'hardware acceleration'];
    expect(await unused({ settings }, H264WasmBackend)).toEqual(all);
    expect(await unused({ quality: 'low', settings: { quantization: 20 } }, H264WasmBackend)).toEqual(['quality']);
    expect(await unused({ quality: 'low' }, H264WasmBackend)).toEqual([]);
    const out = await encodeFrames({ ...Size, count: 1, settings, backend: H264WasmBackend, frame: () => rgba() });
    expect(out.unused).toEqual(all);
  });

  it('a backend with no formats: the quality and settings said, a format or codec asked for refused', async () => {
    const f = fixture();
    expect(await unused({}, f.backend)).toEqual([]);
    expect(await unused({ quality: 'low', settings: { bitrate: 5, alpha: 'keep' } }, f.backend)).toEqual([
      'quality',
      'bitrate',
      'transparency',
    ]);
    await expect(openVideo({ ...Size, format: 'webm', backend: f.backend })).rejects.toThrow('Test takes no format');
    await expect(openVideo({ ...Size, codec: 'av1', backend: f.backend })).rejects.toThrow('Test takes no codec');
    await expect(openVideo({ ...Size, quality: 'low', backendParams: {}, backend: f.backend })).rejects.toThrow(
      /backendParams/,
    );
  });

  it('transparency kept in WebM with no codec said: VP9, which keeps it, not the default', async () => {
    const f = containersFixture();
    await openVideo({ ...Size, format: 'webm', settings: { alpha: 'keep' }, backend: f.backend });
    expect(f.created[0].values.codec).toMatchObject({ name: 'vp9', params: { alpha: 'keep' } });
  });
});

describe('an odd side', () => {
  it('is the reason only where the even size encodes; another refusal keeps its own words', async () => {
    const f = containersFixture();
    f.backend.validate = async (c) => (c.width % 2 ? 'Cannot be encoded.' : undefined);
    await expect(openVideo({ width: 15, height: 16, backend: f.backend })).rejects.toThrow('even sides, not 15 × 16');
    f.backend.validate = async () => 'Too large.';
    await expect(openVideo({ width: 15, height: 16, backend: f.backend })).rejects.toThrow('Too large.');
    f.backend.getParams = async () => {
      throw new Error('No video encoder is available.');
    };
    await expect(openVideo({ width: 15, height: 16, backend: f.backend })).rejects.toThrow('No video encoder');
  });
});

describe("a canvas's picture is sure only until the task that drew it ends (a WebGPU canvas)", () => {
  /** A canvas that shows what was drawn until its task ends, then nothing (-1), and an encoder slower than a task. */
  function drawnCanvas(gpu: boolean) {
    const canvas = { ...Size, drawn: -1 };
    const draw = (i: number) => {
      canvas.drawn = i;
      setImmediate(() => (canvas.drawn = -1));
      return canvas as unknown as HTMLCanvasElement;
    };
    const made: { picture: number; close: () => void }[] = [];
    vi.stubGlobal(
      'VideoFrame',
      class {
        picture: number;
        close = vi.fn();
        constructor(source: typeof canvas) {
          this.picture = source.drawn;
          made.push(this);
        }
      },
    );
    vi.stubGlobal(
      'OffscreenCanvas',
      class {
        getContext() {
          let picture = -1;
          return {
            clearRect() {},
            drawImage: (source: typeof canvas) => void (picture = source.drawn),
            getImageData: () => ({ data: rgba(picture) }),
          };
        }
      },
    );
    const encoded: number[] = [];
    const slow = () => new Promise((r) => setTimeout(r, 2));
    const f = fixture();
    const create = f.backend.create;
    f.backend.create = async (...args) => ({
      ...(await create(...args)),
      addFrame: async (d) => {
        await slow();
        encoded.push(d[0]);
      },
      ...(gpu
        ? {
            addVideoFrame: async (frame: VideoFrame) => {
              await slow();
              encoded.push((frame as unknown as { picture: number }).picture);
              frame.close();
            },
          }
        : {}),
    });
    return { backend: f.backend, draw, encoded, made };
  }

  it.each([
    ['kept on the GPU', true],
    ['read back', false],
  ])('%s: taken at the call, whatever the queue, and our frames closed', async (_, gpu) => {
    const c = drawnCanvas(gpu);
    await encodeFrames({ ...Size, count: 3, backend: c.backend, frame: async ({ index }) => c.draw(index) });
    expect(c.encoded).toEqual([0, 1, 2]);
    const video = await openVideo({ ...Size, backend: c.backend });
    for (let i = 3; i < 7; i++) {
      await new Promise((r) => setImmediate(r));
      void video.add(c.draw(i));
    }
    await video.finish();
    expect(c.encoded).toEqual([0, 1, 2, 3, 4, 5, 6]);
    expect(c.made).toHaveLength(gpu ? 7 : 0);
    for (const frame of c.made) expect(frame.close).toHaveBeenCalledTimes(1);
  });
});

describe('a wait that would never end', () => {
  const never = new Promise<never>(() => {});
  /** An encoder that answers neither a frame, the end nor its own closing, where told. */
  function stuck(...at: ('create' | 'add' | 'finish')[]) {
    const f = fixture();
    const create = f.backend.create;
    f.backend.create = async (...args) => {
      const s = await create(...args);
      if (at.includes('create')) return never;
      return {
        ...s,
        ...(at.includes('add') ? { addFrame: () => never } : {}),
        ...(at.includes('finish') ? { finalize: () => never } : {}),
        dispose: () => {
          f.dispose();
          return never;
        },
      };
    };
    return f;
  }
  const soon = () => {
    const stop = new AbortController();
    setTimeout(() => stop.abort(new Error('device lost')), 5);
    return stop.signal;
  };

  it.each(['create', 'add', 'finish'] as const)(
    'the signal ends a wait for the encoder (%s), with its reason',
    async (at) => {
      const f = stuck(at);
      const run = encodeFrames({ ...Size, count: 2, backend: f.backend, signal: soon(), frame: () => rgba() });
      await expect(run).rejects.toThrow('device lost');
      if (at !== 'create') expect(f.dispose).toHaveBeenCalledTimes(1);
    },
  );

  it('the signal ends a wait for a frame; one that comes after is closed', async () => {
    const f = fixture({ gpu: true });
    const late = videoFrame();
    let give = (_: VideoFrame) => {};
    const frame = () => new Promise<VideoFrame>((r) => (give = r));
    await expect(encodeFrames({ ...Size, count: 2, backend: f.backend, signal: soon(), frame })).rejects.toThrow(
      'device lost',
    );
    expect(f.dispose).toHaveBeenCalledTimes(1);
    give(late);
    await turns();
    expect(late.close).toHaveBeenCalledTimes(1);
  });

  it('dispose ends the waits of add and finish', async () => {
    const f = stuck('add');
    const video = await openVideo({ ...Size, backend: f.backend });
    const waits = [video.add(rgba()), video.finish()];
    void video.dispose();
    for (const wait of waits) await expect(wait).rejects.toThrow('The video was disposed');
  });
});

describe('a frame that has no picture any more', () => {
  it('a VideoFrame closed before it is given is refused as that', async () => {
    const f = fixture({ gpu: true });
    const video = await openVideo({ ...Size, backend: f.backend });
    const closed = { displayWidth: 0, displayHeight: 0, close() {} } as unknown as VideoFrame;
    await expect(video.add(closed)).rejects.toThrow('A frame was closed before it was given');
  });

  it("a WebGPU canvas whose device is lost is refused with the device's words, not encoded blank", async () => {
    vi.stubGlobal(
      'VideoFrame',
      class {
        close() {}
      },
    );
    const f = fixture({ gpu: true });
    const video = await openVideo({ ...Size, backend: f.backend });
    let lose = (_: { reason: string; message: string }) => {};
    const device = { lost: new Promise((r) => (lose = r)) };
    const canvas = {
      ...Size,
      getContext: (type: string) => (type === 'webgpu' ? { getConfiguration: () => ({ device }) } : null),
    } as unknown as HTMLCanvasElement;
    await video.add(canvas);
    lose({ reason: 'unknown', message: 'GPU reset' });
    await turns();
    await expect(video.add(canvas)).rejects.toThrow("The canvas's WebGPU device was lost: GPU reset");
    expect(f.added).toHaveLength(1);
  });
});
