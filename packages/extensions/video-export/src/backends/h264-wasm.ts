/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import HME from 'h264-mp4-encoder';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { VideoRendererBackend } from '../backend.js';

/**
 * The encoder's own bound: it writes H.264 level 5.1 at most (Baseline), whose frame is at most 36,864 macroblocks
 * (16 × 16 px: 4096 × 2304), at most 543 macroblocks a side (√(8 × 36,864)) and at most 983,040 macroblocks a second
 * (4096 × 2304 up to 26 fps, 3840 × 2160 up to 30). Past it the stream still says 5.1, a file a player may refuse, and
 * far past it the encoder aborts (8192 × 4320: its motion search's assertion).
 */
export const H264WasmLimits = {
  macroblocks: 36_864,
  side: 543 * 16,
  macroblockRate: 983_040,
  largest: '4096 × 2304',
} as const;

/** Why the H.264 WASM encoder cannot take `width` × `height` (at `fps` frames a second, if given), or undefined. */
export function h264WasmSizeReason(width: number, height: number, fps?: number): string | undefined {
  const macroblocks = Math.ceil(width / 16) * Math.ceil(height / 16);
  if (macroblocks > H264WasmLimits.macroblocks || width > H264WasmLimits.side || height > H264WasmLimits.side)
    return `At most ${H264WasmLimits.largest} for MP4`;
  if (fps !== undefined && macroblocks * fps > H264WasmLimits.macroblockRate) {
    const most = Math.floor(H264WasmLimits.macroblockRate / macroblocks);
    return `At most ${most} fps at ${width} × ${height} for MP4`;
  }
}

/** Explicitly import this backend for environments without WebCodecs. */
export const H264WasmBackend: VideoRendererBackend = {
  name: 'H.264 WASM',
  dimensionAlignment: 2,
  async getParams() {
    return {
      quantization: PD.Numeric(
        18,
        { min: 10, max: 51, step: 1 },
        {
          description: 'Lower values preserve more detail.',
          help: () => ({
            description:
              'Controls compression for the H.264 WASM encoder, from 10 to 51. Lower values preserve more detail and generally produce larger files; higher values increase compression and reduce quality. The default is 18.',
          }),
        },
      ),
    };
  },
  getPresets(params) {
    const defaults = PD.getDefaultValues(params);
    return [
      [{ ...defaults, fps: 30, quantization: 18 }, 'Balanced (default)'],
      [{ ...defaults, fps: 15, quantization: 28 }, 'Fast preview'],
      [{ ...defaults, fps: 30, quantization: 10 }, 'High quality'],
      [{ ...defaults, fps: 60, quantization: 18 }, 'Smooth motion'],
    ];
  },
  async validate(config, values) {
    if (config.width % 2 || config.height % 2) return 'H.264 WASM requires even dimensions.';
    const size = h264WasmSizeReason(config.width, config.height, config.fps);
    if (size) return size;
    if (!Number.isInteger(values.quantization) || values.quantization < 10 || values.quantization > 51) {
      return 'Quantization must be an integer from 10 to 51.';
    }
  },
  async create(config, values) {
    const encoder = await HME.createH264MP4Encoder();
    try {
      encoder.width = config.width;
      encoder.height = config.height;
      encoder.frameRate = config.fps;
      encoder.quantizationParameter = values.quantization;
      encoder.initialize();
    } catch (e) {
      encoder.delete();
      throw e;
    }
    return {
      addFrame: (data) => encoder.addFrameRgba(data),
      finalize() {
        encoder.finalize();
        // Own the bytes before releasing the WASM heap.
        const data = new Uint8Array(encoder.FS.readFile(encoder.outputFilename));
        return { data, mimeType: 'video/mp4', extension: 'mp4' };
      },
      dispose: () => encoder.delete(),
    };
  },
};
