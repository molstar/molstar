/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// the transient ranges of a compute context (`ComputeContext.writeTransient`): the writes of one submission each a
// range of its own, read by the commands recorded with them; from the next submission on the ranges reused. And parts of
// a buffer as buffers (`ComputeContext.createBufferView`)

import { describe, expect, it } from 'vitest';
import type { ComputeContext } from '@molstar/graphics/gl/compute';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const words = (count: number, base: number) => Uint32Array.from({ length: count }, (_, i) => base + i);

describe.skipIf(!WebGPU.module)('transient ranges of a compute context (WebGPU)', () => {
  it('gives the writes of a submission ranges of their own, aligned, and reuses them from the next', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 }, { own: true });
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics as GraphicsContext & { compute: ComputeContext };
      const { compute } = graphics;
      compute.submit();
      // three writes of one submission, each copied out by a command recorded after it: each its own data
      const out = compute.createBuffer(3 * 64, 'test out');
      const a = compute.writeTransient(words(5, 100));
      const b = compute.writeTransient(words(16, 200), 64);
      // larger than a ring buffer (1 MB): a buffer of its own size
      const large = words((1 << 20) / 4 + 64, 300);
      const c = compute.writeTransient(large);
      expect(a.byteOffset % 256).toBe(0);
      expect(b.byteOffset % 64).toBe(0);
      expect(b.byteOffset).toBeGreaterThanOrEqual(a.byteOffset + 20);
      expect(c.buffer.byteLength).toBeGreaterThanOrEqual(large.byteLength);
      a.buffer.copyTo(out, a.byteOffset, 0, 20);
      b.buffer.copyTo(out, b.byteOffset, 64, 64);
      c.buffer.copyTo(out, c.byteOffset + large.byteLength - 64, 128, 64);
      const read = new Uint32Array(await out.readAsync());
      expect(Array.from(read.subarray(0, 5))).toEqual(Array.from(words(5, 100)));
      expect(Array.from(read.subarray(16, 32))).toEqual(Array.from(words(16, 200)));
      expect(Array.from(read.subarray(32, 48))).toEqual(Array.from(large.subarray(large.length - 16)));

      // the next submission (the read submitted): from the first range again
      const again = compute.writeTransient(words(4, 900));
      expect(again.buffer).toBe(a.buffer);
      expect(again.byteOffset).toBe(0);
      again.buffer.copyTo(out, again.byteOffset, 0, 16);
      expect(Array.from(new Uint32Array(await out.readAsync(0, 16)))).toEqual(Array.from(words(4, 900)));

      expect(() => compute.writeTransient(new Uint8Array(3))).toThrow();
      expect(() => compute.writeTransient(words(1, 0), 24)).toThrow();
      out.destroy();
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });
});

describe.skipIf(!WebGPU.module)('views of a buffer (WebGPU)', () => {
  it('are written, cleared, copied and read from their offset on, a view of a view too', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics as GraphicsContext & { compute: ComputeContext };
      const { compute } = graphics;
      const buffer = compute.createBuffer(144 * 4, 'test');
      /** what the buffer holds, the views' first words 64 and 128 */
      const expected = words(144, 1000);
      buffer.write(expected);
      const view = compute.createBufferView(buffer, 256);
      const nested = compute.createBufferView(view, 256);
      expect([view.byteLength, nested.byteLength]).toEqual([320, 64]);
      const read = async (of = buffer, ...range: number[]) => new Uint32Array(await of.readAsync(...range));

      view.write(words(4, 1), 8);
      expected.set(words(4, 1), 64 + 2);
      nested.write(words(2, 50));
      expected.set(words(2, 50), 128);
      expect(await read()).toEqual(expected);
      expect(await read(view)).toEqual(expected.subarray(64));
      expect(await read(nested, 4, 8)).toEqual(expected.subarray(129, 131));

      const other = compute.createBuffer(32, 'test other');
      other.write(words(8, 300));
      other.copyTo(view, 4, 12, 8);
      expected.set(words(2, 301), 64 + 3);
      other.copyTo(nested);
      expected.set(words(8, 300), 128);
      expect(await read()).toEqual(expected);
      view.copyTo(other, 8, 4, 12);
      nested.copyTo(other, 60, 28);
      expect(await read(other)).toEqual(
        Uint32Array.of(300, ...expected.subarray(66, 69), 304, 305, 306, expected[143]),
      );

      view.clear(16, 8);
      expected.fill(0, 64 + 4, 64 + 6);
      nested.clear(8);
      expected.fill(0, 130);
      expect(await read()).toEqual(expected);

      expect(() => compute.createBufferView(buffer, 128)).toThrow();
      expect(() => compute.createBufferView(nested, 256)).toThrow();
      expect(() => view.write(words(1, 0), 320)).toThrow();
      // the buffer's memory, not a view's
      view.destroy();
      expect(await read()).toEqual(expected);
      buffer.destroy();
      other.destroy();
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });
});
