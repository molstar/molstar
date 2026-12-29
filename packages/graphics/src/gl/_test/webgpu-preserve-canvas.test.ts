/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { createWebGPUContext } from '../webgpu/context.js';
import { createStubDevice } from './stub-gpu.js';

const Size = 16;

/**
 * A context on a canvas whose frames have a texture each (`present`: the task of a frame ends, its texture expires); a
 * submission naming an expired one throws, as a device drops it. `saved` lists the copies of the canvas's image by its
 * frame, `restored` the frames it was put back into
 */
function createCase() {
  const device = createStubDevice() as any;
  const submitted = new WeakMap<object, { frame: number }[]>();
  const frames = new WeakMap<object, number>();
  const saved: number[] = [];
  const restored: number[] = [];
  let frame = 0;
  let current: GPUTexture | undefined;
  let submits = 0;

  const createEncoder = device.createCommandEncoder;
  device.createCommandEncoder = (desc: unknown) => {
    const encoder = createEncoder(desc);
    const { finish } = encoder;
    const copies: { frame: number }[] = [];
    return Object.assign(encoder, {
      copyTextureToTexture: (from: GPUTexelCopyTextureInfo, to: GPUTexelCopyTextureInfo) => {
        const source = frames.get(from.texture);
        const target = frames.get(to.texture);
        if (source !== undefined) saved.push(source);
        if (target !== undefined) restored.push(target);
        copies.push({ frame: (source ?? target)! });
      },
      finish: () => {
        const buffer = finish();
        submitted.set(buffer, copies);
        return buffer;
      },
    });
  };
  device.queue.submit = (list: Iterable<object>) => {
    submits += 1;
    for (const b of list) {
      for (const copy of submitted.get(b) ?? []) {
        if (copy.frame !== frame) throw new Error(`the canvas texture of frame ${copy.frame} used in frame ${frame}`);
      }
    }
  };

  const canvas = {
    width: Size,
    height: Size,
    getContext: () => ({
      configure: () => {},
      unconfigure: () => {},
      getCurrentTexture: () => {
        if (!current) {
          current = device.createTexture({ size: [Size, Size], format: 'rgba8unorm', usage: 0x17 }) as GPUTexture;
          frames.set(current, frame);
        }
        return current;
      },
    }),
  };
  const ctx = createWebGPUContext(device, {
    width: Size,
    height: Size,
    canvas: canvas as unknown as HTMLCanvasElement,
    drawsInBundles: true,
    fragDepthInBundles: true,
    viewportOutsideTarget: true,
  });
  ctx.setPreserveDrawingBuffer!(true);
  const target = ctx.createRenderTarget(Size, Size);
  const clear = (to: Parameters<typeof ctx.beginRenderPass>[0]) => {
    ctx.beginRenderPass(to);
    ctx.clear({ color: [0, 0, 0, 0] });
    ctx.endRenderPass();
  };
  return {
    ctx,
    device: device as GPUDevice,
    saved,
    restored,
    getCurrent: () => current!,
    getSubmits: () => submits,
    clear,
    clearOffscreen: () => clear(target),
    present: () => {
      frame += 1;
      current = undefined;
    },
  };
}

describe('setPreserveDrawingBuffer on WebGPU', () => {
  // no timer runs between frames: a page's are late by any time
  beforeEach(() => void vi.useFakeTimers());
  afterEach(() => void vi.useRealTimers());

  it('copies no canvas texture of a frame gone, however late timers are', () => {
    const { ctx, saved, clear, clearOffscreen, present } = createCase();
    clear('drawing-buffer');
    ctx.flush();
    expect(saved).toEqual([0]);
    present();
    // commands not of the canvas (a compute pass, a pick) before its next frame
    clearOffscreen();
    expect(() => ctx.flush()).not.toThrow();
    expect(saved).toEqual([0]);
  });

  it('puts the image back into the next frame and saves that', () => {
    const { ctx, saved, restored, clear, present } = createCase();
    for (let k = 0; k < 3; ++k) {
      clear('drawing-buffer');
      ctx.flush();
      present();
    }
    expect(saved).toEqual([0, 1, 2]);
    expect(restored).toEqual([1, 2]);
  });

  it('saves the submissions of a frame that draw into the canvas', () => {
    const { ctx, saved, restored, clear, clearOffscreen, getSubmits } = createCase();
    clear('drawing-buffer');
    ctx.flush();
    clearOffscreen();
    ctx.flush();
    expect(saved).toEqual([0]);
    clear(ctx.createDrawTarget());
    ctx.flush();
    expect(getSubmits()).toBe(3);
    expect(saved).toEqual([0, 0]);
    expect(restored).toEqual([]);
  });

  it("saves what a host draws, into the canvas's target or its texture wrapped", () => {
    const { ctx, saved, clear, getCurrent } = createCase();
    const viewport = { x: 0, y: 0, width: Size, height: Size };
    ctx.hostDraw('drawing-buffer', { depth: 'none', viewport }, () => {});
    ctx.flush();
    expect(saved).toEqual([0]);
    const wrapped = ctx.wrapTarget({ color: getCurrent() });
    clear(wrapped);
    ctx.flush();
    expect(saved).toEqual([0, 0]);
  });

  it("saves a frame drawn into a caller's encoder", () => {
    const { ctx, device, saved, clear, clearOffscreen, present } = createCase();
    const inFrame = (draw: () => void) => {
      const encoder = device.createCommandEncoder();
      ctx.beginFrame({ encoder });
      draw();
      ctx.endFrame();
    };
    inFrame(() => clear('drawing-buffer'));
    expect(saved).toEqual([0]);
    present();
    inFrame(clearOffscreen);
    expect(saved).toEqual([0]);
  });

  it('keeps the image drawn before it was asked for in the same submission', () => {
    const { ctx, saved, restored, clear, present } = createCase();
    ctx.setPreserveDrawingBuffer!(false);
    clear('drawing-buffer');
    ctx.setPreserveDrawingBuffer!(true);
    ctx.flush();
    expect(saved).toEqual([0]);
    present();
    clear('drawing-buffer');
    expect(restored).toEqual([1]);
    ctx.setPreserveDrawingBuffer!(false);
    ctx.flush();
    expect(saved).toEqual([0]);
  });
});
