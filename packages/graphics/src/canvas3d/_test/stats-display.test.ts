/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { clearFontAtlasCache, setCanvasModule } from '../../geo/geometry/text/font-atlas.js';
import type { GraphicsContext } from '../../gl/context.js';
import { formatStats, StatsDisplay, StatsDisplayParams } from '../helper/stats-display.js';
import type { ScreenHelper } from '../helper/screen-helper.js';

const MiB = 1024 * 1024;
const NoBytes = {
  texture: 0,
  cubeTexture: 0,
  attribute: 0,
  elements: 0,
  pixelPack: 0,
  uniform: 0,
  renderbuffer: 0,
  storageBuffer: 0,
};

describe('stats display', () => {
  it("reads the frames' rate, the time between them and on the CPU: the mean and the longest", () => {
    const frames = { count: 4, cpuSum: 8, cpuMax: 3.5, intervalSum: 50, intervalMax: 20, intervalCount: 3 };
    const lines = formatStats(frames, NoBytes, undefined);
    expect(lines[0]).toBe('60 fps  16.7 ms (max 20.0)');
    expect(lines[1]).toBe('cpu 2.00 ms (max 3.50)');
  });

  it('reads no rate of one frame, nor of none', () => {
    const one = { count: 1, cpuSum: 120, cpuMax: 120, intervalSum: 0, intervalMax: 0, intervalCount: 0 };
    expect(formatStats(one, NoBytes, undefined).slice(0, 2)).toEqual(['- fps', 'cpu 120 ms (max 120)']);
    const none = { count: 0, cpuSum: 0, cpuMax: 0, intervalSum: 0, intervalMax: 0, intervalCount: 0 };
    expect(formatStats(none, NoBytes, undefined).slice(0, 2)).toEqual(['- fps', 'cpu - ms']);
  });

  it("reads the GPU resources' bytes by kind, and the heap's where told", () => {
    const frames = { count: 0, cpuSum: 0, cpuMax: 0, intervalSum: 0, intervalMax: 0, intervalCount: 0 };
    const bytes = {
      ...NoBytes,
      attribute: 900 * MiB,
      elements: 100 * MiB,
      texture: 40 * MiB,
      renderbuffer: 10 * MiB,
      storageBuffer: 2.5 * MiB,
    };
    expect(formatStats(frames, bytes, undefined).slice(2)).toEqual(['gpu 1053 MiB', '  geo 1000  tex 50.0  other 2.5']);
    expect(formatStats(frames, bytes, 512 * MiB)[4]).toBe('js heap 512 MiB');
  });

  it("reads the images' times where told: the mean and the longest", () => {
    const frames = { count: 1, cpuSum: 2, cpuMax: 2, intervalSum: 0, intervalMax: 0, intervalCount: 0 };
    expect(formatStats(frames, NoBytes, undefined, { mean: 4.5, max: 6 })[2]).toBe('image 4.50 ms (max 6.00)');
    expect(formatStats(frames, NoBytes, undefined)[2]).toBe('gpu 0.0 MiB');
  });

  describe('set', () => {
    // a font of filled glyphs (no canvas in Node): its text is not read here
    beforeAll(() => {
      const context = {
        measureText: (text: string) => ({
          width: 16 * text.length,
          actualBoundingBoxLeft: 0,
          actualBoundingBoxRight: 16,
        }),
        clearRect() {},
        fillText() {},
        getImageData: (_x: number, _y: number, w: number, h: number) => ({
          data: new Uint8ClampedArray(w * h * 4).fill(255),
        }),
      };
      setCanvasModule({ createCanvas: () => ({ getContext: () => context }) });
    });
    afterAll(() => {
      setCanvasModule(undefined);
      clearFontAtlasCache();
    });

    it("shows the interval's images' times when the text is set, the last shown until an interval with any", async () => {
      const scene = { clear: vi.fn(), add: vi.fn(), commit: vi.fn(), update: vi.fn() };
      const screen = { getScene: () => scene, release: vi.fn() } as unknown as ScreenHelper;
      const graphics = { resources: { getByteCounts: () => NoBytes } } as unknown as GraphicsContext;
      const display = new StatsDisplay(screen, graphics);
      display.setProps({ name: 'on', params: { ...PD.getDefaultValues(StatsDisplayParams), interval: 0 } });
      const lines = () => (display as unknown as { shown: string }).shown.split('\n');
      let time = 0;
      const clock = () => time;
      const at = (t: number) => () => ((time = t), Promise.resolve());
      // two images, 12 and 6 ms, from their start until the GPU finished them
      display.frame(0, 1);
      await display.imageFrame(0, at(12), clock);
      display.frame(20, 1);
      await display.imageFrame(20, at(26), clock);
      display.update(40);
      expect(lines()).toContain('image 9.00 ms (max 12.0)');
      // an interval without images: the last shown kept
      display.frame(40, 1);
      display.update(50);
      expect(lines()).toContain('image 9.00 ms (max 12.0)');
      display.frame(60, 1);
      await display.imageFrame(60, at(64), clock);
      display.update(70);
      expect(lines()).toContain('image 4.00 ms (max 4.00)');
    });

    it('keeps its label and frames where set to the same props again; made anew for others', () => {
      const scene = { clear: vi.fn(), add: vi.fn(), commit: vi.fn(), update: vi.fn() };
      const screen = { getScene: () => scene, release: vi.fn() } as unknown as ScreenHelper;
      const graphics = { resources: { getByteCounts: () => NoBytes } } as unknown as GraphicsContext;
      const display = new StatsDisplay(screen, graphics);
      const params = { ...PD.getDefaultValues(StatsDisplayParams), interval: 100 };
      display.setProps({ name: 'on', params });
      expect(scene.add).toHaveBeenCalledTimes(1);
      display.frame(0, 2);
      display.frame(16, 2);
      // equal props, other objects (as a canvas' props set whole): the frames counted so far set the text
      display.setProps({ name: 'on', params: { ...params } });
      expect(scene.add).toHaveBeenCalledTimes(1);
      display.update(200);
      expect(scene.update).toHaveBeenCalledTimes(1);
      // other params: a label of its own
      display.setProps({ name: 'on', params: { ...params, size: 14 } });
      expect(scene.add).toHaveBeenCalledTimes(2);
      display.setProps({ name: 'off', params: {} });
      display.setProps({ name: 'off', params: {} });
      expect(screen.release).toHaveBeenCalledTimes(1);
    });
  });
});
