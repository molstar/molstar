/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { now } from '@molstar/core/util/now';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { DefaultPluginSpec } from '@molstar/plugin/default-spec';
import type { WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

/** a grid of atoms in the middle of the view */
const GridPdb = `${Array.from({ length: 24 }, (_, i) => {
  const f = (v: number) => v.toFixed(3).padStart(8);
  const serial = String(i + 1).padStart(5);
  const residue = String(i + 1).padStart(4);
  const [x, y, z] = [(i % 4) * 2.5, Math.floor(i / 4) * 2.5, 0];
  return `ATOM  ${serial}  CA  ALA A${residue}    ${f(x)}${f(y)}${f(z)}  1.00  0.00           C`;
}).join('\n')}\nEND\n`;

const Size = 64;

describe.skipIf(!WebGPU.module)('marking fully transparent parts on WebGPU', () => {
  // a part hidden by transparency (opacity 0) keeps its mark by default (v5); `markInvisible` off, it shows none
  it('outlines a selected invisible part unless `markInvisible` is off', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    // Node has no `ImageData` (`readDrawingBuffer` returns one); the setup restores stubbed globals after the file
    if (typeof ImageData === 'undefined') {
      vi.stubGlobal(
        'ImageData',
        class {
          constructor(
            readonly data: Uint8ClampedArray,
            readonly width: number,
            readonly height: number,
          ) {}
        },
      );
    }
    try {
      await plugin.init();
      const data = await plugin.builders.data.rawData({ data: GridPdb, label: 'grid' });
      const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
      const model = await plugin.builders.structure.createModel(trajectory);
      const structure = await plugin.builders.structure.createStructure(model);
      await plugin.builders.structure.representation.addRepresentation(structure, {
        type: 'spacefill',
        typeParams: { alpha: 0 },
      } as never);
      const canvas = plugin.canvas3d!;
      canvas.setProps({
        multiSample: { ...canvas.props.multiSample, mode: 'off' },
        marking: { ...canvas.props.marking, enabled: true },
      });
      let time = now();
      const frame = async () => {
        canvas.requestDraw();
        canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
        await canvas.graphics.resources.pending.whenReady();
        return (await (canvas.graphics as WebGPUContext).readDrawingBuffer()).data;
      };
      canvas.commit(true);
      // the frame after the commit's hold (the first waits while the pipelines compile, the buffer not drawn)
      await frame();
      const empty = await frame();
      expect(empty[0]).toBe(255);
      const objects = canvas.getRenderObjects();
      expect(objects.length).toBe(1);
      canvas.mark(canvas.getLoci({ objectId: objects[0].id, instanceId: 0, groupId: 0 }), MarkerAction.Select);

      /** the pixels that differ from the frame before the mark */
      const changed = (pixels: Uint8ClampedArray) => {
        let count = 0;
        for (let o = 0; o < pixels.length; o += 4) {
          if (
            Math.abs(pixels[o] - empty[o]) +
              Math.abs(pixels[o + 1] - empty[o + 1]) +
              Math.abs(pixels[o + 2] - empty[o + 2]) >
            6
          )
            count += 1;
        }
        return count;
      };

      for (let i = 0; i < 3; ++i) await frame();
      expect(changed(await frame())).toBeGreaterThan(0);

      canvas.setProps({ marking: { ...canvas.props.marking, markInvisible: false } });
      for (let i = 0; i < 3; ++i) await frame();
      expect(changed(await frame())).toBe(0);
    } finally {
      plugin.dispose();
    }
  }, 60_000);
});
